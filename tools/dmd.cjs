#!/usr/bin/env node
"use strict";

const fs = require("node:fs");
const path = require("node:path");
const crypto = require("node:crypto");

const MAX_INPUT_BYTES = 16 * 1024 * 1024;
const CLI_VERSION = "0.3.1";
const REPO_ROOT = path.resolve(__dirname, "..");

function loadMoonBitLib() {
  const candidates = [
    path.join(REPO_ROOT, "_build", "js", "release", "build", "js", "js.js"),
    path.join(REPO_ROOT, "_build", "js", "debug", "build", "js", "js.js"),
  ];
  for (const p of candidates) {
    if (fs.existsSync(p)) {
      return require(p);
    }
  }
  failUsage(
    "MoonBit JS foreign library not built. Run `moon build --target js --release` first.",
  );
}

function failUsage(message) {
  const err = {
    ok: false,
    schema_version: "1.0.0",
    code: "CLI_ERROR",
    error: String(message),
  };
  process.stderr.write(JSON.stringify(err) + "\n");
  process.exit(2);
}

function usageText() {
  return [
    `moonbit-dmd CLI v${CLI_VERSION} (RacketDcp1561/dmd — pure MoonBit DMD & SINDy engine)`,
    "",
    "Usage:",
    "  node tools/dmd.cjs <command> [input.csv | --stdin] [options]",
    "",
    "Commands:",
    "  dmd          Exact / Opt / TLSQ Dynamic Mode Decomposition (Tu 2014, Jovanovic 2014, Hemati 2017)",
    "  fbdmd        Forward-Backward DMD (Dawson et al., 2016)",
    "  hankel       Time-Delay Hankel DMD for standing waves & scalar signals",
    "  dmdc         DMD with Control (Proctor, Brunton & Kutz, 2016)",
    "  sindy        Sparse Identification of Nonlinear Dynamics (STLSQ / SR3)",
    "  sindyc       SINDy with Control for actuated nonlinear ODEs (Brunton et al., 2016)",
    "  forecast     Multi-step future state forecasting from DMD/FB-DMD/Hankel",
    "  audit        Independent post-hoc verification gate (exit 0 pass, 3 fail)",
    "  diff         Compare spectral parity between two datasets (exit 0 pass, 3 drift)",
    "  render-svg   Render offline SVG spectrum / heatmap / trajectory plot",
    "  render-html  Render offline HTML5 interactive modal / SINDy report",
    "",
    "Common Options:",
    "  --stdin                  Read raw CSV bytes from stdin (16 MiB cap)",
    "  --out <path>             Write output atomically to <path>",
    "  --exclusive              Fail with exit code 2 if --out already exists",
    "  --rank <int|auto|full>   SVD rank (default: full; auto = Gavish-Donoho)",
    "  --opt                    Use Jovanovic globally optimal DMD mode amplitudes",
    "  --tlsq <int>             Apply Hemati TLSQ denoising subspace of rank <int>",
    "  --delays <int>           Hankel time-delay embeddings (default: 10)",
    "  --max-rrmse <float>      Audit RRMSE threshold (default: 0.15)",
    "  --mode <name>            Algorithm mode for forecast/audit/diff/render",
    "  --tol <float>            Tolerance for diff gate (default: 1e-6)",
    "  --help, -h               Show this help",
    "  --version                Print version",
    "",
    "Exit Codes:",
    "  0  Success (or audit/diff gate passed)",
    "  2  CLI/IO/encoding/parse/oversize/collision error",
    "  3  Audit certificate rejected or diff drift exceeded tolerance",
  ].join("\n");
}

function readRawFile(filePath) {
  let stat;
  try {
    stat = fs.statSync(filePath);
  } catch (e) {
    failUsage(`cannot stat input file '${filePath}': ${e.message}`);
  }
  if (!stat.isFile()) {
    failUsage(`input path is not a regular file: '${filePath}'`);
  }
  if (stat.size === 0) {
    failUsage(`input file is empty: '${filePath}'`);
  }
  if (stat.size > MAX_INPUT_BYTES) {
    failUsage(
      `input file size ${stat.size} bytes exceeds 16 MiB cap (${MAX_INPUT_BYTES} bytes)`,
    );
  }
  try {
    const buf = fs.readFileSync(filePath);
    if (buf.length > MAX_INPUT_BYTES) {
      failUsage(`input exceeds 16 MiB cap (${MAX_INPUT_BYTES} bytes)`);
    }
    return new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
  } catch (e) {
    failUsage(`cannot read input file '${filePath}': ${e.message}`);
  }
}

function readRawStdin() {
  const chunks = [];
  let total = 0;
  const chunkBuf = Buffer.alloc(65536);
  try {
    while (true) {
      let n = 0;
      try {
        n = fs.readSync(0, chunkBuf, 0, chunkBuf.length, null);
      } catch (e) {
        if (e.code === "EAGAIN") {
          continue;
        }
        if (e.code === "EOF") {
          break;
        }
        throw e;
      }
      if (n === 0) {
        break;
      }
      total += n;
      if (total > MAX_INPUT_BYTES) {
        failUsage(`stdin stream exceeds 16 MiB cap (${MAX_INPUT_BYTES} bytes)`);
      }
      chunks.push(Buffer.from(chunkBuf.subarray(0, n)));
    }
  } catch (e) {
    failUsage(`failed reading stdin: ${e.message}`);
  }
  if (total === 0) {
    failUsage("empty stdin input");
  }
  const full = Buffer.concat(chunks, total);
  return new Uint8Array(full.buffer, full.byteOffset, full.byteLength);
}

function writeOutput(text, outPath, exclusive) {
  if (!outPath) {
    process.stdout.write(text);
    if (!text.endsWith("\n")) {
      process.stdout.write("\n");
    }
    return;
  }
  const absOut = path.resolve(outPath);
  const dir = path.dirname(absOut);
  try {
    if (!fs.existsSync(dir)) {
      fs.mkdirSync(dir, { recursive: true });
    }
    const payload = Buffer.from(text.endsWith("\n") ? text : text + "\n", "utf8");
    if (exclusive) {
      const fd = fs.openSync(
        absOut,
        fs.constants.O_CREAT | fs.constants.O_EXCL | fs.constants.O_WRONLY,
        0o644,
      );
      try {
        fs.writeSync(fd, payload);
        fs.fsyncSync(fd);
      } finally {
        fs.closeSync(fd);
      }
      return;
    }
    const tmpName = `.dmd-tmp-${process.pid}-${crypto.randomBytes(6).toString("hex")}`;
    const tmpPath = path.join(dir, tmpName);
    const fd = fs.openSync(
      tmpPath,
      fs.constants.O_CREAT | fs.constants.O_EXCL | fs.constants.O_WRONLY,
      0o644,
    );
    try {
      fs.writeSync(fd, payload);
      fs.fsyncSync(fd);
    } finally {
      fs.closeSync(fd);
    }
    fs.renameSync(tmpPath, absOut);
  } catch (e) {
    failUsage(`failed writing output '${outPath}': ${e.message}`);
  }
}

function parseRankOpt(raw) {
  if (raw === undefined || raw === null || raw === "" || raw === "full") {
    return -1;
  }
  if (raw === "auto" || raw === "gd" || raw === "gavish-donoho") {
    return 0;
  }
  if (!/^\d+$/.test(String(raw))) {
    failUsage(`invalid --rank value '${raw}' (expected positive int, 'auto', or 'full')`);
  }
  const n = Number.parseInt(String(raw), 10);
  if (!Number.isSafeInteger(n) || n <= 0) {
    failUsage(`--rank must be a positive integer, got '${raw}'`);
  }
  return n;
}

function parseIntOpt(name, raw, minVal) {
  if (!/^-?\d+$/.test(String(raw))) {
    failUsage(`invalid ${name} value '${raw}' (expected integer)`);
  }
  const n = Number.parseInt(String(raw), 10);
  if (!Number.isSafeInteger(n) || n < minVal) {
    failUsage(`${name} must be >= ${minVal}, got '${raw}'`);
  }
  return n;
}

function parseFloatOpt(name, raw, minVal) {
  const n = Number(raw);
  if (!Number.isFinite(n) || n < minVal) {
    failUsage(`${name} must be a finite number >= ${minVal}, got '${raw}'`);
  }
  return n;
}

function parseArgs(argv) {
  const positionals = [];
  const opts = {};
  const boolFlags = new Set([
    "stdin",
    "exclusive",
    "projected",
    "opt",
    "fb",
    "strict-audit",
    "help",
    "version",
  ]);
  const valueFlags = new Set([
    "out",
    "rank",
    "tlsq",
    "rank-in",
    "rank-out",
    "delays",
    "max-rrmse",
    "mode",
    "tol",
    "steps",
    "forecast-steps",
    "degree",
    "fourier",
    "diff",
    "sg-window",
    "sg-order",
    "optimizer",
    "threshold",
    "alpha",
    "nu",
  ]);
  for (let i = 0; i < argv.length; i++) {
    const arg = argv[i];
    if (arg === "-h" || arg === "--help") {
      opts.help = true;
      continue;
    }
    if (arg === "--version") {
      opts.version = true;
      continue;
    }
    if (arg.startsWith("--")) {
      const eq = arg.indexOf("=");
      let key;
      let inlineVal;
      if (eq !== -1) {
        key = arg.slice(2, eq);
        inlineVal = arg.slice(eq + 1);
      } else {
        key = arg.slice(2);
      }
      if (boolFlags.has(key)) {
        if (inlineVal !== undefined) {
          failUsage(`flag --${key} does not accept a value`);
        }
        opts[key] = true;
      } else if (valueFlags.has(key)) {
        if (inlineVal !== undefined) {
          opts[key] = inlineVal;
        } else {
          if (i + 1 >= argv.length) {
            failUsage(`missing value for --${key}`);
          }
          opts[key] = argv[++i];
        }
      } else {
        failUsage(`unknown option '--${key}'`);
      }
    } else if (arg.startsWith("-") && arg !== "-") {
      failUsage(`unknown short option '${arg}'`);
    } else {
      positionals.push(arg);
    }
  }
  return { positionals, opts };
}

function getSingleInputBytes(positionals, opts) {
  if (opts.stdin && positionals.length > 0) {
    failUsage("cannot specify both --stdin and a positional input file");
  }
  if (!opts.stdin && positionals.length === 0) {
    failUsage("missing input CSV file path (or pass --stdin)");
  }
  if (positionals.length > 1) {
    failUsage(`unexpected extra positional argument '${positionals[1]}'`);
  }
  return opts.stdin ? readRawStdin() : readRawFile(positionals[0]);
}

function main() {
  const { positionals, opts } = parseArgs(process.argv.slice(2));
  if (opts.help) {
    process.stdout.write(usageText() + "\n");
    process.exit(0);
  }
  if (opts.version) {
    process.stdout.write(`moonbit-dmd ${CLI_VERSION}\n`);
    process.exit(0);
  }
  if (opts.exclusive && !opts.out) {
    failUsage("--exclusive requires --out <path>");
  }
  if (positionals.length === 0) {
    failUsage("missing subcommand. Run with --help for usage.");
  }
  const cmd = positionals[0];
  const rest = positionals.slice(1);
  const lib = loadMoonBitLib();

  let rawJson;
  let modeExitGate = null;

  if (cmd === "dmd") {
    const raw = getSingleInputBytes(rest, opts);
    const rank = parseRankOpt(opts.rank);
    const exactModes = !opts.projected;
    const useOpt = Boolean(opts.opt);
    const tlsqRank = opts.tlsq ? parseIntOpt("--tlsq", opts.tlsq, 1) : 0;
    const maxRrmse = opts["max-rrmse"]
      ? parseFloatOpt("--max-rrmse", opts["max-rrmse"], 0)
      : 0.15;
    if (tlsqRank > 0) {
      rawJson = lib.run_tlsq_dmd_bytes(
        raw,
        rank,
        tlsqRank,
        exactModes,
        useOpt,
        maxRrmse,
      );
    } else if (useOpt) {
      rawJson = lib.run_dmd_opt_bytes(raw, rank, exactModes, maxRrmse);
    } else {
      rawJson = lib.run_dmd_bytes(raw, rank, exactModes, maxRrmse);
    }
    if (opts["strict-audit"]) {
      modeExitGate = "audit";
    }
  } else if (cmd === "fbdmd") {
    const raw = getSingleInputBytes(rest, opts);
    const rank = parseRankOpt(opts.rank);
    const maxRrmse = opts["max-rrmse"]
      ? parseFloatOpt("--max-rrmse", opts["max-rrmse"], 0)
      : 0.15;
    rawJson = lib.run_fbdmd_bytes(raw, rank, maxRrmse);
    if (opts["strict-audit"]) {
      modeExitGate = "audit";
    }
  } else if (cmd === "hankel") {
    const raw = getSingleInputBytes(rest, opts);
    const delays = opts.delays ? parseIntOpt("--delays", opts.delays, 2) : 10;
    const rank = parseRankOpt(opts.rank);
    const useFb = Boolean(opts.fb);
    const maxRrmse = opts["max-rrmse"]
      ? parseFloatOpt("--max-rrmse", opts["max-rrmse"], 0)
      : 0.15;
    rawJson = lib.run_hankel_bytes(raw, delays, rank, useFb, maxRrmse);
    if (opts["strict-audit"]) {
      modeExitGate = "audit";
    }
  } else if (cmd === "dmdc") {
    const raw = getSingleInputBytes(rest, opts);
    const rankIn = opts["rank-in"] ? parseRankOpt(opts["rank-in"]) : -1;
    const rankOut = opts["rank-out"] ? parseRankOpt(opts["rank-out"]) : -1;
    const maxRrmse = opts["max-rrmse"]
      ? parseFloatOpt("--max-rrmse", opts["max-rrmse"], 0)
      : 0.15;
    rawJson = lib.run_dmdc_bytes(raw, rankIn, rankOut, maxRrmse);
    if (opts["strict-audit"]) {
      modeExitGate = "audit";
    }
  } else if (cmd === "sindy" || cmd === "sindyc") {
    const raw = getSingleInputBytes(rest, opts);
    const degree = opts.degree ? parseIntOpt("--degree", opts.degree, 0) : 2;
    const fourier = opts.fourier ? parseIntOpt("--fourier", opts.fourier, 0) : 0;
    const diffMode = opts.diff || "central4";
    const sgWindow = opts["sg-window"]
      ? parseIntOpt("--sg-window", opts["sg-window"], 3)
      : 9;
    const sgOrder = opts["sg-order"]
      ? parseIntOpt("--sg-order", opts["sg-order"], 1)
      : 3;
    const optimizer = opts.optimizer || "stlsq";
    const threshold = opts.threshold
      ? parseFloatOpt("--threshold", opts.threshold, 0)
      : 0.1;
    const alphaOrNu =
      optimizer === "sr3" || optimizer === "sr3_l0" || optimizer === "sr3_l1"
        ? opts.nu
          ? parseFloatOpt("--nu", opts.nu, 1e-12)
          : 1.0
        : opts.alpha
          ? parseFloatOpt("--alpha", opts.alpha, 0)
          : 1e-5;
    const maxRrmse = opts["max-rrmse"]
      ? parseFloatOpt("--max-rrmse", opts["max-rrmse"], 0)
      : 0.15;
    rawJson =
      cmd === "sindyc"
        ? lib.run_sindyc_bytes(
            raw,
            degree,
            fourier,
            diffMode,
            sgWindow,
            sgOrder,
            optimizer,
            threshold,
            alphaOrNu,
            maxRrmse,
          )
        : lib.run_sindy_bytes(
            raw,
            degree,
            fourier,
            diffMode,
            sgWindow,
            sgOrder,
            optimizer,
            threshold,
            alphaOrNu,
            maxRrmse,
          );
    if (opts["strict-audit"]) {
      modeExitGate = "audit";
    }
  } else if (cmd === "forecast") {
    const raw = getSingleInputBytes(rest, opts);
    const mode = opts.mode || "dmd";
    const delays = opts.delays ? parseIntOpt("--delays", opts.delays, 2) : 10;
    const rank = parseRankOpt(opts.rank);
    const steps = opts.steps ? parseIntOpt("--steps", opts.steps, 1) : 160;
    rawJson = lib.run_forecast_bytes(raw, mode, delays, rank, steps);
  } else if (cmd === "audit") {
    const raw = getSingleInputBytes(rest, opts);
    const mode = opts.mode || "dmd";
    const delays = opts.delays ? parseIntOpt("--delays", opts.delays, 2) : 10;
    const rank = parseRankOpt(opts.rank);
    const degree = opts.degree ? parseIntOpt("--degree", opts.degree, 0) : 2;
    const threshold = opts.threshold
      ? parseFloatOpt("--threshold", opts.threshold, 0)
      : 0.1;
    const maxRrmse = opts["max-rrmse"]
      ? parseFloatOpt("--max-rrmse", opts["max-rrmse"], 0)
      : 0.15;
    rawJson = lib.run_audit_bytes(
      raw,
      mode,
      delays,
      rank,
      degree,
      threshold,
      maxRrmse,
    );
    modeExitGate = "audit";
  } else if (cmd === "diff") {
    if (opts.stdin) {
      failUsage("diff requires two file paths: diff <file_a> <file_b>");
    }
    if (rest.length !== 2) {
      failUsage("diff requires exactly two file paths: diff <file_a> <file_b>");
    }
    const rawA = readRawFile(rest[0]);
    const rawB = readRawFile(rest[1]);
    const mode = opts.mode || "dmd";
    const delays = opts.delays ? parseIntOpt("--delays", opts.delays, 2) : 10;
    const rank = parseRankOpt(opts.rank);
    const tol = opts.tol ? parseFloatOpt("--tol", opts.tol, 0) : 1e-6;
    rawJson = lib.run_diff_bytes(rawA, rawB, mode, delays, rank, tol);
    modeExitGate = "diff";
  } else if (cmd === "render-svg" || cmd === "render-html") {
    const raw = getSingleInputBytes(rest, opts);
    const mode = opts.mode || "dmd";
    const delays = opts.delays ? parseIntOpt("--delays", opts.delays, 2) : 10;
    const rank = parseRankOpt(opts.rank);
    const degree = opts.degree ? parseIntOpt("--degree", opts.degree, 0) : 2;
    const threshold = opts.threshold
      ? parseFloatOpt("--threshold", opts.threshold, 0)
      : 0.1;
    const forecastSteps = opts["forecast-steps"]
      ? parseIntOpt("--forecast-steps", opts["forecast-steps"], 0)
      : 0;
    rawJson =
      cmd === "render-svg"
        ? lib.run_render_svg_bytes(
            raw,
            mode,
            delays,
            rank,
            degree,
            threshold,
            forecastSteps,
          )
        : lib.run_render_html_bytes(
            raw,
            mode,
            delays,
            rank,
            degree,
            threshold,
            forecastSteps,
          );
    const parsed = JSON.parse(rawJson);
    if (!parsed.ok) {
      process.stderr.write(rawJson + "\n");
      process.exit(2);
    }
    writeOutput(parsed.content, opts.out, Boolean(opts.exclusive));
    process.exit(0);
  } else {
    failUsage(`unknown subcommand '${cmd}'. Run with --help for usage.`);
  }

  let parsed;
  try {
    parsed = JSON.parse(rawJson);
  } catch (e) {
    failUsage(`internal engine emitted invalid JSON: ${e.message}`);
  }
  if (!parsed.ok) {
    process.stderr.write(rawJson + "\n");
    process.exit(2);
  }
  writeOutput(rawJson, opts.out, Boolean(opts.exclusive));
  if (modeExitGate === "audit") {
    const cert = parsed.audit;
    if (!cert || cert.certified !== true) {
      process.exit(3);
    }
  } else if (modeExitGate === "diff") {
    if (parsed.within_tolerance !== true) {
      process.exit(3);
    }
  }
  process.exit(0);
}

main();
