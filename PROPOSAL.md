# moonbit-dmd 项目申报书

## 基本信息
- 项目名称：moonbit-dmd：MoonBit 动态模态分解与非线性动力学稀疏识别库（`RacketDcp1561/dmd@0.1.0`）
- 参赛者：RacketDcp1561
- 联系方式：https://github.com/RacketDcp1561
- GitHub 仓库链接：https://github.com/RacketDcp1561/moonbit-dmd（>= 10 个有效 commits，按线性代数内核、DMD/DMDc、SINDy、解析审计、CLI 与验证测试分阶段提交）
- mooncakes.io 与 CI 验证：已发布 https://mooncakes.io/docs/RacketDcp1561/dmd （`moon add RacketDcp1561/dmd@0.1.0`，HTTP 200），远程 GitHub Actions 双 Job（三后端全套门禁 + 上游 PyDMD/PySINDy 差分对照）在 `moonc v1.0.0-rc3` 全绿通过（https://github.com/RacketDcp1561/moonbit-dmd/actions/runs/52554716366）
- 项目方向：MoonBit 科学计算基础库 / 动力系统模态分析与系统辨识基础设施
- 是否为移植项目：是（洁净室移植自 PyDMD 与 PySINDy 核心算法）

## 项目简介
`moonbit-dmd` 以纯 MoonBit 洁净室实现动态模态分解（PyDMD）与非线性动力学稀疏识别（PySINDy）的核心算法，支持在 `js`、`wasm-gc`、`native` 三后端零第三方运行时依赖运行。项目面向处理时序传感、振动模态提取、控制建模与方程发现的库作者、可视化开发者和工程研发人员，提供复数 SVD 与 Francis QR 特征值内核、Exact DMD、Forward-Backward DMD、Hankel-DMD、DMDc、SINDy（STLSQ/SR3）、严格字节解析器、独立后验审计证书与离线 SVG/HTML5 报告。

## 通用性说明
- **可复用基础原语**：抽象出纯 MoonBit 通用数值与辨识层（`svd_economy`、`gavish_donoho_rank`、`eig_real`、`solve_complex_lstsq`、Savitzky-Golay 微分与稀疏回归），可复用于信号处理、结构监测、控制仿真、数字孪生及浏览器 Wasm-GC 应用。
- **生态查重与相邻包对比（2026-12-29）**：检索 `mooncakes.io` 全量 5,021 个包及 GitHub（`language:MoonBit`），无 DMD/Koopman 或 SINDy 相关库；相邻包中，`noweizongqing/numsolve@0.6.0` 面向已知 ODE 正向求解（本项目从观测数据逆向辨识模态与控制方程），`moonbitstack/moonvec@0.2.7` 为多维数组而不含复特征值求解或 DMD/SINDy 引擎。

## 预期使用场景
1. **浏览器端 Wasm-GC 模态分析与方程发现**：前端在浏览器本地解析 UTF-8/UTF-16 BOM 传感 CSV，调用 `fit_dmd`、`fit_hankel_dmd`、`fit_sindy` 获取单位圆特征谱、主频（Hz）、阻尼率与稀疏 ODE，并经 `render_dmd_svg` / `render_sindy_svg` 零后端出图。
2. **CI/CD 与数字孪生回归门禁**：测试流水线调用 `tools/dmd.cjs` 执行 `audit` 与 `diff`，核验 `s`/`ms` 单位孪生或版本采样的频谱一致性与后验审计（通过退出 `0`，输入/编码错误退出 `2`，审计或漂移超限退出 `3`）。
3. **作为上游基础库集成至 MoonBit 控制与应用包**：下游包（见 `examples/public_consumer`）调用 `fit_dmdc` 辨识状态空间矩阵 $(A, B)$ 并仿真闭环响应，或用 `fit_fb_dmd` 与 `forecast_dmd` 在含噪观测下执行去偏预测。

## 核心功能范围
- 纯 MoonBit 复数线性代数、Householder QR + 单边 Jacobi SVD、Gavish-Donoho 硬阈值与 Francis 双位移 QR 特征值求解（`complex_linalg.mbt`、`svd.mbt`、`eig.mbt`）；
- Exact DMD、Forward-Backward DMD（去传感噪声阻尼偏置）及 `forecast_dmd` / `predict_dmd_at_times` 预测（`dmd.mbt`）；
- 时滞嵌入 `fit_hankel_dmd`（`hankel_dmd.mbt`），解析 1D 标量驻波多频振荡；
- 带控制输入的 `fit_dmdc` 与 `simulate_dmdc`（`dmdc.mbt`），支持已知/未知 $B$ 公式与闭环滚演；
- `fit_sindy`（`sindy.mbt`），含 2/4 阶中心差分与 Savitzky-Golay 滤波、多项式+Fourier 特征库、STLSQ/SR3 优化器与 RK4 验证；
- fail-closed 解析器 `parse_dmd_bytes`（`parser.mbt`），支持 UTF-8/UTF-16 LE & BE BOM、`s`/`ms`/`us`/`min` 归一化与 16 MiB 上限，拒绝非法编码、NUL 与未知指令；
- 独立审计 `audit_dmd` / `audit_dmdc` / `audit_sindy`、SHA-256 指纹与 6 项篡改负对照测试（`audit.mbt`、`sha256.mbt`），离线 SVG/HTML5（`svg.mbt`、`report.mbt`）；
- 4 个 `cmd/` 示例、`js/` 外部库、`tools/dmd.cjs`（10 子命令，35 项 CLI 测试）、64 个 MoonBit 测试（含 6 个 `README.mbt.md` 示例）三后端 `--deny-warn` 全过，以及 `verification/verify_oracle.py`（NumPy/SciPy 误差 `< 1e-13`）与 `verification/verify_pydmd.py` 对照；
- 规范外非目标边界：v0.1.0 聚焦有限维均匀采样 ODE/快照系统，不含 PDE 弱形式库、非均匀变分投影 BOPDMD 及 GPU/流式超内存 SVD（详见 `VALIDATION.md` 与 `SOURCES.md`）。

## 移植或参考说明
- 原项目名称：PyDMD 与 PySINDy
- 原项目链接：https://github.com/PyDMD/PyDMD 与 https://github.com/dynamicslab/pysindy
- 原项目许可证：MIT License（上游版权归属保留于 `NOTICE`）
- 本项目许可证：Apache-2.0（逐字节 OSI 全文，兼容上游 MIT 许可）

与原项目相比，本项目做了以下简化和重新设计：
- 采用 MoonBit 1.0 原生包结构、强类型枚举与 `Result[T, DmdError]` 显式错误处理，替代 Python 动态类继承与异常；
- 剥离 NumPy/SciPy/Matplotlib 运行时依赖，核心矩阵分解、特征值、滤波回归与 SVG/HTML5 全纯 MoonBit 实现，支持三后端一致运行；
- 新增严格 UTF-8/UTF-16 字节解码、`s`/`ms` 时间尺度不变性、独立防篡改审计证书与 CLI 退出码门禁；
- 对 PDE 弱形式、BOPDMD 与 mrDMD 等规范外扩展划定清晰非目标边界，不静默忽略不支持的指令。
