# 工程提升的前后对照证据

## 直接结论

这段工程没有证明 TuTraSt 的核心物理准确率从原论文水平变得更高。
CH4/刚性全硅沸石/500 K 基准上的严格准确率仍是 92.0%，它证明的是
科学核心没有退化，不是新的准确率突破。
工程对照为了严格同条件只跑一个 seed，其 MD 十倍内比例是 91.0%；
92.0% 来自独立的长 kMC 主评估，不应将这 1 个百分点的随机采样差异解读为
工程版本间的物理变化。

可以用同机实测证明的提升是：

- 旧生产版在 115 个论文公开真实网格上 **0/115** 成功；当前版
  **114/115** 成功。唯一超时的 EWS 没有可用 MD 参考，因此有 MD 参考的
  113 个材料全部完成。
- 旧版默认在 Apple M4 Pro 上因硬编码 `-march=znver4` 无法编译；
  当前版可原生编译。
- 旧版没有确定性扩散张量命令；当前版在有解析解的周期 Markov
  网络上给出精确的 `Dxx = 2.0e-18 m^2/s`，残差为 0。
- 同一个 102,412,305 事件的 kMC 校验，8 线程与 1 线程结果完全
  一致，5 次重复的中位墙钟时间从 1.102 s 降到 0.158 s，实测
  **6.99x** 加速。
- 旧版 CTest 注册测试数为 0；当前版 **45/45** 通过，覆盖兼容输出、
  路径、扩散张量、kMC、吸附、混合物、多构象和工作流。

所以，准确的定位是：软件从一个能复现论文方法的研究实现，变成了
在真实公开数据上可运行、可跨平台、可并行、可审计的筛选平台；它不是
一个已被证明比原 TuTraSt 更准的新物理模型。

## 对照设计

基线是 `edbae83022f871079696274a3fc4377a702be3db`，即“将 sTuTraStcc 提升为
生产实现”的提交。当前科学核心为
`0ffef2e1968db9a5ef63f219db3f4cfeaaf60d2a`，两者相差 58 个提交。

运行环境是同一台 Apple M4 Pro、arm64、macOS 26.6、Apple Clang 21.0.0、
CMake 4.4.0。当前版用 Release + OpenMP 构建。旧版默认构建因 AMD
架构参数失败；为了进行后续运行对照，只在 CMake 命令行设置
`-DTUTRAST_ARCH_FLAGS=`，没有修改旧版源码或算法。

115 个网格来自 TuTraSt 2019 公开归档，条件固定为 500 K、CH4、
刚性全硅沸石、UFF + TraPPE、0.2 A 网格、0.1 kJ/mol 能量步长和
60 kJ/mol 截止。两版使用同一数据、seed 42、3 x 100,000 kMC 步和
每结构 20 s 超时。

## 实测结果

| 指标 | 旧生产版 `edbae83` | 当前版 | 可支持的结论 |
| --- | ---: | ---: | --- |
| Mac 默认 Release 构建 | 失败，`znver4` 不被 Apple Clang 支持 | 成功 | 可移植性提升 |
| 论文公开真实网格 | 0/115 | 114/115 | 真实数据可运行范围大幅提升 |
| 有效 MD 材料覆盖 | 0/113 | 113/113 | 准确率分母已全覆盖 |
| 小型旧格式网格时间 | 0.70 s | 0.69 s | 单次差异太小，不声称加速 |
| 小型旧格式最大 RSS | 25.125 MiB | 25.938 MiB | 当前版高 3.23% |
| 小型旧格式 `BT.dat` / `D_ave` | 基准 | 逐字节相同 | 保持数值兼容 |
| 确定性周期 CTMC 扩散张量 | 命令不存在 | 解析解精确，残差 0 | 新的无随机噪声能力 |
| 1024 x 100k kMC，1 -> 8 线程 | 命令不存在 | 1.102 -> 0.158 s，6.99x | 可重现的并行加速 |
| 256 个独立工作流任务，1 -> 4 并发 | 不存在 | 中位加速 2.02x | 批量调度能力 |
| 100 次毫秒级小任务缓存 | 不存在 | 中位加速 1.05x | 功能有效，小任务性能收益很弱 |
| CTest | 0 个注册测试 | 45/45 通过 | 回归防护和可审计性提升 |

最后又在空构建目录运行了总门禁：OpenMP-OFF 44/44、OpenMP-ON
45/45，JSON Schema 和 SVG 校验全部通过。OFF 比 ON 少的一项是只在
OpenMP 构建中注册的并行测试，不是跳过或失败。

旧版 115 次执行的具体结果是 106 次 SIGBUS（返回码 -10）、4 次
SIGSEGV（-11）、4 次 SIGABRT（-6）和 1 次超时。反复运行时 SIGBUS/
SIGSEGV 的分配可变，但总结论稳定：两次独立全量运行都是 0/115 成功。

源码对照显示，旧版会把真实力场网格中远高于搜索截止的有限排斥
能直接转换为整数 level。当前版在转换前将这些对截止以下拓扑没有影响
的值夹到 sentinel，并只索引实际搜索的 level。这与崩溃消失和突破能保持一致
的实测结果相符。

## 数值保持和新能力

为避免“不崩了但算错了”，另用原 TuTraSt 附带的小型 `grid.cube`
进行同 seed 对照。两版的 `BT.dat` SHA-256 都是
`3477da1146fcb21e1e082233ee51bf1e677c747fcc27390d22d9683976597266`，
`D_ave_1000.dat` SHA-256 都是
`c5ab37d3b19b058ac1ed4ed729038616ee637ee7243e15c3bf4ba59ea4adb1a5`。

确定性扩散用周期一维解析夹具校验：精确值是 `2.0e-18 m^2/s`，
当前版输出与之完全一致。独立 kMC 估计是
`2.003906699e-18 m^2/s`，相对差 0.195%，95% bootstrap 区间为
`[1.836639e-18, 2.183086e-18]`，包含解析解。这证明新扩散命令的数值
正确性，不等于证明新力场的物理准确性。

256 任务工作流五次重复的 4 并发加速比为 2.140、2.021、2.136、
1.896 和 1.979，中位数 2.021。kMC 的 1 线程五次时间为
1.096–1.104 s，8 线程为 0.157–0.158 s。这些都是同机实际墙钟数据，
不是从线程数推算的理论加速。

## 不能由这份对照推出的结论

- 不能声称当前版比原 TuTraSt 物理准确。论文公开数据上的 92.0%
  是对 MD 的复现/不退化证据。
- 不能声称对任意 MOF、CO2、H2O、N2、柔性框架、混合气或高装载已有
  可靠准确率。
- 不能声称旧格式网格核心搜索更快。小网格 0.70 s 对 0.69 s 只证明
  没有明显性能回归。
- 工作流缓存对毫秒级任务的端到端收益只有约 5%；昂贵外部生产者的
  收益需要用实际 GCMC/EMD/NEMD 作业单独测量。
- EWS 拓扑阶段仍会超时，虽然它不影响当前 MD 准确率分母，仍是未解决的
  工程边界。
- MIP-203 权威 Kr/Xe 势能网格和 process 资产不在仓库中，因此总门禁仍正确地
  标记 `MIP203_pending`；现有合成 Kr/Xe 例子只验证管线，不代表真实材料准确率。

## 原始证据和复现

- 旧版 115 个逐材料记录：
  `validation_reports/engineering_baseline_edbae83_public_grids.json`
- 当前版同条件 115 个逐材料记录：
  `validation_reports/engineering_current_0ffef2e_public_grids.json`
- 当前版独立的三 seed 准确率记录：
  `validation_reports/tutrast_2019_ch4_zeolites_500k.json`
- 机器可读汇总：
  `validation_reports/engineering_improvement_summary_20260715.json`
- 科学准确率方法：`docs/TUTRAST_2019_ACCURACY.md`

旧版全量网格复现命令：

```sh
python3 scripts/evaluate_tutrast_2019.py \
  --dataset /path/to/TuTraSt_zeolite_methane \
  --binary /path/to/edbae83/build-comparison/tutrast \
  --output validation_reports/engineering_baseline_edbae83_public_grids.json \
  --temperature 500 --kmc-steps 100000 --kmc-runs 3 \
  --seeds 42 --timeout 20
```

当前完整门禁：

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DTUTRAST_ENABLE_OPENMP=ON -DTUTRAST_BUILD_BENCHMARKS=ON
cmake --build build -j4
ctest --test-dir build --output-on-failure
```
