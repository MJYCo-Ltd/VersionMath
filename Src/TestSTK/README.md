# TestSTK · 调用示例与回归测试

想看库的调用方式，从 [main.cpp](Src/main.cpp) 入手。想知道给定输入应得到什么结果，直接看 [Regression.cpp](Src/Regression.cpp) 中的断言。两者都使用已编译的库，测试工程不向业务模块提供接口。

[项目总览](../../README.md) · [构建命令和验收记录](../Readme.txt) · [工程文件](TestSTK.pro)

## 一个工程，两种构建目标

| 构建目标 | 编入的源文件 | 链接的库 | 用途 |
| --- | --- | --- | --- |
| 默认 `TestSTK` | [main.cpp](Src/main.cpp)、[Regression.cpp](Src/Regression.cpp) | [Math](../Math/README.md)、[GisMath](../GisMath/README.md)、[Satellite](../Satellite/README.md)、[SatelliteToolKit](../SatelliteToolKit/README.md) | 示例、数值回归和跨模块验证 |
| `CONFIG+=sofa_test` 生成的 `TestSOFA` | [t_sofa_c.c](Src/t_sofa_c.c) | Math | 直接验证 Math 导出的 SOFA C 接口 |

两种目标各有一个 `main` 函数，由 qmake 选定。`sofa_test` 是构建选项，`--regression` 是默认目标的运行参数。Windows Debug 目标名末尾加 `d`。

## 默认目标如何运行

| 调用方式 | 实际执行路径 |
| --- | --- |
| `TestSTKd.exe` | 执行示例。用当前工作目录初始化数据，设置 WGS84，并输出轨道、时间、星历和坐标计算结果。初始化失败时会打印信息后继续，示例退出码不能单独证明数据加载成功。 |
| `TestSTKd.exe --regression` | 直接调用 `RunRegressionTests`。运行不依赖外部文件的用例，再检查未加载 IERS 时的 UT1 回退，并用 `SKIP` 标明外部数据检查已跳过。 |
| `TestSTKd.exe --regression <数据根目录>` | 在前述数值与跨模块用例之后加载 IERS 和 JPL 数据。传入路径无效或数据加载失败会使整组回归失败。 |
| `TestSTKd.exe --benchmark [重复次数] [分钟数]` | 独立运行 PDOP 基准。默认 5 次、240 分钟，允许 1～100 次、1～1440 分钟。 |

数据根目录是包含 `Data` 的目录。路径由 [InitSatelliteToolKit](../SatelliteToolKit/Src/SatelliteToolKit_Init.cpp) 拼接。

```text
<数据根目录>/
└── Data/
    └── STKData/
        ├── finals2000A.data    IERS 地球定向数据
        └── ephem               JPL 星历文件
```

## 在哪里找用例

[RunRegressionTests](Src/Regression.cpp) 按下表顺序调用各组函数，汇总所有组的布尔结果。某一组返回失败后，后续组仍会执行。

| 函数 | 主要验证内容 |
| --- | --- |
| `MathRegression` | 三维与通用维度运算、原地批量变换、错误形状、向量重新分配、四元数、欧拉角与姿态角顺序、角度归一化、多维样条、并发内存分配和持有向量时释放内存池 |
| `GisRegression` | 五种椭球、赤道与极轴、标量和批量坐标、测地线正反算、并发切换椭球时的批内一致性，结束时切回 WGS84 |
| `GisOffsetRegression` | 零姿态和非零姿态下，局部偏移经地理坐标往返后保持一致 |
| `KeplerRegression` | 两条反算入口重建位置和速度，覆盖近圆、圆、赤道和圆赤道轨道 |
| `J2KeplerRegression` | 两体与 J2 模型在历元处一致，传播后出现摄动差异 |
| `SatelliteRegression` | 时间尺度和参考系、近地与深空 SGP4 基准、同一传播器并发查询、错误 TLE 后恢复、轨道采样与星座、遮挡、站星夹角与旋转别名、混合星座 PDOP、可见时段去重及边界截取 |
| `ToolkitRegression` | 两种相交轨道输入的交点与速度、星间异步轨迹、圆形和矩形载荷短过点、交地边界和地平线裁剪、未加载星历的太阳时段查询 |
| `DataRegression` | 无数据时的回退，或带数据时的 UT1 公报、日月距离、星历越界及恢复、太阳高度角上下限和时段边界、大气密度、地固矩阵组合和关闭后重开 |

带数据运行时，IERS 和 JPL 需覆盖 UTC MJD 51544、53000、54000、55000。JPL 还需覆盖北京时间 2023 年 2 月 25 日全天及 UTC MJD 60000.0 对应的 TT 时刻。`GetUT1` 与公报对照，验证是否实际使用了 0.355499 秒修正。J2000 经 TEME 再到 ECF 的组合与直接变换对照，验证两条计算路径能否得到相同的矩阵。

太阳高度角用例在东经 120° 的赤道站点检查 10° 至 30° 的早晚两个时段，将边界时间回代 `CalSolarAltitude`，并验证区间截断与星历越界。轨迹用例将返回日历按北京时间换回 UTC MJD，与独立计算的交点时刻对照。

跨入口用例还用 `SGP4` 生成间隔 1 秒的地固轨迹，传入圆形和矩形过点接口，检查 1° 视场下约 3.95 秒的短过境。对照地面站版 `VisiblePeriod` 时，将站点经纬度从度换算为弧度，把两套输出分别按北京时间和 UTC 解析，起止时刻及持续时间的容差为 20 毫秒。

并发用例将四个相隔多个星历记录的日期分给不同线程，对照串行计算的日月位置、IERS 修正和 NRLMSISE-00 密度，同时重载公报。`CloseSatelliteToolKit` 只关闭 JPL 星历。保留的单例指针在关闭后应返回空向量，重开后应能继续查询。

## PDOP 正确性与性能对比

回归与基准共用一组 24 颗中圆轨道卫星。回归先通过完整二体轨迹接口和单次可见性接口独立构造观测矩阵，校验单时刻结果，再逐点比较串行、并行和多个并发调用的输出。此外还检查混合 TLE、末步截断、无可见星、无效站点、工作任务失败及再次调用恢复。

基准从北京时间 2024 年 1 月 1 日 12 时开始，每分钟计算一次，包含两端。站点经度为 −70°，纬度为 40°，高度为 0 米。基准进程不加载外部数据，采用默认 WGS84 和零地球定向修正。每次先预热一次，再计量各轮 `CalPDOP` 调用，检查样本数、有限正值和重复计算的一致性。输出的 `median_ms` 为耗时中位数，`checksum` 为整条序列的和。校验和用于快速核对，逐点断言由回归执行。

在 Windows 开发者命令提示符中，沿用[构建说明](../Readme.txt)的 `VM_OUT` 设置。以下命令用局部环境变量控制任务上限。

```bat
setlocal
set "VERSIONMATH_THREADS=1"
"%VM_OUT%\TestSTKd.exe" --benchmark 5 240
set "VERSIONMATH_THREADS=4"
"%VM_OUT%\TestSTKd.exe" --benchmark 5 240
endlocal
```

比较不同版本时应保持构建模式、输入、轮数和外部数据状态一致。实际并行条件见 [SatelliteToolKit](../SatelliteToolKit/README.md)，本机对比结果见[开发与验证](../Readme.txt)。

## 如何判读结果

- 项目回归成功时输出 `PASS: TestSTK regression` 并返回 0。失败时查找 `FAIL:` 后的用例名，数值断言还会打印实际值、期望值和容差。要求完整数据验证时，还要确认没有外部数据的 `SKIP`。
- 三条 `Incompatible shape` 来自主动传入错误矩阵维度的用例。它们检查函数是否返回空结果。
- SOFA 官方测试独立运行。成功时输出 `t_sofa_c validation successful` 并返回 0。它不运行上述八组项目回归。
