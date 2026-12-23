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
| `MathRegression` | 三维与通用维度运算、原地批量变换、错误形状、向量重新分配、四元数、欧拉角与姿态角顺序、角度归一化、多维样条 |
| `GisRegression` | 五种椭球、赤道与极轴、标量和批量坐标、测地线正反算，结束时切回 WGS84 |
| `GisOffsetRegression` | 零姿态和非零姿态下，局部偏移经地理坐标往返后保持一致 |
| `KeplerRegression` | 两条反算入口重建位置和速度，覆盖近圆、圆、赤道和圆赤道轨道 |
| `J2KeplerRegression` | 两体与 J2 模型在历元处一致，传播后出现摄动差异 |
| `SatelliteRegression` | 时间尺度和参考系、近地与深空 SGP4 基准、错误 TLE 后恢复、轨道采样与星座、遮挡、混合星座 PDOP、可见时段去重及边界截取 |
| `DataRegression` | 无数据时的回退，或带数据时的 UT1 公报对照、日月距离量级、大气密度、地固矩阵组合和关闭后重开 |

带数据运行时，IERS 文件需包含 MJD 51544.0 的公报，JPL 星历需覆盖 UTC MJD 60000.0 对应的 TT 时刻。`GetUT1` 与公报对照，验证是否实际使用了 0.355499 秒修正。J2000 经 TEME 再到 ECF 的组合与直接变换对照，验证两条计算路径能否得到相同的矩阵。

`CloseSatelliteToolKit` 只释放 JPL 星历。因此关闭后再初始化的用例验证了 JPL 重新打开和 IERS 复用，没有覆盖重新加载 IERS 文件。

## 如何判读结果

- 项目回归成功时输出 `PASS: TestSTK regression` 并返回 0。失败时查找 `FAIL:` 后的用例名，数值断言还会打印实际值、期望值和容差。要求完整数据验证时，还要确认没有外部数据的 `SKIP`。
- 三条 `Incompatible shape` 来自主动传入错误矩阵维度的用例。它们检查函数是否返回空结果。
- SOFA 官方测试独立运行。成功时输出 `t_sofa_c validation successful` 并返回 0。它不运行上述七组项目回归。
