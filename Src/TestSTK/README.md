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
| `TestSTKd.exe` | 执行示例。用当前工作目录初始化数据，设置 WGS84，以北京时间 2022 年 1 月 2 日 15 时为二体示例历元，并输出轨道、时间、星历和坐标计算结果。初始化失败时会打印信息后继续，示例退出码不能单独证明数据加载成功。 |
| `TestSTKd.exe --regression` | 直接调用 `RunRegressionTests`。运行不依赖外部文件的用例，再检查未加载 IERS 时的 UT1 回退，并用 `SKIP` 标明外部数据检查已跳过。 |
| `TestSTKd.exe --regression <数据根目录>` | 在前述数值与跨模块用例之后加载 IERS 和 JPL 数据。传入路径无效或数据加载失败会使整组回归失败。 |
| `TestSTKd.exe --benchmark [重复次数] [分钟数或批数] [模式] [数据根目录] [--samples]` | 默认 `pdop`，5 次、240 分钟。重复次数为 1～100，分钟数或批数为 1～1440。仅 `pdop`、`mixed` 和 `visible` 可带数据根目录。各模式的输入和输出见下表。 |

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
| `MathRegression` | 三维与通用维度运算、原地批量变换、连续与固定行宽矩阵的复制、非方阵前后插行插列、矩阵分块拼接、向量与标量拼接顺序、空源和错误形状、向量重新分配、四元数缓存失效及未归一化乘法、12 种欧拉角轴序与姿态角别名、Neville 和 Newton 的 1、3、5 点插值和无效输入、角度归一化、多维样条、并发内存分配和持有向量时释放内存池 |
| `GisRegression` | 五种椭球、赤道与极轴、经纬高与地固坐标、地固与站心坐标的批量原地往返、扩容与尾部保留、不完整三元组拒绝、赤道正东直线终点、测地线正反算、并发切换椭球时的批内赤道和极点半轴配对，结束时切回 WGS84 |
| `GisOffsetRegression` | 零姿态和非零姿态下，局部偏移经地理坐标往返后保持一致，并与地固坐标的方位、仰角、斜距和姿态矩阵结果对照 |
| `KeplerRegression` | 两条反算入口重建位置和速度，覆盖近圆、圆、赤道和圆赤道轨道，以及偏心目标的 RIC/CIR 非零相对状态往返和短输入返回值 |
| `J2KeplerRegression` | 二体和 J2 在历元处一致，向前传播后出现摄动差异。检查正负时间交替、回到历元时的结果、返回引用复用、J2 半径范围和比机械能，以及自定义引力参数下的四分之一周解析解、双曲轨道反算与短状态拒绝 |
| `SatelliteRegression` | 时间尺度及 MOD、TOD、TEME 的历元和无效日期、近地与深空 SGP4 基准、同一传播器并发查询、错误 TLE 后恢复、毫秒起止与不足整步的末段、输入时间引用输出字段时的采样、TLE 星座及二体与 PV 模板的第二轨道面一致性、零偏移派生轨道的位置和速率、遮挡、站星夹角与旋转别名、混合星座 PDOP、椭圆与矩形临界点、非零姿态过境与单点可见性和端点足迹对照、短过境去重及 UTC 起止时刻截取 |
| `ToolkitRegression` | 两种相交轨道输入的交点与速度、星间异步轨迹、圆形和矩形载荷短过点、不同椭球下的交地边界和地平线裁剪、未加载星历的太阳时段查询 |
| `DataRegression` | 无数据时的回退，或带数据时的 IERS 极移与 UT1−UTC 插值及越界清零、日月距离、星历越界及恢复、太阳高度角上下限和时段边界、大气密度、地固矩阵组合和关闭后重开 |

带数据运行时，IERS 和 JPL 需覆盖 UTC MJD 51544、53000、54000、55000。JPL 还需覆盖北京时间 2023 年 2 月 25 日全天及 UTC MJD 60000.0 对应的 TT 时刻。`GetUT1` 与公报对照，验证是否实际使用了 0.355499 秒修正。IERS 还需包含 MJD 51545 和 51546。用连续三天的 Bulletin B 核对 MJD 51544.5 的三项插值。J2000 经 TEME 再到 ECF 的组合与直接变换对照，验证两条计算路径能否得到相同的矩阵。

太阳高度角用例在东经 120° 的赤道站点检查 10° 至 30° 的早晚两个时段，将边界时间回代 `CalSolarAltitude`，并验证区间截断与星历越界。回归中的 `CalendarMjd` 独立按 `BJ` 或 `UTC` 解析含毫秒的日历时间，再与预期交点时刻对照。

跨入口用例还用 `SGP4` 生成间隔 1 秒的地固轨迹，传入圆形和矩形过点接口，检查 1° 视场下约 3.95 秒的短过境。对照地面站版 `VisiblePeriod` 时，将站点经纬度从度换算为弧度，把两套输出分别按北京时间和 UTC 解析，起止时刻及持续时间的容差为 20 毫秒。

并发用例将四个相隔多个星历记录的日期分给不同线程，对照串行计算的日月位置、IERS 修正和 NRLMSISE-00 密度，同时重载公报。`CloseSatelliteToolKit` 只关闭 JPL 星历。保留的单例指针在关闭后应返回空向量，重开后应能继续查询。

## 基准模式与数值对照

回归通过公开 `TwoBody` 和 `SGP4` 单点轨迹取得地固位置，用 `IsVisible` 筛选卫星并独立构造观测矩阵。分别检查纯二体与加载 IERS 后的混合星座，后者要求 UTC MJD 51544.5 有公报数据且至少一颗 TLE 卫星实际参与。将 TLE 插入二体序列中间，检查两种轨道交错时的传播顺序。正常几何下，完整求逆得到的 PDOP 与 `CalPDOP` 的允许差为 `1e-10`。回归还逐点比较串行、并行和多次并发调用的输出，覆盖末步截断、无可见星、无效站点、工作任务失败及恢复。

稀疏几何另取 1 颗、3 颗可见星，连续检查三个时刻。用同一起止时间和步长生成 `TwoBody` 完整轨迹，再逐点构造观测矩阵并通过 `CVecMat::Inv` 计算参考值。不要把中间采样点重新构造成单独的日历起点。很小的历元舍入差异也可能使病态矩阵的结果从极大有限值变为 NaN。此用例对有限值使用绝对误差 `1e-10` 或相对误差 `1e-12` 中较大者，对非有限值核对类别和无穷大的符号。

其他数值回归覆盖 3、4、5 阶 LU 换行与残差、全零行失败、赤道弧长与北京坐标偏移、椭圆和双曲线近点角、短周期正负修正及短输入六维全零返回。非零姿态的椭圆边界用公开 `Intersect` 按相同角步序逐点核对数量、顺序和经纬高。

所有模式在计时前预热一次，逐轮检查长度、有限性和与预热结果的一致性。`median_ms` 为单轮耗时中位数。

`kepler` 和 `j2` 分别建立一个 `CKepler` 或 `CJ2` 实例，使用相同的初始根数。半长轴为 7,000,000 米，偏心率为 0.001，倾角、升交点赤经、平近点角和近地点幅角依构造函数顺序为 0.4、0.7、1.1、0.3 弧度。计时包含连续调用 `CalPV` 和收集结果，不含实例构造、结果校验和打印。分钟数 `m` 表示历元两侧各自的时长，从 `−m` 到 `+m` 逐分钟采样，包含历元和两端。`states` 为时刻数，`samples` 为六分量展开后的数值总数。

`pdop`、`mixed` 和 `visible` 都使用 WGS84。省略数据根目录时按零地球定向修正运行。指定目录会在计时前初始化 IERS 和 JPL，路径无效时返回失败。

| 模式 | 单轮计算和 `checksum` 含义 |
| --- | --- |
| `kepler`、`j2` | 按时间先后拼接每个时刻的 `x y z vx vy vz`，单位为米和米每秒。校验和为所有分量的数值之和，只用于对照相同模式。 |
| `pdop` | 24 颗中圆轨道二体卫星。北京时间 2024 年 1 月 1 日 12 时开始，站点为西经 70°、北纬 40°、高程 0 米。每分钟一点，包含两端。校验和为整条 PDOP 序列之和。 |
| `mixed` | 同一星座另加一颗由可见卫星根数生成的 TLE 卫星。时间、站点和校验和算法同上。要测量公报插值，应提供覆盖该时段的数据。 |
| `visible` | 固定使用北京时间 2000 年 6 月 28 日 02:45～02:55，分钟参数只占位。分别调用 1° 椭圆和矩形视场的 TLE 过境查询，每种形状应得到一段约 4 秒的过境。校验和按序号加权，含两组 UTC 起止时刻、持续秒数和各四个足迹点的经纬高，共 30 个数。 |
| `quat` | 每批设置四元数分量，读取一次旋转矩阵的 (0,1) 元素。保留此模式以便评估缓存改动。 |
| `geo` | 每批输出正逆站心矩阵各一个元素、地表弧长和偏移后的经纬度，共 5 个数。 |
| `anomaly` | 每批输出 64 组椭圆与双曲线平近点角之和，以及两种短周期修正各 6 个分量，共 13 个数。 |
| `footprint` | 每批以非零姿态求椭圆边界，输出点数、经度总和与纬度总和，共 3 个数。 |

最后四种模式把第二个数值参数解释为批数，`checksum` 为各批输出之和。矩阵元素和汇总值用于跨版本对照，边界点的逐项检查由回归用例负责。

在 Windows 开发者命令提示符中，沿用[构建说明](../Readme.txt)的 `VM_OUT` 设置。以下命令用局部环境变量控制任务上限。

```bat
setlocal
"%VM_OUT%\TestSTKd.exe" --benchmark 81 1440 kepler
"%VM_OUT%\TestSTKd.exe" --benchmark 81 1440 j2
"%VM_OUT%\TestSTKd.exe" --benchmark 1 1440 j2 --samples
"%VM_OUT%\TestSTKd.exe" --benchmark 17 1440 quat
"%VM_OUT%\TestSTKd.exe" --benchmark 17 1440 geo
"%VM_OUT%\TestSTKd.exe" --benchmark 17 1440 anomaly
"%VM_OUT%\TestSTKd.exe" --benchmark 17 8 footprint
set "VERSIONMATH_THREADS=1"
"%VM_OUT%\TestSTKd.exe" --benchmark 5 240
set "VERSIONMATH_THREADS=4"
"%VM_OUT%\TestSTKd.exe" --benchmark 5 240
"%VM_OUT%\TestSTKd.exe" --benchmark 21 1440 pdop
"%VM_OUT%\TestSTKd.exe" --benchmark 21 1440 mixed "%VM_ROOT%\..\Bin"
"%VM_OUT%\TestSTKd.exe" --benchmark 31 240 mixed "%VM_ROOT%\..\Bin"
"%VM_OUT%\TestSTKd.exe" --benchmark 61 10 visible "%VM_ROOT%\..\Bin"
"%VM_OUT%\TestSTKd.exe" --benchmark 1 1440 mixed "%VM_ROOT%\..\Bin" --samples
endlocal
```

在命令末尾添加 `--samples`，测试成功后会额外输出一行 `samples_values=`，用 17 位有效数字列出预热时取得的全部数值。这一行在计时完成后输出。跨版本对照应逐项比较，校验和可能掩盖正负抵消或个别采样点的偏差。

比较不同版本时应保持构建模式、输入、轮数和外部数据状态一致。复测四线程时，给两版设置相同的处理器亲和性，交替运行不同进程并记录每组 `median_ms`。每版取各组中位数再比较。用相同版本做一次对照，判断环境波动。实际并行条件见 [SatelliteToolKit](../SatelliteToolKit/README.md)，本机对比结果见[开发与验证](../Readme.txt)。

## 如何判读结果

- 项目回归成功时输出 `PASS: TestSTK regression` 并返回 0。失败时查找 `FAIL:` 后的用例名，数值断言还会打印实际值、期望值和容差。要求完整数据验证时，还要确认没有外部数据的 `SKIP`。
- `MathRegression` 会主动测试矩阵乘法维度不匹配、空矩阵拼接和拼接尺寸不匹配。当前这三类用例分别产生 3、2、6 条 `Incompatible shape` 诊断，同时检查返回结果为空。另有三个全零行用例会输出 `Singular matrix A in LU_Decomp`，并检查分解返回失败。判断用例是否通过仍要查看断言和退出码。
- SOFA 官方测试独立运行。成功时输出 `t_sofa_c validation successful` 并返回 0。它不运行上述八组项目回归。
