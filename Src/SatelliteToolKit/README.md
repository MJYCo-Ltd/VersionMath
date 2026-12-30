# SatelliteToolKit · 卫星任务计算

需要把轨道传播、坐标转换和地面几何组合成卫星任务计算时，使用本模块。它提供轨道采样、载荷可见性、地面交点、星座生成和定位几何等入口。项目全貌见[项目说明](../../README.md)，第三方来源、构建和验收见[开发与验证](../Readme.txt)。

## 职责与代码组织

[SatelliteToolKit.pro](SatelliteToolKit.pro) 将本目录构建为一个库，依赖 [Math](../Math/README.md)、[GisMath](../GisMath/README.md) 和 [Satellite](../Satellite/README.md)。公开接口是全局函数，集中在 [SatelliteToolKit.h](../../Inc/SatelliteToolKit/SatelliteToolKit.h)，输入输出结构在 [SatelliteToolKit_TypeDef.h](../../Inc/SatelliteToolKit/SatelliteToolKit_TypeDef.h)，库的导出宏定义在 [SatelliteToolKit_global.h](../../Inc/SatelliteToolKit/SatelliteToolKit_global.h)。

| 职责 | 公开入口 | 实现文件 |
| --- | --- | --- |
| 外部数据初始化与释放 | `InitSatelliteToolKit`、`CloseSatelliteToolKit` | [SatelliteToolKit_Init.cpp](Src/SatelliteToolKit_Init.cpp) |
| 轨道采样、星座与附近轨道 | `TwoBody`、`SGP4`、`CreateConstellatory`、`CreateConstellatoryBase`、`CallDeribs` | [SatelliteToolKit_Oribit.cpp](Src/SatelliteToolKit_Oribit.cpp) |
| 时段搜索与太阳高度角 | 两种 `VisiblePeriod`、`SolarAltitude`、`CalSolarAltitude`、以 `SatellitePos` 为输入的 `IntersectCircle` 和 `IntersectRectangle` | [SatelliteToolKit_Period.cpp](Src/SatelliteToolKit_Period.cpp) |
| 单时刻可见性 | `IsVisible`、`EllipseVisible`、`RectangleVisible` | [SatelliteToolKit_Visible.cpp](Src/SatelliteToolKit_Visible.cpp) |
| 单时刻载荷交地边界 | `Intersect`、以 `PV` 为输入的 `IntersectCircle` 和 `IntersectRectangle` | [SatelliteToolKit_Intersect.cpp](Src/SatelliteToolKit_Intersect.cpp) |
| 指向姿态与相交轨道 | `CalPRY`、`InsertOribit` | [SatelliteToolKit_Rotate.cpp](Src/SatelliteToolKit_Rotate.cpp) |
| 站星夹角 | `Cal2SatGroundAngle`、`CalSat2GroundAngle` | [SatelliteToolKit_Angle.cpp](Src/SatelliteToolKit_Angle.cpp) |
| 定位几何 | `CalPDOP` | [SatelliteToolKit_Positioning.cpp](Src/SatelliteToolKit_Positioning.cpp) |
| 本体坐标与遮挡 | `CalSatMatrix`、`InsertEarth`、`InsertEllipseEarth` | [SatelliteToolKitCommon.cpp](Src/SatelliteToolKitCommon.cpp) |

[OrbitSampling.h](Inc/OrbitSampling.h) 集中定义毫秒时间网格、二体传播器初始化以及时间、PV 和六根数字段转换。[SatelliteToolKitCommon.h](Inc/SatelliteToolKitCommon.h) 汇集地面站位置和站心旋转、姿态组合、时间检查、射线交地与视场判定。扩展现有任务计算时，先复用这两处。

## 输入与数据流

`Pos` 只保存三个数，既可表示直角坐标，也可表示经纬高或姿态，含义由具体接口决定。`PV` 包含位置和速度。`Kepler` 保存历元及长半轴、偏心率、倾角、升交点赤经、近地点幅角和平近点角。内部六根数向量按 `a, e, i, RAAN, w, MA` 排列，PV 向量按 `x, y, z, vx, vy, vz` 排列。

`Satellite_Element` 同时容纳 TLE、二体根数和带历元的 PV，用 `elemType` 选择有效部分。各函数支持的输入类型不同。

| 调用入口 | 支持的轨道输入 |
| --- | --- |
| 地面站版 `VisiblePeriod` | 直接使用 TLE |
| `CalPDOP` | TLE、二体根数 |
| `CreateConstellatory`、`CreateConstellatoryBase`、`CallDeribs`、`InsertOribit(Satellite_Element, ...)` | TLE、二体根数、带历元的 PV |

轨道计算由 Satellite 的 `CKepler` 或 `CSGP4` 完成，`CCoorSys` 负责坐标系转换。GisMath 根据当前生效的椭球完成经纬高转换和射线求交，Math 提供向量、矩阵与旋转运算。本模块组织这些结果，写入 `SatellitePos` 或 `Period`。

`SatellitePos` 的 `vTimes`、`vJ2000`、`vECF`、`vLLA` 按相同下标对应同一时刻。`Period` 保存起止日历和持续秒数。只有地面站版 `VisiblePeriod` 填写 `vLLa`，其余时段接口将它留空。

### 轨道采样

`TwoBody` 在检查溢出后把整秒步长换为毫秒，`SGP4` 直接接收毫秒。两者与 `CalPDOP` 都通过 [PrepareGrid](Src/SatelliteToolKit_Oribit.cpp) 建立时间网格。`MillisecondGrid::Sample` 一次给出 UTC MJD 和自起点经过的秒数，末点直接取输入终点的 MJD。`TwoBody` 从同一网格的起点计算相对根数历元的秒差。两种轨迹由 `SampleOrbit` 统一分配空间和写入结果。

- 二体路径按根数历元计算传播秒数，取得 J2000 PV，再转 ECF。
- TLE 路径取得 TEME PV，分别走 TEME→J2000 和 TEME→ECF，保留各自转换路径。
- ECF 位置经 GisMath 转为经纬高，再与两套 PV 和时间一起写入结果。

起点和终点各保留一次，起止重合时只有一个样本，末段不足一步仍包含终点。`uStepMs` 始终记录毫秒。零步长、换算溢出、非法时间、传播或转换失败返回 `false` 并清空结果，失败样本不会沿用上次输出。

### PDOP 计算与并行控制

`CalPDOP` 将秒步长四舍五入为毫秒，复用轨道采样的时间网格。整批只准备一次地面站。每个采样点调用 Satellite 的 [EarthRotations](../Satellite/Inc/EarthRotation.h)，按星座组成直接填充栈上的 TEME→ECF、J2000→ECF 矩阵。混合星座只查询一次 IERS，并共用同一组 UT1、格林尼治平恒星时和极移参数。两种旋转各自保持原先的计算顺序。纯 TLE 和纯二体星座只生成需要的矩阵。

逐星传播时只旋转位置。仰角严格高于 5° 的卫星按输入顺序贡献一行视线数据。只累加 4×4 对称矩阵 `AᵀA` 上三角的 10 项，再镜像补齐。沿用 [Math 的 LU 分解与回代](../Math/README.md#lu-分解与回代)，每个时刻只解前三个单位向量对应的列，取空间三个对角元之和的平方根。保留第四行与第四列对求解的影响。矩阵、置换和右端向量在各自时间块内复用，求解过程不再逐时刻申请内存池临时对象。

结果按时间升序写入固定索引。无可见星的时刻写 0。空输入、非有限站点、不支持的类型、传播失败或LU 分解失败时，整次调用返回空数组。沿用原有退化几何处理。可见星不足四颗时仍执行求解，可能返回极大值或非有限值。

| 条件 | 执行方式 |
| --- | --- |
| 默认 | 按可用硬件线程数选择，最多 4 个工作任务 |
| 环境变量 `VERSIONMATH_THREADS=1` | 强制串行，适合外层已有并行调度的应用 |
| `VERSIONMATH_THREADS=2` 至 `8` | 设置单次计算的任务上限，未设置或值无效时采用默认值 |
| 少于 32 个时刻、少于 2 颗卫星，或卫星数与时刻数的乘积低于 1024 | 直接串行 |
| 同一库已有一批 PDOP 在并行执行 | 其他调用在各自调用线程内串行计算，无需等待上一批结束 |

单星 `TwoBody` 和 `CalPDOP` 通过 `PrepareTwoBody` 校验根数、计算起点相对历元的秒差并构造传播器。星座中每颗二体卫星只准备一次，按输入中的相对顺序紧凑存放。串行或最后一个时间块接收原容器，其余块各自复制一份，隔离可变的四元数和状态输出。混合星座按原输入顺序传播，遇到 TLE 时不推进二体索引。

并行时各任务处理互不重叠的连续时间段，共享只读站点、起点秒差和已解析的 TLE。执行库可延后执行任务，任务数不等于进程线程数。函数在工作结束后才返回。环境变量按调用读取，请在启动并发任务前设置，勿与计算同时修改进程环境。

自动并行限定在 `CalPDOP`。`TwoBody`、`SGP4` 的完整轨迹输出仍逐时刻生成，时段搜索依次处理相邻边界。`CallDeribs` 使用每次调用独立的随机引擎，按原顺序累计位置偏移。不要将有前后状态依赖的循环直接分段。基准用法见 [TestSTK](../TestSTK/README.md)。

### 地面站、姿态与交地

`PrepareStation` 通过 GisMath 准备站点的地固位置及东、北、天旋转矩阵，`StationElevation` 供站星可见性、两种夹角、太阳高度和 PDOP 共用。仰角计算直接读取站心矩阵，保持 SOFA `iauRxp` 的逐项累加顺序。批量夹角和太阳时段查询在调用内复用站点，两个夹角入口在共同的地固系中用 SOFA `iauSepp` 求夹角。六组旋转顺序别名统一由 `RotationOrder` 映射。视场边界与地面站过境足迹共用 `GroundIntersectionWithWorkspace`，各自保留原有未命中处理。

`Intersect` 和 `IntersectCircle` 共用 `IntersectRays`，每批复用姿态矩阵、本体矩阵、射线和命中点。每条射线依次通过两次 `iauTrxp` 变换，任一射线未命中则整条边界返回空。圆形和椭圆形视场共用只读单位圆采样表，按原有的一度步长浮点累加顺序生成，再按两个半角的正切缩放。

### 从轨迹或太阳高度角求时段

按问题选择入口，尤其要区分两个同名重载的返回值。传入 `PV` 时求某一时刻的地面边界，传入 `SatellitePos` 时求指定地点位于视场内的时段。

| 要计算的时段 | 入口和输入 | 如何判定 |
| --- | --- | --- |
| 观测星能看见目标星 | `VisiblePeriod(eye, target, angle)`，两条轨迹各提供 `vTimes` 和 `vJ2000` | 取两条轨迹共同覆盖的时段，在两组时刻的并集上分段。星间连线须无遮挡，且离轴角小于圆锥半角。 |
| 圆形或矩形视场经过地面点 | `IntersectCircle(track, ground, angle)` 或 `IntersectRectangle(track, ground, horizontal, vertical)`，轨迹提供 `vTimes` 和 `vECF` | 将站点经纬高转换为地固位置。载荷按零姿态朝向地心，分别复用圆形或矩形单时刻判定。 |
| 太阳高度角在上下限内 | `SolarAltitude(start, end, min, max, ground)`，先用 `InitSatelliteToolKit` 加载星历 | 使用 `CalSolarAltitude` 求站点太阳高度角，范围包括上下限。要求 `0 ≤ min < max ≤ π/2`。若正午高度超过上限，上午和下午可各得到一段。 |

这四个入口的起止日历均为**北京时间**。地面点用经度、纬度、高度，单位依次为弧度、弧度、米。经度范围为 `[-π, π]`，纬度范围为 `[-π/2, π/2]`。载荷半角用弧度，范围为 `(0, π/2)`。没有符合条件的时段、输入无效或计算失败均返回空数组。

轨迹的 `vTimes` 必须是严格递增的 UTC MJD，且数量与所用状态数组相同。各段按真实时刻线性插值位置和速度，不用 `uStepMs` 推算末段，也不在样本区间外推算。两颗卫星的步长和起点可以不同。

[时段搜索](Src/SatelliteToolKit_Period.cpp)复用相邻区间的公共端点，检查中点和可能的内部极值。太阳高度角还分别检查上下限的穿越。这四个入口与地面站版共用二分和区间合并。二分容差为 1 毫秒，四个入口取最终区间中点并合并间隔不超过 1 毫秒的时段，地面站版取可见侧端点并只合并重叠或相接的时段。轨迹精度仍取决于输入样本的间隔和质量。只有一个有效时刻且条件满足时，结果保留一个持续时间为零的时段。

### 地面站过境与载荷几何

地面站版 `VisiblePeriod` 按轨道周期选择粗采样间隔。粗扫、最近点搜索和进出边界二分共用 `EvaluateGroundView`。视线不朝前、受遮挡或离轴角无效时，搜索以 `DBL_MAX` 标记该样本并继续。粗扫保留已知可见的首尾点及相邻的不可见时刻。最近点搜索记录最小离轴角及其可见性，捕捉短于粗步长的过境。边界搜索复用已判定的端点，在采样时刻完全相同时也复用相邻的不可见结果。搜索结束后只合并重叠或相接的区间。

地面点的瞬时判断、轨迹过点和 TLE 过境通过 `EvaluateGroundView` 计算地固视线、球形遮挡和离轴角，再由 `FieldOfViewVisible` 判定视场。椭圆含边界，余量为零时可见。矩形要求余量严格大于零。轨迹插值搜索用有符号余量定位短时段，视线不朝前或被遮挡时保持负余量，离轴角无效时终止查询。两类时段共用 `MakePeriod`，显式选择轨迹的北京时间或 TLE 地面站的 UTC，时长均为秒。

每段的 `Period.vLLa` 有四个点。起始时刻对应下标 0、3，结束时刻对应下标 1、2。每个时刻沿垂直视场两侧各发出一条射线，用 GisMath 求椭球交点。求交或经纬高转换失败时，对应元素保留初始值。四个点只描述起止两端的足迹，完整的单时刻椭圆边界可参考下文的 `IntersectCircle`。

`CalSatMatrix` 以指向地心的方向为本体 Z 轴，按位置与速度的叉积建立其余两轴。矩阵左乘全局向量得到本体分量，局部方向右乘矩阵回到全局。地面站过境查询用 `GroundAttitude` 保存本次的固定姿态。非零姿态由 `CalRotateMatrix` 按 `RotateType` 计算一次，搜索和起止足迹共用。每个时刻重新计算本体矩阵，零姿态直接用该矩阵，其他姿态左乘固定旋转。可见性、交地和相交轨道共用 `SatelliteBodyFrame` 构造坐标轴，观测星的位置与速度须有限、非零且不共线。 两种输入都在栈上构造三轴，退化检查、轴归一化和速率输出复用已求出的长度。

`IsVisible(Pos, Pos, angle)` 依次接收卫星和站点的地固位置，仰角严格大于阈值时返回 `true`。星间 `IsVisible(PV, PV, angle)` 和星间时段搜索共用 `EvaluateSatelliteVisibility`，同时检查本体坐标中的圆锥夹角和椭球遮挡。星间判定与 `InsertEllipseEarth` 共用椭球求交，复用已算出的射线和长度。地面点的视场判定与 `InsertEarth` 共用球形遮挡，直接使用已有的位置向量和视线。

- `Intersect` 接收载荷坐标系的方向向量列表，逐条旋转后与当前椭球求交。任一射线未命中或坐标转换失败时整组返回空数组，避免连接缺失的边界。
- `IntersectCircle(PV, ...)` 在 `z=1` 平面每隔 1° 取一个方向。水平和垂直分量分别按余弦和正弦采样，两个半角不同时形成椭圆。此入口要求整个采样边界都能投到地面。
- `IntersectRectangle(PV, ...)` 将赤道和北极放在同一批 `LBH2XYZ` 中取长短半轴，再将椭球缩放到单位球，在地平圈所在平面用四个视场边界裁剪可见区域。完整落地时保留四个角和沿边采样点，部分越过地平线时保留相应地平弧，整个地球都在视场内时返回可见地平圈。输出沿边界排列，首点不重复。无交区或卫星状态退化时返回空数组。 这一批的两轴来自同一椭球。整条边界涉及多次坐标转换，期间仍应保持椭球选择不变。

`CalPRY` 根据卫星位置、速度和目标位置求指向姿态。它先用 `InsertEarth` 排除受遮挡的目标，再把视线转到本体系，用四元数求出从本体 Z 轴指向目标的旋转，并按所选轴序分解为姿态角。

### 星座和相交轨道

`CreateConstellatory` 由轨道面数量、每面卫星数和相位因子算出间隔，再调用 `CreateConstellatoryBase`。后者逐面调整升交点赤经，逐星调整平近点角，按模板类型输出。TLE 模板使用平均根数，PV 模板先反算瞬时根数。生成 TLE 时检查转换结果并成对写入两行。调用方应提供正的轨道面数量和每面卫星数。

`CallDeribs` 和 `InsertOribit(Satellite_Element, ...)` 共用 `J2000State`，按输入模型和历元取得状态。这里和星座模板处理都通过 `OrbitElements` 读取二体根数或反算 PV 根数，TLE 走各自的传播或平均根数路径。

`CallDeribs` 和两种 `InsertOribit` 都用 [OrbitDirection 和 SetOrbitVelocity](Inc/OrbitSampling.h) 将本体平面方向转到惯性系、归一化并按给定速率写回速度。`CallDeribs` 固定初始本体坐标系，每次按随机方向和距离在上一次位置上累计偏移，保留上一步的速率。无法取得初始状态时返回空数组。

两个 `InsertOribit` 重载共用交点处的速度调整和根数反算。已知 J2000 瞬时状态可直接调用 `InsertOribit(pv, angle)`，保持交点位置和速度大小，按给定弧度角从本体 X 轴在本体 XY 平面内确定新速度方向。PV 不含时间，返回的 `stEpoch` 全为零。需要附带历元时用 `Satellite_Element` 重载并传入相交时刻。无效状态返回 `Kepler{}`。

## 单位、时间与错误约定

`SatelliteToolKitCommon.h` 中的 `FinitePosition` 检查三个分量，`FiniteState` 要求恰好六个有限分量，供本体系、传播采样、入轨和 PDOP 等入口共用。交地边界和轨迹时段要求半角在 (0, π/2) 内。旧的地面点瞬时接口按视场余量判断，不额外套用这一范围检查。

| 数据或入口 | 当前约定 |
| --- | --- |
| `BJTime` 输入及轨道历元 | 北京时间，内部经 `ToDate` 转为 UTC MJD |
| `SatellitePos.vTimes` | UTC 约简儒略日 |
| `TwoBody` / `SGP4` / `CalPDOP` 步长 | 整秒 / 毫秒 / 秒，PDOP 可使用亚秒步长，换算后至少 1 毫秒 |
| PV 与轨道长度 | 位置和长半轴用米，速度用米每秒 |
| 根数、姿态、视场与夹角结果 | 弧度，视场参数为半角 |
| `SatellitePos.vLLA`、交地区域和过境足迹 | 经度、纬度用度，高度用米 |
| 地面站版 `VisiblePeriod` | 站点经纬度输入为度，实际按椭球面高度 0 米计算 |
| 地面站版 `VisiblePeriod` 输出 | 起止 `BJTime` 字段历史上存放 UTC 日历，持续时间为秒 |
| 星间 `VisiblePeriod`、两个载荷过点接口及 `SolarAltitude` 输出 | 起止 `BJTime` 字段存放北京时间，持续时间为秒 |
| `CalPDOP` 地面站 | 度、度、米 |
| `CalSolarAltitude`、`SolarAltitude`、两种站星夹角入口的地理位置 | 弧度、弧度、米 |

不要仅按 `Pos` 或 `BJTime` 的类型名称推断单位与时区。尤其不能把地面站版 `VisiblePeriod` 返回的 UTC 日历直接作为北京时间重新输入。夹角函数在目标未同时高于地平线时写 `-1`，双星样本数不等时返回空数组。`CalSolarAltitude` 在 JPL 尚未初始化时返回 `-1`。这个数也可能是有效的弧度值，调用前需先检查初始化结果。已初始化但星历越界时返回非有限值，`SolarAltitude` 会放弃本次查询的全部时段。可见弧段接口的空数组既可能表示没有过境，也可能表示输入或传播失败，目前没有独立错误码。

## 初始化与关闭的实际边界

`InitSatelliteToolKit(path, error)` 依次加载 `path/Data/STKData/finals2000A.data` 和 `path/Data/STKData/ephem`，分别供 IERS 地球定向修正和 JPL 星历使用。已经初始化的单例会复用，传入新目录不会自动切换数据。失败会写入错误信息，前一项已经成功加载的数据不会自动回滚。

`InitSatelliteToolKit` 和 `CloseSatelliteToolKit` 互斥。`CloseSatelliteToolKit` 仅关闭 JPL 星历，不释放 IERS，也不重置 GisMath 的椭球。二体和 TLE 传播本身不依赖 JPL，未加载 IERS 时坐标转换使用 Satellite 的零修正回退。涉及太阳和精确地固转换时，应按[验证说明](../Readme.txt)准备外部数据。一次任务涉及多次查询，若要求整段采用同一份外部数据和椭球，请在任务之间切换。同步范围见 [Satellite](../Satellite/README.md) 和 [GisMath](../GisMath/README.md)。

## 对外接口与验证

[公开头文件](../../Inc/SatelliteToolKit/SatelliteToolKit.h)中的 32 个函数声明均有对应的 DLL 导出。旧版缺少 `InsertOribit(const PV&, double)` 的链接符号。使用这一重载时需要更新工具包的导入库和 DLL。使用太阳高度角时段时也需要配套更新 Satellite，以便识别星历越界。

运行样例与回归入口见 [TestSTK](../TestSTK/README.md)。本页描述当前实现和调用边界，具体验证环境与已执行结果以[开发与验证](../Readme.txt)为准。
