# SatelliteToolKit · 卫星任务计算

需要把轨道传播、坐标转换和地面几何组合成卫星任务计算时，使用本模块。它提供轨道采样、载荷可见性、地面交点、星座生成和定位几何等入口。项目全貌见[项目说明](../../README.md)，第三方来源、构建和验收见[开发与验证](../Readme.txt)。

## 职责与代码组织

[SatelliteToolKit.pro](SatelliteToolKit.pro) 将本目录构建为一个库，依赖 [Math](../Math/README.md)、[GisMath](../GisMath/README.md) 和 [Satellite](../Satellite/README.md)。公开接口是全局函数，集中在 [SatelliteToolKit.h](../../Inc/SatelliteToolKit/SatelliteToolKit.h)，输入输出结构在 [SatelliteToolKit_TypeDef.h](../../Inc/SatelliteToolKit/SatelliteToolKit_TypeDef.h)，库的导出宏定义在 [SatelliteToolKit_global.h](../../Inc/SatelliteToolKit/SatelliteToolKit_global.h)。

| 职责 | 公开入口 | 实现文件 |
| --- | --- | --- |
| 外部数据初始化与释放 | `InitSatelliteToolKit`、`CloseSatelliteToolKit` | [SatelliteToolKit_Init.cpp](Src/SatelliteToolKit_Init.cpp) |
| 轨道采样、星座与附近轨道 | `TwoBody`、`SGP4`、`CreateConstellatory`、`CreateConstellatoryBase`、`CallDeribs` | [SatelliteToolKit_Oribit.cpp](Src/SatelliteToolKit_Oribit.cpp) |
| 地面过境与太阳高度角 | `VisiblePeriod`、`CalSolarAltitude`、`SolarAltitude` | [SatelliteToolKit_Period.cpp](Src/SatelliteToolKit_Period.cpp) |
| 单时刻可见性 | `IsVisible`、`EllipseVisible`、`RectangleVisible` | [SatelliteToolKit_Visible.cpp](Src/SatelliteToolKit_Visible.cpp) |
| 载荷交地边界 | `Intersect`、`IntersectCircle`、`IntersectRectangle` | [SatelliteToolKit_Intersect.cpp](Src/SatelliteToolKit_Intersect.cpp) |
| 指向姿态与相交轨道 | `CalPRY`、`InsertOribit` | [SatelliteToolKit_Rotate.cpp](Src/SatelliteToolKit_Rotate.cpp) |
| 站星夹角 | `Cal2SatGroundAngle`、`CalSat2GroundAngle` | [SatelliteToolKit_Angle.cpp](Src/SatelliteToolKit_Angle.cpp) |
| 定位几何 | `CalPDOP` | [SatelliteToolKit_Positioning.cpp](Src/SatelliteToolKit_Positioning.cpp) |
| 本体坐标与遮挡 | `CalSatMatrix`、`InsertEarth`、`InsertEllipseEarth` | [SatelliteToolKitCommon.cpp](Src/SatelliteToolKitCommon.cpp) |

[OrbitSampling.h](Inc/OrbitSampling.h) 是内部的时间、PV 和六根数字段转换入口，声明毫秒二体采样和按历元取得 J2000 状态的共用函数。[SatelliteToolKitCommon.h](Inc/SatelliteToolKitCommon.h) 声明姿态组合、时间检查和视场判定等内部能力。扩展现有任务计算时，先复用这两处。

## 输入与数据流

`Pos` 只保存三个数，既可表示直角坐标，也可表示经纬高或姿态，含义由具体接口决定。`PV` 包含位置和速度。`Kepler` 保存历元及长半轴、偏心率、倾角、升交点赤经、近地点幅角和平近点角。内部六根数向量按 `a, e, i, RAAN, w, MA` 排列，PV 向量按 `x, y, z, vx, vy, vz` 排列。

`Satellite_Element` 同时容纳 TLE、二体根数和带历元的 PV，用 `elemType` 选择有效部分。各函数支持的输入类型不同。

| 调用入口 | 支持的轨道输入 |
| --- | --- |
| 地面站版 `VisiblePeriod` | 直接使用 TLE |
| `CalPDOP` | TLE、二体根数 |
| `CreateConstellatory`、`CreateConstellatoryBase`、`CallDeribs`、`InsertOribit(Satellite_Element, ...)` | TLE、二体根数、带历元的 PV |

轨道计算由 Satellite 的 `CKepler` 或 `CSGP4` 完成，`CCoorSys` 负责坐标系转换。GisMath 根据当前生效的椭球完成经纬高转换和射线求交，Math 提供向量、矩阵与旋转运算。本模块组织这些结果，写入 `SatellitePos` 或 `Period`。

`SatellitePos` 的 `vTimes`、`vJ2000`、`vECF`、`vLLA` 按相同下标对应同一时刻。`Period` 保存起止日历、持续秒数及该段的地面边界点。

### 轨道采样

`TwoBody` 将整秒步长换为毫秒，进入内部 `TwoBodyMilliseconds`。`SGP4` 直接接收毫秒。两者共用 `SampleOrbit` 的时间网格、空间分配和结果写入。

- 二体路径按根数历元计算传播秒数，取得 J2000 PV，再转 ECF。
- TLE 路径取得 TEME PV，分别走 TEME→J2000 和 TEME→ECF，保留各自转换路径。
- ECF 位置经 GisMath 转为经纬高，再与两套 PV 和时间一起写入结果。

起点和终点各保留一次，起止重合时只有一个样本，末段不足一步仍包含终点。`uStepMs` 始终记录毫秒。零步长、换算溢出、非法时间、传播或转换失败返回 `false` 并清空结果，失败样本不会沿用上次输出。

`CalPDOP` 将秒步长四舍五入为毫秒，让所有卫星使用相同网格。它读取各星的 ECF 样本，筛选仰角高于 5° 的卫星，以视线方向组成矩阵求 PDOP。空输入、不支持的类型、传播失败或矩阵求逆返回空结果时，整个调用返回空数组。无可见星的时刻写 0。实现没有单独检查至少四颗可见星，退化几何下的数值仍需调用方判断。

### 可见性与载荷几何

地面站版 `VisiblePeriod` 自行进行 TLE 传播，按轨道周期选择粗采样间隔。粗扫、最近点搜索和进出边界二分共用 `JudgeIsInsert`，由它完成球形遮挡、本体姿态和离轴夹角计算，再按椭圆或矩形视场判定。最近点搜索补充短于粗步长的过境，最终合并重叠或相接的区间，不按持续时间删除短段。

每段的 `Period.vLLa` 有四个点。起始时刻对应下标 0、3，结束时刻对应下标 1、2。每个时刻沿垂直视场两侧各发出一条射线，用 GisMath 求椭球交点。求交或经纬高转换失败时，对应元素保留初始值。四个点只描述起止两端的足迹，完整的单时刻椭圆边界可参考下文的 `IntersectCircle`。

`CalSatMatrix` 以指向地心的方向为本体 Z 轴，按位置与速度的叉积建立其余两轴。矩阵左乘全局向量得到本体分量，局部方向右乘矩阵回到全局。载荷姿态通过内部 `CalRotateMatrix` 和 `CalSatRoteMatrix` 组合，旋转顺序由 `RotateType` 决定。

`IsVisible(Pos, Pos, angle)` 依次接收卫星和站点的地固位置，仰角严格大于阈值时返回 `true`。星间 `IsVisible(PV, PV, angle)` 先复用 `InsertEllipseEarth` 检查两星之间的线段遮挡，再判断观测星本体坐标中的圆锥夹角。`InsertEarth` 保留独立的球形近似，两者不能随意互换。

`Intersect` 实际接收局部方向向量列表，依次旋转、求交并返回经纬高。`IntersectCircle(PV, ...)` 在 `z=1` 平面按水平、垂直半角生成椭圆边界，每隔 1° 取一个方向，再调用 `Intersect`。该链路尚未逐项处理射线求交失败，不宜将任意非空输出视为有效完整边界。

`CalPRY` 根据卫星位置、速度和目标位置求指向姿态。它先用 `InsertEarth` 排除受遮挡的目标，再把视线转到本体系，用四元数求出从本体 Z 轴指向目标的旋转，并按所选轴序分解为姿态角。

### 星座和相交轨道

`CreateConstellatory` 由轨道面数量、每面卫星数和相位因子算出间隔，再调用 `CreateConstellatoryBase`。后者逐面调整升交点赤经，逐星调整平近点角，按模板类型输出。TLE 模板使用平均根数，PV 模板先反算瞬时根数。生成 TLE 时检查转换结果并成对写入两行。调用方应提供正的轨道面数量和每面卫星数。

`CallDeribs` 和 `InsertOribit(Satellite_Element, ...)` 共用 `J2000State`，按各自模型与历元取得状态后调整速度方向并反算根数。前者还会在上一次位置的基础上随机增加偏移。失败分别返回空数组或零初始化的 `Kepler`。

## 单位、时间与错误约定

| 数据或入口 | 当前约定 |
| --- | --- |
| `BJTime` 输入及轨道历元 | 北京时间，内部经 `ToDate` 转为 UTC MJD |
| `SatellitePos.vTimes` | UTC 约简儒略日 |
| `TwoBody` / `SGP4` / `CalPDOP` 步长 | 整秒 / 毫秒 / 秒，PDOP 可使用亚秒步长，换算后至少 1 毫秒 |
| PV 与轨道长度 | 位置和长半轴用米，速度用米每秒 |
| 根数、姿态、视场与夹角结果 | 弧度，视场参数为半角 |
| `SatellitePos.vLLA`、交地区域和过境足迹 | 经度、纬度用度，高度用米 |
| 地面站版 `VisiblePeriod` | 站点经纬度输入为度，实际按椭球面高度 0 米计算 |
| 该 `VisiblePeriod` 的 `Period` | 起止 `BJTime` 字段历史上存放 UTC 日历，持续时间为秒 |
| `CalPDOP` 地面站 | 度、度、米 |
| `CalSolarAltitude`、`SolarAltitude`、两种站星夹角入口的地理位置 | 弧度、弧度、米 |

不要仅按 `Pos` 或 `BJTime` 的类型名称推断单位与时区。尤其不能把 `VisiblePeriod` 返回的 UTC 日历直接作为北京时间重新输入。夹角函数在目标未同时高于地平线时写 `-1`，双星样本数不等时返回空数组。`CalSolarAltitude` 在 JPL 尚未初始化时返回 `-1`。这个数也可能是有效的弧度值，调用前需先检查初始化结果。可见弧段接口的空数组既可能表示没有过境，也可能表示输入或传播失败，目前没有独立错误码。

## 初始化与关闭的实际边界

`InitSatelliteToolKit(path, error)` 依次加载 `path/Data/STKData/finals2000A.data` 和 `path/Data/STKData/ephem`，分别供 IERS 地球定向修正和 JPL 星历使用。已经初始化的单例会复用，传入新目录不会自动切换数据。失败会写入错误信息，前一项已经成功加载的数据不会自动回滚。

`CloseSatelliteToolKit` 仅释放已初始化的 JPL 星历，不释放 IERS，也不重置 GisMath 的椭球。椭球由 `GisMath::InitGis` 管理。二体和 TLE 传播本身不依赖 JPL，未加载 IERS 时坐标转换使用 Satellite 的零修正回退。涉及太阳和精确地固转换时，应按[验证说明](../Readme.txt)准备外部数据。

## 尚未完成的入口

公开头中的声明不等于已有完整功能，当前代码有以下边界。

| 入口 | 实际状态 |
| --- | --- |
| `SolarAltitude` | 采集太阳高度角后调用占位的 `JudgeDataTrend`，始终返回空时段数组 |
| `VisiblePeriod(SatellitePos, SatellitePos, ...)` | 函数体直接返回空数组 |
| `IntersectRectangle(PV, ...)` | 只做相交可能性预判，未生成区域，始终返回空数组 |
| `IntersectCircle(SatellitePos, ...)`、`IntersectRectangle(SatellitePos, ...)` | 函数体直接返回空时段数组 |
| `InsertOribit(const PV&, double)` | 公开头有声明，当前编入的源码没有实现，调用将缺少链接符号 |

运行样例与回归入口见 [TestSTK](../TestSTK/README.md)。本页描述当前实现和调用边界，具体验证环境与已执行结果以[开发与验证](../Readme.txt)为准。
