# GisMath · 地理坐标与测地计算

已知地面站经纬高，要算它的地固位置、卫星相对它的方位和仰角，或两站之间沿地表的距离，都可以从 [GisMath.h](../../Inc/GisMath/GisMath.h) 进入。公开函数和枚举位于 `GisMath` 命名空间，库的导出宏定义在 [GisMath_Global.h](../../Inc/GisMath/GisMath_Global.h)。

[项目总览](../../README.md) · [构建与第三方来源](../Readme.txt) · [工程文件](GisMath.pro)

## 按问题选择接口

| 问题 | 公开函数 | 输入与结果 |
| --- | --- | --- |
| 经纬高和地固直角坐标如何互转 | `LBH2XYZ`、`XYZ2LBH` | 经度、纬度用弧度，高度和 XYZ 用米。标量处理一个点，`Math::CVector` 重载每三个分量处理一个点。 |
| 如何把方向转到站心坐标系 | `GLOBAL2LOCAL`、`LOCAL2GLOBAL` | 根据站点经纬度生成旋转矩阵，或直接转换一组向量。局部三个轴依次为东、北、天（ENU）。 |
| 已知两点，如何求视线方向和直线距离 | `CalAzElGeo`、`CalAzElXYZ` | 分别接收两组经纬高或两组地固 XYZ。方位从北向东量，仰角相对当地水平面，距离为米。 |
| 已知方向和直线距离，终点在哪里 | `GeoCalEndGeo`、`XYZCalEndXYZ` | 给定起点、方位、仰角和距离，按输入坐标类型返回终点。带滚转角的地理坐标重载另见下文。 |
| 已知沿椭球面的距离和起始方位，终点在哪里 | `CalBaiser` | 输入经纬度、方位角和距离，返回终点经纬度。角用弧度，距离用米。 |
| 两点沿地表相距多远 | `CalBaiserF`、`CalArcLen` | 前者给出起点方位、到达终点时的前进方位和距离。后者只取距离，支持 `M`、`KM`、`NMI`。 |
| 多边形围成的面积是多少 | `CalclutaGeoArea` | 按 **经度、纬度交替排列，单位为度**。返回面积绝对值，支持 `Msqu` 和 `KMsqu`，不足三个点返回 `-1`。 |
| 视线能否与地球相交 | `CalLineInterEarth`、`CalLineInterEllipsoid` | 输入三维起点和非零方向。前者取当前椭球，后者显式传入赤道半径和极半径。 |
| 如何应用地图坐标偏移 | `WGS842GJC02` | 使用度，按实现中的固定公式原地给经纬度加偏移。此函数不读取当前椭球，也没有适用区域检查。 |

**选择距离时先确定路径。** 地面两点沿椭球面的距离用 `CalArcLen`。从天线到卫星的空间斜距用 `CalAzElXYZ` 或 `CalAzElGeo`。这两种距离即使端点相同也通常不相等。

## 规则经纬度高程格网

[TerrainGrid.h](../../Inc/GisMath/TerrainGrid.h) 提供纯 C++17 的 `GisMath::TerrainGridView`、`TerrainGrid` 和 `TerrainGridSample`。该接口使用经纬度**度数**，先经度后纬度。调用方负责来源、版本和基准声明，统一高程单位，完成文件解析和转换。此处不读取文件、不推断基准、不做投影或垂直基准转换。

- 传入西南样本中心、经纬两个正格距、行列数、连续双精度样本及可选缺测标记。样本从北向南排，每行从西向东。内存由调用方持有，格网视图存续期间不得移动、释放或更改。数据换版时构造新视图。
- 建立视图时校验有限性、范围、尺寸及样本数量，使用 `IsValid()` 和 `ValidationError()` 判断结果。缺测标记可为指定有限数或显式 NaN。未声明的非有限样本使格网无效。合法负高程与零均保留。
- `Sample(lon, lat)` 与 `Height` 使用同一套格网定位和三角形重心插值。覆盖止于首末样本中心，不外推，不环绕日期变更线。每轴只做一次行列取整。单轴吸附容差上限为 0.001 格，对角线容差为两轴实际容差之和。只有确定远离格线和西北至东南对角线的内点才跳过精细容差计算，靠近边界时仍按坐标和格距求实际容差。
- 采样直接返回格点的原始高程或缺测状态，孤立有效顶点可查。格内先检查两个面共有的西北、东南顶点，再检查所在面的第三点。对角线容差内优先西南面。内部共边先查东侧或南侧单元，只有该侧无有效面才查另一侧，至多访问两个单元。首末行列只查覆盖内的一侧。缺测不跨孔补值，仍按原顺序截断负权重、归一化和加权。
- `BuildIndices()` 返回同一划分下的有效三角形。全缺测格网可以有效但没有可绘制面。仅 `TerrainGridStatus::Valid` 有可用高程，其他状态为 `InvalidGrid`、`InvalidCoordinate`、`OutsideCoverage`、`NoData`，高程为 NaN。`Height()` 只返回高程。
- `ForEachTriangle` 按北行优先遍历每个单元，先西南面再东北面，缺测面也会回调。`IsValidTriangle` 对外部传入的三个索引逐一检查范围和缺测标记。经纬度格网、投影格网和[水文计算](../Hydrology/README.md#共享计算流程)在各自完成空间校验后，共用 `TerrainGridTopology` 的样本检查、单元遍历、三角形划分和有效性判断。
- 每行从西向东处理。带缺测标记时，上一单元的东边成为下一单元的西边。两面共享西北、东南顶点，北侧两点都缺测时，东南点无法用于本格或下一格，可省去这次读取。换行时重新读取西侧两点。
- `BuildIndices()` 未指定缺测标记时按每格六个索引一次分配。指定有限值或 NaN 标记时先统计有效面，再精确分配并按原序写入。若该行所有可能的西北角均缺测，两次遍历都可跳过这一行。全缺测时返回空数组。此优化仅适用于导出有效索引，水文覆盖统计和公开回调仍须访问缺测面。
- [Math 三角网与简单多边形](../Math/README.md#三角网与简单多边形)负责直角坐标系中的三角网求交和简单环剖分。地形插值直接基于地理格网，不从显示网格反算高程。

## 地形定向回归

在 MSVC x64 开发环境中指定 VersionMath 源码根目录为 `VM_ROOT`，指定独立输出目录的绝对路径为 `VM_OUT`，从单独的构建目录执行。复用现有 qmake 设置，无须 Qt 运行时、场景库或地形文件。

```bat
qmake "%VM_ROOT%\Src\GisMath\TerrainCheck.pro" -spec win32-msvc CONFIG+=release "VERSIONMATH_OUT=%VM_OUT%"
nmake release
"%VM_OUT%\TerrainCheck.exe"
"%VM_OUT%\TerrainCheck.exe" --benchmark 9 129
"%VM_OUT%\TerrainCheck.exe" --benchmark-sampling 25 257
```

[TerrainCheck.pro](TerrainCheck.pro) 编译[格网测试](TerrainGridCheck.cpp)及 Math 的三角网和简单环测试。三项均须零失败且退出码为 0。格网回归覆盖负值、实测零、孤点、有限和 NaN 缺测、非方形格网、窄长格网、跨行及跳过整行后的绝对索引。对照 `ForEachTriangle`、`IsValidTriangle` 和 `BuildIndices` 的结果，并用导出三角形的垂直射线命中高程核对缺测区共边的插值。

采样回归覆盖东北角或西南角单侧缺测、对角线优先级、共边回退和首末边界。用格距 1° 和 2⁻⁴²° 对照距格线 0.0005、0.0015 格的内外点，防止把容差上限当作实际吸附范围。

`--benchmark [重复次数] [边长]` 依次测量 `sample`、`indices`、`ray` 和 `polygon`。每格查询一个内点，射线用同一批位置核对 `Sample`，计时不含构树。三个性能入口默认重复 7 次、每边 129 个顶点，允许重复 1～51 次、边长 3～513。

`--benchmark-sampling [重复次数] [边长]` 将同一缺测格网的采样分为四项。`sample` 沿用原西南面内点，`sample_ne` 取东北面内点。`sample_edges` 每格查一次对角线中点、东边中点和南边中点。`sample_vertices` 额外将第 2 行第 2 列设为缺测，逐个查询全部格点。计时含采样及写出结果。比较耗时时须使用相同场景和点数。

`--benchmark-geometry [重复次数] [边长]` 只运行下列七项。格网每边有 N 个顶点，环有 N 个顶点。校验、样本准备和指纹计算均在计时外。统计方法及实测数据见[开发与验证](../Readme.txt)。

| 场景 | 输入 |
| --- | --- |
| `indices` | 与原基准相同，约 1% 顶点为 −9999 |
| `indices_dense`、`indices_marked` | 同一完整格网，前者无标记，后者声明 −9999，索引应完全相同 |
| `indices_sparse` | 除西北单元的三个角外均为 NaN，只保留一个面 |
| `indices_islands` | 每隔 16 行、16 列保留一个 2 × 2 顶点块，其余为 NaN |
| `polygon`、`polygon_convex` | 等角度取点，前者半径交替为 100 和 90，后者半径恒为 100 |

## 源码如何组织

| 文件 | 职责和调用关系 |
| --- | --- |
| [GisMath_Common.cpp](Src/GisMath_Common.cpp) 和 [私有头文件](Inc/GisMath_Common.h) | `InitGis` 选择椭球，`CurrentEllipsoid` 提供只读参数。射线求交在这里解二次方程。 |
| [GisMath_Geographic.cpp](Src/GisMath_Geographic.cpp) | 经纬高与 XYZ 转换调用 [Math](../Math/README.md) 提供的 SOFA 函数。批量接口逐点复用标量实现。测地线和多边形面积调用随库编译的 [GeographicLib C](Src/geodesic.c)。 |
| [GisMath_Transform.cpp](Src/GisMath_Transform.cpp) | 构造站心坐标系，组合局部姿态、偏移和视线运算。使用 Math 的矩阵、向量、极坐标和方位仰角函数。 |

### 椭球参数从哪里来

首次使用时，模块用 `geod_init` 一次构造五个只读椭球，默认选用 WGS84。`InitGis` 原子切换进程共享的当前椭球。`iauGd2gce` 和 `iauGc2gde` 读取同一组 `a、f`，地球求交读取 `a、b`，测地线和面积直接使用整个对象。

`LBH2XYZ` 与 `XYZ2LBH` 的向量重载共用 `ConvertCoordinates`，每批开始时只读取一次当前椭球，切换不会使同一批点混用两套参数。不同调用之间仍可能切换。跨多个接口的任务若要求使用同一基准，应先选好椭球，在任务结束后再切换。不同线程不能独立指定各自的进程默认值。

`GLOBAL2LOCAL` 和 `LOCAL2GLOBAL` 的矩阵重载共用 [LocalRotation](Src/GisMath_Transform.cpp)。在栈上从单位阵依次调用 SOFA `iauRz(lon)` 和 `iauRy(-lat)`，把行重排为东、北、天。逆向在构造结果矩阵前原地转置，避免额外生成旋转矩阵和乘积临时量。

`GLOBAL2LOCAL` 与 `LOCAL2GLOBAL` 的向量重载共用 `TransformCoordinates`，分别选取正向或逆向矩阵，调用 Math 的 `CVecMat::IsValid` 和 `CalReault`。这两组批量接口都支持原地转换。输出较短时按需扩容，较长时保留末尾未使用的分量。

| 枚举 | 参数来源 |
| --- | --- |
| `WGS_84`、`GRS_80`、`WGS_72` | SOFA 的 `iauEform`。首次使用和未知枚举默认选 WGS84。 |
| `BJ_54` | 半长轴 6,378,245 米，扁率 1/298.3。 |
| `CGCS_2000` | 当前实现沿用 GRS80 参数。 |

后两种是工程自己的编号。直接将 4 或 5 传入 `iauEform` 会失败。切换椭球仅改变几何参数，跨大地基准的位置转换还需要相应的基准转换参数。

### 从卫星位置求站心方向

假设地面站与卫星位置都已在同一地固系中，直接调用 `CalAzElXYZ` 即可。需要自行复用矩阵时，按下面的顺序计算。

1. 用 `XYZ2LBH` 得到站点经纬度，再用 `GLOBAL2LOCAL` 构造旋转矩阵。
2. 用卫星位置减去站点位置，得到地固系中的相对向量。旋转矩阵本身不做原点平移。
3. 按 `vENU = R * (rSatellite - rStation)` 计算东、北、天三个分量，其中 `R` 是第一步得到的矩阵。`CVecMat::AzEl` 给出方位和仰角，向量长度就是斜距。

两个 `CalAzElGeo` 重载由 `GeoDeltaToLocal` 在同一椭球下转换两个端点。它与 `CalAzElXYZ` 共用 `GlobalDeltaToLocal`，按目标减起点的顺序求差，再转为站心 ENU 向量。普通重载和 `CalAzElXYZ` 共用方位、仰角及斜距计算，带姿态的重载再做逆旋转。坐标转换失败时保留输出实参，普通重载和 `CalAzElXYZ` 沿用返回值 0，带姿态重载返回 −1。

[地面站可见性判断](../SatelliteToolKit/Src/SatelliteToolKit_Visible.cpp) 使用这条路径。如果起点是 TLE 传播得到的 TEME 坐标，先用 [Satellite 的坐标变换](../Satellite/README.md) 转到地固系。

### 方向、偏移与终点

普通 `GeoCalEndGeo` 和 `XYZCalEndXYZ` 共用 `AzElToLocal`。方位角从北向东为正，输入球坐标函数时换为 `π/2 − 方位角`，角度用弧度，斜距用米。两者和带姿态的重载都通过 `LocalOffsetEndXYZ` 将东、北、天偏移转到地固系，加上起点位置。地理坐标的两个重载由 `GeoEndFromLocal` 用同一椭球完成起点正算和终点反算。

`GeoCalEndGeo` 和 `CalAzElGeo` 的带滚转角重载处理三轴偏移。正算按 `R_z(azim) R_x(-elev) R_y(-roll)` 旋转偏移，得到上述东、北、天分量。反算先求两点地固坐标差，再用 `GLOBAL2LOCAL` 和姿态矩阵的转置还原偏移。零姿态下，输入东向 100 米应还原为局部向量 `(100, 0, 0)`。

## 使用边界

- 批量坐标转换要求非空且分量数为 3 的倍数，调用方应检查布尔返回值。带姿态的偏移重载转换失败时返回 `-1`。部分旧的 `int` 接口固定返回 `0`，不能靠返回值发现所有非法输入。
- `CalBaiserF` 和 `CalArcLen` 共用 [InverseGeodesic](Src/GisMath_Geographic.cpp)，每次反算读取一次当前椭球。只求弧长时不给 `geod_inverse` 传方位输出，省去方位角求值和归一化。`WGS842GJC02` 的经纬偏移共用根式、乘积和相同的正弦项。
- `CalBaiserF` 的第二个方位遵循 [geod_inverse](Inc/geodesic.h) 的终点前进方向。需要从终点指向起点的方位时，可交换起终点后读取第一个方位。
- 射线求交主要用于从椭球外部向地面投射。起点在椭球内部时，当前选根逻辑可能取到反方向的交点。判断两点间的遮挡还要比较交点距离与线段长度，见 [InsertEllipseEarth](../SatelliteToolKit/Src/SatelliteToolKitCommon.cpp)。

[回归测试](../TestSTK/Src/Regression.cpp) 中的 `GisRegression` 覆盖五种椭球、并发切换时同一批赤道与极点对应的长短半轴配对、批量原地转换、赤道正东直线终点、赤道弧长、极轴和测地线正反算，`GisOffsetRegression` 覆盖零姿态与非零姿态的偏移往返。
