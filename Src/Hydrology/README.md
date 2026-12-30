# Hydrology · 静态库容与两期冲淤

[公开接口](../../Inc/Hydrology/Volumes.h)是独立的 C++17 头文件。接入方准备已核准的样本、统一的量测基准、水平面积和计算范围，再调用 `Hydrology::Storage` 或 `Hydrology::Compare`。模块复用 [GisMath 的格网](../GisMath/README.md#规则经纬度高程格网)和 [Math 的补偿求和](../../Inc/Math/CompensatedSum.h)，不依赖界面、地图或 GIS 运行时。完整用例见 [VolumesCheck.cpp](VolumesCheck.cpp)。

## 经纬度入口与通用计量规则

- `Survey` 是来源和只读格网视图。调用完成前保持样本存活且不变。要求非空工程、来源和正版本。原地理入口仅接受 `EPSG:4326` 经纬度、`WGS84_ELLIPSOID_METRE` 椭球高和单位 `m`。水位 `Levels` 必须同工程、同高程基准、同单位，另带来源和正版本。未经核准的水尺读数、正常高、地方基准和投影坐标不能直接交给地理入口。下文另列受支持的 NAD83 投影入口。
- 样本中心为**顶点**，按北行到南行、行内自西向东排列。域覆盖首末样本中心之间的区域。用西南样本中心和东西、南北正步长描述网格。两期必须与唯一的 `Domain.layout` 在形状、原点和分辨率上精确一致，不容差对齐、不重采样。同源要求新版本严格递增。异源时调用方确认测期并指定先后。
- `Domain` 指定工程、边界和水平面积各自的来源标识及版本。按北行优先传入 `(columns-1) × (rows-1)` 个 `Cell`。边界掩膜按整个单元纳入或排除，不裁剪边界穿过的部分单元。每个纳入单元必须显式提供两个三角形的正、有限**水平面积**，单位 `m2`。西南面为西北、西南、东南，东北面为西北、东南、东北。排除单元面积可填 0。经纬度步长仅用于标识格网。不要用度数相乘、坡面面积或显示网格估算面积。接口校验数值和标识，无法认证面积测量或边界授权。
- 显式 NoData 可为有限数或 NaN，任一个顶点缺测就排除该面。两期取共同有效面。0 和负高程在未被声明为缺测时有效。单点能查到高度不代表可贡献面积。
- 结果保存 `current` 和适用的 `previous`、格网、完整边界掩膜及面积、各版本、缺测标记、水位、单位和规则名。原始测量文件及基准转换记录由调用方按版本留存，方可复算。

## NAD83 UTM 15N 工程网格

[ProjectedVolumes.h](../../Inc/Hydrology/ProjectedVolumes.h) 的 `Hydrology::Projected::Storage` 和 `Compare` 接受已经配准的投影网格。旧地理入口仍拒绝投影数据。两个入口共享三角面索引、缺测判定、掩膜和覆盖面积准备、正值积分与冲淤累加。投影入口独立保留源布局和单位，不改变旧结果类型。VMap 的地理图层不直接接收这个布局。

| 输入 | 当前唯一支持的投影约定 |
| --- | --- |
| 平面 | 来源和布局标识均为 `NAD83_UTM15N_Foot_US`。这是本模块约定的 NAD83 UTM 15N，中央经线 −93°，比例 0.9996，假东 1,640,416.66667 美国测量英尺，假北 0。布局另填 `horizontalUnit = "Foot_US"`。不可用米制 EPSG:26915 替代 |
| 布局 | 西南样本中心的东坐标、北坐标及两个正步长，均为美国测量英尺。北行在前，列自西向东。各期与域精确对齐，不支持旋转、重采样或窗口自动裁剪 |
| 垂直 | 地形和水位均为 `NAVD88`、`Foot_US`。先按源数值判别 NoData，再按 [美国测量英尺定义](https://www.nist.gov/pml/us-surveyfoot) 乘 1200/3937 换算成米，仍是 NAVD88。没有转换成椭球高 |
| 积分面积 | 由外部提供、经确认的水平面积 `m2`，每单元分别传入两面面积。坐标步长不决定积分权重。若源面积为平方美国测量英尺，接入前须按换算系数的平方换算并核准面积口径 |

可用 `Hydrology::Projected::FromNorthUpGeoTransform(columns, rows, gt, horizontalCrs, horizontalUnit)` 接入 [GDAL 六参数](https://gdal.org/en/stable/tutorials/geotransforms_tut.html)。传入原始角点变换，不能事先平移半格。函数以像素坐标 `(0.5, rows - 0.5)` 取得西南样本中心。仅接受上表的平面声明、`GT1 > 0`、`GT5 < 0` 和 `GT2 == GT4 == 0`。无效时返回 `std::nullopt`，调用方必须停止接入，禁止丢掉斜项再构造 `Layout`。手工构造的布局没有原始变换，无法反查被丢弃的斜项。该函数不读取文件，也不处理高程、坐标转换或面积权重。

`VolumesCheck` 把列向量 (10, 4) m、行向量 (3, −8) m 等比换成美国测量英尺后验证拒绝。两向量张成的样本中心单元面积为 92 m²。另用正北向 11.5 m × 8 m 的等面积单元，外部指定两面各 46 m²。平底水深 2 m 时体积为 184 m³，床面从西向东由 0 m 线性升至 2 m、水位为 1 m 时水面为 46 m²、体积为 23 m³。原点为 0 和 10¹² 美国测量英尺时分别验算。大坐标仅用于数值稳定性检查。

接入方要核实真实 CRS、基准、单位、原始掩膜和水平面积来源。接口只校验声明、有限值和布局一致性，不校验坐标所在分区，不猜测未声明的有限缺测码。缺少声明或基准不符时禁止改标签重试。模块不执行投影、基准或地球重力模型转换。水位及库容曲线输出为米、平方米、立方米，`metadata.waterLevels` 仍保存原水位及单位。两期结果保留两套布局、缺测标记和来源版本。部分覆盖只可使用有效面小计。

```cpp
#include <Hydrology/ProjectedVolumes.h>
namespace P = Hydrology::Projected;
void Example()
{
    const double bed[] = {550, 550, 550, 550};
    P::Layout layout{2, 2, 1800000, 13000000, 3, 3, "NAD83_UTM15N_Foot_US", "Foot_US"};
    P::Survey survey{{"demo", "bed", 1, layout.horizontalCrs, "NAVD88", "Foot_US"},
                     {layout, bed, 4, -9999.0}};
    // 人工平面样本，每个三角形的已知面积为 4.5 平方美国测量英尺。
    constexpr double a = 4.5 * P::FootUSInMetres * P::FootUSInMetres;
    P::Domain domain{"demo", "boundary", 1, "manual-area", 1, "m2", layout, {{true, a, a}}};
    Hydrology::Levels levels{"demo", "stage", 1, "NAVD88", "Foot_US", {549, 550, 552}};
    const auto result = P::Storage(survey, domain, levels);
    // 仅 Complete、Partial 提供数值。此样本 Complete，第三点约 0.509706297 m³。
    const double raised[] = {552, 552, 552, 552};
    auto next = survey;
    next.source.version = 2;
    next.grid.elevations = raised;
    const auto change = P::Compare(survey, next, domain);
    // 此样本 Complete，淤积 0.509706297 m³，冲刷 0。
}
```

`VolumesCheck` 和可选 RK4 构建均覆盖这组手算网格、独立水平面积、缺测、错位、单位及基准误用。RK4 参考只针对原有合成样本。投影样本未使用整湖数据，不证明实际测量精度。


## 规则与状态

沿用栅格面积积分和两期地形差分方法。规则 `linear_NW_SE_horizontal_area_positive_part_v1` 在每个三角形内按顶点线性变化，以输入水平面积为权重。库容用水位减底高程，淤积用新高程减旧高程，冲刷取相反数。三者复用 `Detail::IntegratePositiveSorted` 求正值区域水平面积和体积。

全正的面按面积乘三个顶点值的平均数积分，全非正贡献 0。跨零时沿边线性求零交点，对正值小三角形或四边形积分。水面面积只计严格正水深，水平面刚好等于水位时为干。此法在上述分片线性模型内解析积分，允许部分浸湿，仍受原始分辨率、对角线选择、测量误差和掩膜离散化影响。无水系连通性判断，不模拟流量、洪水演进或闸门运行。冲淤为几何体积，不能直接换算为湿泥或干泥质量、可清运方量。

`Storage.points` 按原水位顺序返回水位 m、水面面积 m² 和几何库容 m³。升序输入给出非降曲线，保留重复水位。`Compare.covered` 分列非负淤积量、非负冲刷量及有符号净变化 m³。净值按有符号高差另行补偿累计，避免两个大总量相减丢失小净值。只在 `indices` 给出的共同有效面使用 `vertexChangeM`。禁止用非 NaN 顶点自行补面。

| 状态 | 使用约束 |
| --- | --- |
| `Complete` | 本次掩膜内全部面有效。只说明数据覆盖完整。 |
| `Partial` | **仅有效面积小计**。同时呈现 `boundaryAreaM2`、`validAreaM2`、`missingAreaM2`、`coverageFraction`。不外推，不作全区总数。 |
| `NoCoverage` / `EmptyBoundary` | 无共同有效面或边界为空。无曲线点、无冲淤量。零分母时覆盖率字段 0，须先看状态。 |
| `InvalidInput` / `Incompatible` / `StaleSource` / `NumericError` | 数据无效、不兼容、版本失效或数值溢出。检查 `error`，不得使用数量或把默认字段当测量值。 |

### 共享计算流程

经纬度和投影入口都使用 [Volumes.h](../../Inc/Hydrology/Volumes.h) 中的 `StorageWorkflow`、`CompareWorkflow`。坐标系、垂直基准、布局和单位检查由各自的 `ValidateSpace` 执行。两期比较先检查前期来源及空间条件，再检查公共域的边界、掩膜和水平面积，随后核对后期来源、格网与同一域是否匹配。公共面积只扫描校验一次。两期样本仍各自校验。

- [GisMath](../GisMath/README.md#规则经纬度高程格网) 统一生成三角形并判断缺测。`PrepareFaces` 在边界内分别累计总面积、有效面积和缺测面积。两期格网与公共域完全对齐后，前期可直接用 `IsPresent` 对同一组三个索引检查原始样本。两期各用自己的缺测标记，投影入口先判缺，再换算为米。
- `PrepareFaces` 遇到首个有效面才分配每单元一字节的掩码，低两位分别表示西南面和东北面，并统计有效面数。`VisitPreparedFaces` 复用格网单元遍历，按原序恢复索引，从域读取对应水平面积。库容与冲淤共用该流程，冲淤按有效面数预留输出索引。
- 计算库容时，单水位直接积分。多个水位换算为米后按首次出现的顺序去重，只合并数值相等的水位，不按容差合并。结果按原请求顺序写回，保留重复项和各自的正负零符号。多个水位出错时，仍报告最早请求的错误。
- 经纬度和投影共用 `AccumulateStorage` 与 `AccumulateStorageLevels`。每个有效面只读取、换算和排序一次高程，投影高程在进入水位循环前由 `Foot_US` 换算为米。邻面可能再次读取同一顶点，库容计算不分配整幅米制副本。
- 不同水位超过一个时，按整批水位的最小值减最高顶点、最大值减最低顶点检查每个面的水深范围。两端均有限才可跳过逐水位溢出检查，若最高水位也未超过最低顶点，则跳过整面。单水位或无法证明安全时，逐水位检查两端水深，保留全干面负溢出和错误顺序。中间水深只在有水时计算。各水位仍用 `Math::CompensatedSum` 按原面序累计。
- 计算冲淤时，共同有效面首次使用一个顶点时把两期高程分别换算后求差，写入 `vertexChangeM`。其他面直接读取这个值，没有共同有效面使用的顶点保持 NaN。每面只排序一次，逆序取负得到冲刷侧。净变化仍按原顶点顺序独立补偿求和。
- `Product` 在编译时确定因子数，面积和体积的乘积至多有 5 个因子。当各因子均在 [2⁻²⁰⁰, 2²⁰⁰] 内时，任何部分积都落在 [2⁻¹⁰⁰⁰, 2¹⁰⁰⁰] 内，按原顺序直接相乘即可。其他情况保留 `frexp` 和 `scalbn` 的缩放路径，避免极端量级的中间溢出或下溢。
- 仅一个顶点在水下时，常规量级的面积和体积共用按原顺序计算的 `(面面积 × u) × v`，其中 u、v 为两条边的淹没比例。极端值仍由全部原始因子求体积，避免淹没面积下溢成零时丢失可表示的体积。两个顶点在水下时复用 `(1−u) × v`。库容和冲淤使用同一个湿区积分实现。

设单元数为 C、有效面数为 F、请求水位数为 L、不同的米制水位数为 U。存在有效面时，临时面掩码占 C 字节，第二遍扫描 C 个单元。空边界和全缺测不分配此掩码。极稀疏时按单元分配可能比只保存少数有效面占用更多空间。按水位建立索引平均耗时为 O(L)。库容的水位范围只求一次，每面只排序一次，最坏检查 F × U 组面和水位，累加器空间与 U 成正比。冲淤复用结果中的逐顶点差分数组。临时数据仅在调用内使用，结果保留域与来源元数据。

### 现有积分器的适用范围

[Math](../Math/README.md) 的 `CDE::Integ`、`CRK4::Step`、`CRKF78::Step`、`CGJ4::Step` 通过微分方程回调推进状态。直接用于本题仍须先求各面在不同水位的湿面积和断点，处理掩膜、缺测及正负分量。生产路径用同一套解析面公式和 `Math::CompensatedSum`，避免额外步进和回调。现有测地线 C 实现的 `accadd` 是其私有函数。通用累加器没有复制或改动该第三方实现。

## 调用示例

以下仅为合成算例。水平面积来自测试输入，与地理标签无换算关系。

```cpp
#include <Hydrology/Volumes.h>

void example()
{
    using namespace Hydrology;
    double oldZ[] = {-2, -2, -2, -2}, newZ[] = {0, 0, 0, 0};
    Survey before{{"A", "bed", 1, "EPSG:4326", "WGS84_ELLIPSOID_METRE", "m"},
                  {2, 2, 110, 30, 0.001, 0.001, oldZ, 4, -9999}};
    Survey after = before;
    after.source.version = 2;
    after.grid.elevations = newZ;
    Domain domain{"A", "mask", 1, "horizontal-areas", 1, "m2",
                  {2, 2, 110, 30, 0.001, 0.001, "EPSG:4326"}, {{true, 3, 6}}};
    Levels levels{"A", "level", 1, "WGS84_ELLIPSOID_METRE", "m", {0, 1, 2}};
    auto curve = Storage(after, domain, levels);
    auto delta = Compare(before, after, domain);
    if (curve.status != Status::Complete || delta.status != Status::Complete) return;
    // 0, 9, 18 m³. Deposition 18 m³, erosion 0 m³.
}
```

## 可复跑验收

在 MSVC x64 和 Qt 6 的命令行中设置 `VM_ROOT` 为本仓根目录，`VM_OUT` 为独立输出目录。在已有的独立构建目录运行以下命令。纯数值检查不链接 Qt 或 Math 动态库。

```bat
qmake "%VM_ROOT%\Src\Hydrology\VolumesCheck.pro" -spec win32-msvc CONFIG+=release "VERSIONMATH_OUT=%VM_OUT%"
nmake /NOLOGO release
"%VM_OUT%\VolumesCheck.exe" "%VM_ROOT%\Src\Hydrology\fixtures\flat-zones"
"%VM_OUT%\VolumesCheck.exe" --benchmark 5 257
"%VM_OUT%\VolumesCheck.exe" --benchmark-storage 7 257
```

在另一构建目录可额外使用配套的既有 Math 库。设置 `VM_LIB` 为包含 `Math.lib` 和 `Math.dll` 的目录。

```bat
qmake "%VM_ROOT%\Src\Hydrology\VolumesCheck.pro" -spec win32-msvc CONFIG+=release CONFIG+=rk4_reference "VERSIONMATH_REFERENCE_LIB=%VM_LIB%" "VERSIONMATH_OUT=%VM_OUT%"
nmake /NOLOGO release
set "PATH=%VM_LIB%;%PATH%"
"%VM_OUT%\VolumesCheckRK4.exe" "%VM_ROOT%\Src\Hydrology\fixtures\flat-zones"
```

两种入口均要求成功读取固定样本、退出码 0 且零失败。本轮在 Windows x64 上运行了 Release 的 `TerrainCheck`、`VolumesCheck` 和链接 `Mathd.dll` 的 Debug `VolumesCheckRK4d`。常规浮点断言为 `|实测−期望| ≤ 1e−11 × max(|期望|, 1e−300)`，仅衡量合成数据的数值误差。测试还覆盖掩膜、升降坡、零值、异期缺测交集、错位、错误基准、版本和极端量级。参考模式单独调用 [CRK4::Step](../Math/Src/RK4.cpp)，按独立解析面积做八步积分。6 m² 斜坡的面积函数为 3H，H 从 0 到 2 得 6 m³。差分坡面正、负层面积分别为 2−H 和 4−H，积分到各自端点得 2 和 8 m³，净变化 −6 m³。RK4、手算和公开接口一致。

两个坐标入口都核对共享顶点、非均匀面权重、掩膜外 NaN、正负冲淤量、乱序水位及不相邻的重复水位。分别把正负零对应的水位符号及积分结果与逐项调用核对。用前期零值标记、后期 NaN 标记验证跨行单面顺序、有效零高程、共同有效范围及无共同覆盖。多个水位在不同单元溢出时，检查返回首个请求水位的错误，并清空曲线和覆盖数值。另用全干面第二个水位的负溢出和单湿顶点面积下溢但体积非零的解析样例验证数值边界。

`--benchmark [重复次数] [边长]` 单独运行合成网格，默认 7 次、129 个顶点一边。重复次数为 1～51，边长为 3～513。经纬度和投影各计时单水位、16 个含重复值的乱序水位和两期冲淤。掩膜和输入样本在计时前构造，每次调用包含格网校验、覆盖准备和完整结果生成。对照同一坐标入口的新旧结果，原始单位不同的两种入口可能有换算舍入差异。统计办法与本机结果见[开发与验证](../Readme.txt)。

`--benchmark-storage [重复次数] [边长]` 使用相同参数范围。`geo_storage16` 和 `projected_storage16` 沿用 16 个乱序请求，其中 15 个互异。`projected_unique16` 改用 16 个互异水位。`projected_dry16` 和 `projected_wet16` 分别在所有有效面全干和全湿时测量。各项均返回完整的 16 个结果，投影输入先按美制测量英尺构造。

### 同一米制样本的外部对照

[flat-zones](fixtures/flat-zones) 提供三幅 5 × 2 的 ASCII 像元栅格、[水位](fixtures/flat-zones/levels.csv)及[手算值](fixtures/flat-zones/expected.csv)。每格 10 m × 10 m，前期全为 −1 m，掩膜纳入高程 +1 m 的三格和 −2 m 的四格，共 700 m²。平台间留有排除列，选中像元均为常高。测试在检查相邻选中格共享顶点一致后展开为 6 × 3 顶点，给每面 50 m²，地理标签仅用于索引。仅此构造保证像元法和三角面法可直接对照。**不要把该米制测试 ASC 当作经纬度工程文件导入 VMap，也不要把任意像元中心 DEM 直接改作等值顶点。**

| 水位 m | −2 | −1 | 0 | 1 | 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 水面面积 m² | 0 | 400 | 400 | 400 | 700 |
| 库容 m³ | 0 | 400 | 800 | 1200 | 1900 |

淤积 600 m³，冲刷 400 m³，净增 200 m³。已在样本目录用 `sqlite3 -batch -bail :memory: ".read reference.sql"` 运行[独立逐格求和](fixtures/flat-zones/reference.sql)，与上述值及 C++ 结果在阈值内一致。SQL 只适用于这一无缺测的对照样本。SQLite 是通用数值交叉检查。

下列 GIS 对照依据官方说明整理。本机未发现 QGIS 或 GRASS，**尚未实际运行**。本实现只参考公开方法，没有引入它们的源代码或运行库。复跑时使用单独的合成米制平面工程，例如给这三幅无投影文件统一指定 EPSG:32650。保持原点、像元大小、范围及方向，禁止重采样。该指定只适用于此夹具。

1. [QGIS Raster Surface Volume](https://docs.qgis.org/4.4/en/docs/user_manual/processing_algs/qgis/rasteranalysis.html#raster-surface-volume)。用栅格计算器生成 `("boundary@1" = 1) * (2 - "current@1")`。对输出运行 `native:rastersurfacevolume`，`LEVEL=0`、`METHOD=0`，核对正体积。对 `("boundary@1" = 1) * ("current@1" < 2)` 同样积分，数值即湿面积。按表替换水位 2。对差值 `("boundary@1" = 1) * ("current@1" - "previous@1")` 和其相反数分别取正体积，原差值用 `METHOD=2` 验净值。
2. [GRASS GIS r.volume](https://grass.osgeo.org/grass-stable/manuals/r.volume.html)。在独立米制工程中从样本目录执行下例，确保计算区域与输入格网一致。按表替换深度和湿面积表达式中的水位 2，给不同输出使用独立名称。比较 volume 列，湿指示值的积分表示水平面积。

```sh
r.in.gdal -o input=previous.asc output=prevbed
r.in.gdal -o input=current.asc output=newbed
r.in.gdal -o input=boundary.asc output=boundary
g.region raster=newbed
r.mapcalc "zone = if(boundary == 1, 1, null())"
r.mapcalc "depth = max(2.0 - newbed, 0.0)"
r.mapcalc "wet = if(newbed < 2, 1.0, 0.0)"
r.mapcalc "dz = newbed - prevbed"
r.mapcalc "deposit = max(dz, 0.0)"
r.mapcalc "erode = max(-dz, 0.0)"
for raster in depth wet deposit erode dz
do
    r.volume -p input="$raster" clump=zone
done
```

正式计量前还须用测绘签发的多期同基准数据、已复核水平面积和边界，独立核验断面、覆盖率、分辨率收敛和误差限。此处不提供行业精度承诺。
