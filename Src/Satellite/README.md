# Satellite · 时间、坐标与轨道

需要把日期转换为轨道计算时间、传播卫星状态、切换参考系，或计算摄动加速度时使用本模块。项目整体入口见[仓库总览](../../README.md)，构建、第三方来源和验收记录集中在[开发与验证](../Readme.txt)。本页说明当前公开能力、实现组织和调用约定。

## 模块组织

[Satellite.pro](Satellite.pro) 生成不依赖 Qt 运行时的库，依赖 [Math](../Math/README.md) 的向量、矩阵、插值和 SOFA，以及 [GisMath](../GisMath/README.md) 的地理坐标转换。公开头位于根目录 `Inc/Satellite`，自有实现位于本目录 `Src`，地球定向与参考系旋转放在 [EarthRotation.h](Inc/EarthRotation.h)，其他内部共享算法见 [CommonAlgorithm.h](Inc/CommonAlgorithm.h) 和 [CommonAlgorithm.cpp](Src/CommonAlgorithm.cpp)。

命名空间沿用现有接口。时间和坐标类主要在 `Aerospace`，轨道与光学类在 `Satellite`，受力和大气在 `Physical`。重力场读取类实际位于拼写为 `Phycical` 的命名空间，调用时需保留该名称。

| 职责 | 公开入口 | 实现文件与当前能力 |
| --- | --- | --- |
| 日期存储与日历表示 | [Date.h](../../Inc/Satellite/Date.h) · `CDate`、`DATE_TYPE` | [Date.cpp](Src/Date.cpp) 保存 UTC MJD，转换日历与 JD，支持北京时间显示、按天加减和秒的小数位设置 |
| 时间尺度转换 | [TimeSys.h](../../Inc/Satellite/TimeSys.h) · `CTimeSys` | [TimeSys.cpp](Src/TimeSys.cpp) 从 UTC 得到 TAI、TT、UT1、GPS、TCG、TCB 和 TDB |
| 地球定向数据 | [IRESInfo.h](../../Inc/Satellite/IRESInfo.h) · `CIRESInfo`、`BulletinB` | [IRESInfo.cpp](Src/IRESInfo.cpp) 读取 finals2000A 格式，查询极移与 UT1−UTC，另有 UT2−UT1 周期近似 |
| 参考系旋转 | [CoorSys.h](../../Inc/Satellite/CoorSys.h) · `CCoorSys` | [CoorSys.cpp](Src/CoorSys.cpp) 提供 TEME、J2000、MOD、TOD、GCRF、ECF 和 VVLH 之间已列出的旋转，部分入口支持批量向量 |
| 二体椭圆传播与根数 | [Kepler.h](../../Inc/Satellite/Kepler.h) · `CKepler` | [Kepler.cpp](Src/Kepler.cpp) 包含状态传播、位置速度反算根数、双位置定轨、近点角换算、RIC 相对状态、瞬时与平均根数转换、TLE 格式生成 |
| J2 长期漂移近似 | [J2.h](../../Inc/Satellite/J2.h) · `CJ2` | [J2.cpp](Src/J2.cpp) 预计算升交点赤经和近地点幅角的漂移率以及修正后的平近点角速度，交给共用传播函数 |
| TLE 传播 | [SGP4.h](../../Inc/Satellite/SGP4.h) · `CSGP4` | [SGP4.cpp](Src/SGP4.cpp) 封装 TLE 解析、历元和根数读取、TEME 状态传播，模型在 [ValladoSGP4.cpp](Src/SGP4/ValladoSGP4.cpp) |
| 行星星历 | [JPLEphemeris.h](../../Inc/Satellite/JPLEphemeris.h) · `CJPLEphemeris`、`PLANET_TYPE` | [JPLEphemeris.cpp](Src/JPLEphemeris.cpp) 封装二进制 DE 星历，查询太阳、月球和目标天体相对指定中心的位置，底层读取在 [jpleph.cpp](Src/jpl_eph/jpleph.cpp) |
| 大气密度 | [Atmosphere.h](../../Inc/Satellite/Atmosphere.h) · `CAtmosphere`、`AtmosModel` | [Atmosphere.cpp](Src/Atmosphere.cpp) 选择 Harris–Priester、NRLMSISE-00 或 1976 标准大气，其中 Harris–Priester 和 1976 标准大气的公式位于 `CommonAlgorithm.cpp` |
| 重力场系数文件 | [STKGraveModel.h](../../Inc/Satellite/STKGraveModel.h) · `CSTKGraveModel` | [STKGraveModel.cpp](Src/STKGraveModel.cpp) 读取 STK `.grv` 的名称、阶次、GM、参考半径和系数，提供原系数与去归一化系数矩阵 |
| 摄动加速度 | [Force.h](../../Inc/Satellite/Force.h) · `CForce` | [Force.cpp](Src/Force.cpp) 提供球谐引力、带谐与田谐项、光压、大气阻力、第三体引力和后牛顿项，返回加速度供上层积分 |
| 光照与传播修正 | [OpticalAlg.h](../../Inc/Satellite/OpticalAlg.h) · `COpticalAlg` | [OpticalAlg.cpp](Src/OpticalAlg.cpp) 提供圆锥阴影可视因子、对流层折射，以及有使用限制的历史上下行光行近似 |
| 动态库符号 | [SAT_global.h](../../Inc/Satellite/SAT_global.h) · `ALGORITHM_EXPORT` | 配合工程中的 `ALGORITHM_LIBRARY` 决定导入与导出，无独立业务实现 |

三组内置第三方代码分别位于 `SGP4`、`jpl_eph`、`NrlMsise_00` 的私有头和源码目录。SOFA 由 Math 唯一编译，本模块通过 Math 链接使用，不另编一份 SOFA。项目常数入口是 [VersionMathCommon.h](../../Inc/VersionMathCommon.h)。第三方版本、许可和升级边界统一查阅[开发与验证](../Readme.txt)。

## 典型调用链

### 从 TLE 得到地固位置

1. 用两行 TLE 构造 `CSGP4`，先检查对象的布尔值或 `SetTLE` 返回值。
2. 将目标时刻的 UTC MJD 传入 `CalPV`，得到 TEME 下的六维位置速度，检查结果是否为空。
3. 用同一 UTC MJD 调用 `CCoorSys::TEME2ECF` 得到地固向量。需要 J2000 时使用 `TEME2J2000`。
4. 经度、纬度和高度交给 GisMath 处理。轨道序列采样、可见时段和更高层业务见 [SatelliteToolKit](../SatelliteToolKit/README.md)。

SGP4 固定采用 WGS72、改进模式和非交互解析，历元保留 JD 整数与小数两部分。封装负责在千米与米之间换算。`SetTLE` 失败会清空旧轨道，之后可重新设置有效 TLE。直接读取 `GetTleInfo()` 返回的 `elsetrec` 时，调用方需使用当前[第三方头文件](Inc/SGP4/SGP4.h)重新编译，并同时考虑 `jdsatepoch` 和 `jdsatepochF`。

### 从经典根数传播与反算

经典根数顺序为 `(a, e, i, Ω, ω, M)`，其中 `a` 为米，角度为弧度，传播时间 `dt` 为相对历元的秒数。`CKepler::State`、`CKepler::CalPV` 和 `CJ2::CalPV` 共用 [PropagateEllipticState](Src/CommonAlgorithm.cpp)，从历元根数直接算出惯性系六维状态。每次调用都用相对历元的 `dt` 推进平近点角，解开普勒方程，计算轨道平面内的位置和速度，再把两者旋转到惯性系。`dt` 为零时直接使用初始平近点角。按任意顺序查询正、负时间不会累积上一次的传播结果。

- 静态 `CKepler::State` 使用传入的中心引力参数和 `√((1−e)(1+e))`，只在传播时间非零时计算平均角速度。
- 二体与 J2 实例由 `PrepareEllipticState` 用地球引力参数准备平均角速度、`√(1−e²)`、速度因子和六维状态缓冲区。`CKepler::CalPV` 使用平均角速度和预先缓存的四元数。`CJ2::CalPV` 传入修正后的平近点角速度和两项漂移率，传播时分别用 `Ω₀ + Ω̇ dt` 和 `ω₀ + ω̇ dt` 更新升交点赤经与近地点幅角。J2 仍采用原有的长期漂移近似。

`Elements(GM, PV)` 和 `ClassicalElements` 通过 `StateToElements` 统一校验六维状态，分离位置和速度并计算地心距离、速度平方及半长轴倒数。前者沿用椭圆反算，后者在半长轴倒数为正时进入同一计算。近圆轨道保留偏心率与相位，赤道和逆行轨道通过轨道面投影计算纬度角。圆轨道、赤道轨道的部分角不唯一，应以根数重建的位置速度验证可逆性。`ClassicalElements` 的非椭圆反算与双位置 `Elements` 各自保留。`State` 只用于椭圆传播。

`Instant2Mean` 和 `Mean2Instant` 在 [CorrectShortPeriod](Src/Kepler.cpp) 中对输入根数调用一次 `Short2`，分别扣除或加上短周期项。原反算循环每次用相同输入求修正，首次残差还依赖未赋值的输出。现在直接计算，保留原公式和角度归一化。两次转换的输入会变化，往返不保证严格互逆。输入不足六维时两个入口均返回六个零。

`Short2` 复用相同的 `pow(1−e², −1.5)` 幂值。`MeanAnom` 在求半径与近点角时复用真近点角的余弦和偏心率平方，保留椭圆和双曲线分支，偏心率恰为 1 时沿用直接返回输入真近点角的行为。

`Classical2TLE` 按传入根数和 JD 历元生成文本，角度在写入固定列时归一化。当前没有自动将任意输入参考系转换为 TEME 的步骤。SGP4 读取的平均根数与普通二体瞬时根数也有各自的模型含义，生成文本不等于完成精密轨道拟合。

### 组合星历、密度与受力

先用 `CJPLEphemeris::Init` 打开星历文件，再以 `CTimeSys(utcMjd).GetTT()` 查询日月位置。按具体受力接口准备同一惯性系下的位置、速度，以及惯性系到地固系的旋转矩阵。非球形引力还需 `CSTKGraveModel` 提供 GM、参考半径和适合该算法的系数矩阵。`AccelHarmonic` 使用未归一化系数，`ZonalHarmonic` 与 `TesseralHarmonic` 使用归一化系数。

`CForce` 计算单项加速度，不在内部调度数值积分或自动求和。光压默认表面垂直入射，阴影因子需由调用方按需求结合 `COpticalAlg::Shadow` 使用。大气阻力通过 `CAtmosphere` 选择密度模型，并保留接口所要求的坐标旋转约定。

## 时间、坐标与数据约定

- 位置速度向量顺序为 `(x,y,z,vx,vy,vz)`，通常使用米和米每秒，受力结果为米每平方秒。三维位置、六维状态和批量三分量向量需按具体入口准备。
- `CDate` 内部保存 UTC MJD。日历构造函数默认按北京时间解释，MJD 构造函数默认 UTC，建议显式指定 `DATE_TYPE`。`SetDateType` 改变日历显示方式，`GetMJD()` 仍返回 UTC。日期加减的单位为天，布尔有效条件实际为 MJD 大于零。
- `CTimeSys` 从 UTC 出发。TAI 与 TT 依赖 SOFA 的闰秒数据，UT1 依赖 IERS，TCB 还包含项目保留的周期近似。不要将这些时间尺度的 MJD 混用。
- `CCoorSys` 的日期参数按 UTC 输入，内部为岁差章动取 TT，为地球旋转取 UT1。J2000 到 MOD、TOD、TEME 共用 `DateRotation` 完成日期检查、UTC 到 TT 转换及矩阵构造。MOD 和 TOD 分别使用 `iauPmat76` 与 `iauPnm80`。TEME 和 ECF 相关变换通过 `ProjectPrecessionNutation` 共用 IAU 1976/1980 模型及项目春分点修正。该函数调用四参数 `iauNut80`，保留月球升交点公式、`dpsi*cos(eps+deps)` 和 `-0.000009` 系数，不能直接换成 `iauEqeq94`。
- J2000 与 GCRF 之间另有固定小角矩阵。ECF 路径使用现有岁差章动、地球自转和极移模型。调用时应遵循具体函数名，不能仅凭头文件中泛称 ECI 就将所有惯性参考架视为相同。
- 日期相关旋转入口对 `dMJD < 1` 返回单位矩阵。八个向量转换入口共用 `TransformVectors`，先检查维数和输出空间，再通过 `CVecMat::CalReault` 对每组三分量施加相同旋转。六维输入只分别旋转位置和速度，不额外加入旋转参考系的速度导数项。
- `CKepler::State` 和 `CJ2::CalPV` 在共用传播函数内按原有 Z、X、Z 轴顺序构造旋转矩阵，直接用 SOFA `iauRxp` 原地旋转位置和速度，无需构造临时 `CMatrix`。二体实例走缓存的四元数路径。
- `CKepler::RIC` 把追踪星与目标星的状态差转到目标轨道系，`CIR` 将相对位置和速度反算成追踪星根数。二者用 `PrepareRelativeFrame` 共用目标状态、VVLH 旋转和瞬时角速度。偏心轨道按 `(r × v) / |r| / |r|` 求角速度，保留两次除法的顺序。速度正向减去、反向加回旋转项。任一输入不足六维时，`RIC` 返回显式清零的六维向量，`CIR` 返回空向量。
- 短周期修正后的近地点幅角和平近点角使用 `iauAnp` 归一化。`EccAnom` 在牛顿迭代前仍以 `Modulo(M, 2π)` 处理输入平近点角。

`CIRESInfo` 是公报数据的统一持有者。`GetEarthOrientation` 从一条公报生成 UT1 MJD 和弧度极移，供 `GetUT1` 和 `EarthRotations` 使用，结果不跨调用缓存。`CCoorSys::TEME2ECF`、`CCoorSys::J20002ECF` 和混合星座 PDOP 使用同一份内部旋转实现，按需生成一套或两套矩阵。J2000 路径先算岁差章动，再将格林尼治平恒星时与春分点修正相加、归一化后旋转，最后施加极移。分两次旋转再相乘会改变舍入顺序，在卫星几何条件较差时可能放大 PDOP 偏差。

公报中的 UT1−UTC 为秒，除以 `DAYSEC` 后加到 UTC MJD，极移由角秒转换为弧度。未加载或查询越界时使用零修正。每次 `GetBulletinB` 持有同一把读锁，为两个极移分量和 UT1−UTC 选取同一窗口。单条记录只匹配同一 MJD，两条用 `ItLagrange` 线性插值，三条及以上用 `ItNewton` 进行局部三点插值，末端窗口回退到最后三条记录。文件由应用调用 `CIRESInfo::Init` 提供，本模块不会联网更新。

## 外部资源与当前边界

JPL DE 二进制文件由应用提供，`CJPLEphemeris` 只公开位置查询。结果缩放为米，但参考架仍取决于所加载文件，封装不做 DE118 的 B1950 到 J2000 转换。枚举中的 `Nutation`、`Libration` 没有专用的角量封装，不应按普通天体位置使用。

`GetPos` 在调用底层读取器前检查 TT 时刻是否有限、是否落在星历文件起止 JD 之间。未初始化、时刻越界或底层查询失败时返回空向量，`GetSunPos` 和 `GetMoonPos` 沿用该约定。有效时刻查询同一目标与中心时返回三维零向量。读取坐标前先检查结果维数，失败后可直接查询覆盖范围内的时刻。

`.grv` 文件由应用通过 `SetFile` 指定。当前读取器将输入系数保存为归一化矩阵，并计算去归一化副本，未根据 `Normalized` 字段切换解释，应使用符合这一约定的文件。阶次和系数维度由调用方配合选取，带谐和田谐实现使用固定大小的 71 项工作数组。

大气模型不要求额外气象文件。NRLMSISE-00 目前固定 `f107A=150`、`f107=150`、`ap=4`，未接入实时空间天气。Harris–Priester 的高度表覆盖 100～1000 km，其他模型的实际边界处理应看密度实现，不能把注释中的限高说明当作统一裁剪策略。

`CAtmosphere::IsInit()` 在构造后即为真，表示对象已建立，不表示加载过外部资料。头文件中的文件 `Init` 只有注释，没有可调用实现。其余列出的主要计算入口都有函数体，但历史上下行光行代码尚不构成完整链路模型。下行在非零 `nPos` 时使用的样本起点与时间起点不一致，上行当前用旋转前后站点之差求时延，不能直接用于卫星到站的精密光行解算。阴影和折射是独立实现。

为保持 DLL 二进制兼容，`CSGP4::m_strTLE` 和 `CSTKGraveModel::m_bNormal` 保留原有位置。`SetTLE` 不再反复清空和复制原始文本。`CJPLEphemeris::m_pInstance` 保留原导出符号，实际单例由 `GetInstance()` 内的局部静态对象持有。

## 并发调用

| 资源 | 同步范围和调用约定 |
| --- | --- |
| `CSGP4` | `SetTLE` 使用局部可写缓冲区解析两行文本，解析成功后保留轨道记录。`CalPV` 将解析后的记录复制到本次传播的局部变量，同一份固定 TLE 可并发、乱序查询。设置新 TLE、销毁实例时需要独占。实例拥有原始记录指针，不要按值复制对象。 |
| `CKepler`、`CJ2` | `CalPV` 返回实例内部状态的引用，下一次调用会覆盖内容。要保留多个时刻的结果，请按值复制。并发查询时各工作线程独立构造传播器。 |
| `CJPLEphemeris` | 单例地址稳定。`Realse()` 关闭文件并清除初始化状态。打开、关闭、状态读取与完整位置查询互斥，保护文件指针和星历缓存。查询前后可能发生关闭，应直接检查本次结果。 |
| `CIRESInfo` | 查询共享读锁，加载公报独占写锁。一次查询只能读取一版公报。 |
| `CAtmosphere` | NRLMSISE-00 的输入准备、模型计算和输出读取共用一把锁，保护第三方内部的静态工作区。 |

若一项任务需要固定的星历和公报版本，请在任务开始前完成加载，待全部查询返回后再重载或关闭。DLL 导出和公开类布局保持不变。旧客户端可能已内联 `IsInit()`、`GetAu()` 的直接读取，需用当前头文件重新编译以获得这些读取的同步保护。

回归入口和已执行范围见 [TestSTK](../TestSTK/README.md) 与[开发与验证](../Readme.txt)。仅有旋转组合关系通过，不能证明 UT1 修正正确，相关验证还需直接对照公报数值。数据加载成功也不等于所有受力、非椭圆和光行场景已经获得运行验收。
