VersionMath 开发与验证

模块文档
========

以下路径均以仓库根目录为基准。项目总览、依赖图和一次卫星过境的调用流程见 README.md。

* Src/Math/README.md 介绍向量矩阵、姿态、三角网、简单多边形、补偿求和、插值、积分、内存池与 SOFA。
* Src/GisMath/README.md 介绍五种椭球、经纬高、站心坐标、测地线、射线求交与高程格网。
* Src/Hydrology/README.md 介绍经纬度和投影格网的静态库容、两期冲淤、覆盖范围及独立验证。
* Src/Satellite/README.md 介绍时间、参考系、轨道传播、星历、大气与受力。
* Src/SatelliteToolKit/README.md 介绍轨道采样、可见性、覆盖、星座与定位几何。
* Src/TestSTK/README.md 介绍示例、两种构建目标、数据目录和回归结果判读。

工程入口为 Src/STK.pro。对外发布头文件时应带上整个 Inc 目录，包括 Inc/Math/Sofa。四个库需配套构建和使用，旧 Math DLL 没有新版本所需的 SOFA 导出。Doc/Sofa 是本地历史资料，不参与构建。

第三方版本和更新边界
====================

* IAU SOFA ANSI C 2023-10-11
  https://www.iausofa.org/2023-10-11c
  sofa_c-20231011.zip 的 SHA-256 为 375729D8C0A254FD27C55484DE5C8B83CCCEF351E1EF19D9CF7F26F5485E5538。
  库源文件、两个头文件及 Src/TestSTK/Src/t_sofa_c.c 均与官方包逐文件核对。保持 SOFA 原件不变。项目含基于 IAU SOFA 授权软件的计算，项目扩展由 VersionMath 实现，未获 SOFA 官方背书。版权和完整条款见 Inc/Math/Sofa/sofa.h 及各原文件。后续升级需重新核对导出、闰秒表及官方测试。
* GeographicLib C v2.2，MIT/X11。geodesic.c、geodesic.h 和 geodesic-LICENSE.txt 对应以下版本。
  https://github.com/geographiclib/geographiclib-c/tree/321c9a61359661fc2afa650dc888f5b1f5652443
* CelesTrak Vallado SGP4 C++，头文件标注 2025-12-30。许可说明见 Src/Satellite/Src/SGP4/NOTICE。
  https://github.com/CelesTrak/fundamentals-of-astrodynamics/tree/6ffa459bebac06ab65a19a46ed140905ee210425/software/cpp/SGP4
  上游 SGP4.cpp 在本工程名为 ValladoSGP4.cpp，以免与封装类的目标文件重名。本地改动集中在 TLE 读取完整性、目录号和历元校验、MSVC 扫描参数类型、三个基础向量运算转调 SOFA。仍使用上游的轨道传播模型。
* Project Pluto JPL 星历读取模块与其所需的 lunar/get_bin.h，GPL-2.0-or-later，见 jpl_eph/LICENSE 和各源文件。星历数据与 IERS 实测数据由应用提供。
  https://github.com/Bill-Gray/jpl_eph/tree/a73f25e54d02b99b1c0d9a9d6c61acfbb2fa3a26
  https://github.com/Bill-Gray/lunar/blob/110ab53d46e3e5f1952318360e7bb01cb4884674/get_bin.h
* NRLMSISE-00 C 版文件头仍标注 20041227，数值实现已与以下维护者版本一致。保留原文件，C 链接声明放在 Atmosphere.cpp。
  https://git.linta.de/~brodo/nrlmsise-00.git/commit/?id=bc9a2feba4344e74201281e563332688a4d09cc3
* TLSF 保留 Masmano 2.4.6 及本项目平台适配。CMemPool 在锁内通过 init_memory_pool、add_new_area、malloc_ex、free_ex 操作同一个池。更换 TLSF 时需同时核对块对齐、分级索引上限和扩容区域的头部开销。无调用的 Wykobi、单文件旧 GIS、旧 eform.cpp 和旧版 SGP4 三组源文件及头文件已移除。

Windows 增量构建和测试
=======================

在 MSVC x64 开发者命令提示符中将 Qt 的 qmake 加入 PATH。从工程根目录执行下列命令。示例沿用 Qt Creator 的构建目录。VERSIONMATH_OUT 必须传绝对路径，库、导入库和测试程序都放在该目录。省略此参数会沿用工程的 Lib 和上级 Bin 输出设置。切换参数或源码布局后执行 qmake_all 以更新已有子工程 Makefile，保留编译缓存。

    set "VM_ROOT=%CD%"
    set "VM_BUILD=%VM_ROOT%\Src\build\Desktop_Qt_6_11_1_MSVC2022_64bit_Debug"
    set "VM_OUT=%VM_BUILD%\verified"
    if not exist "%VM_OUT%" mkdir "%VM_OUT%"
    cd /d "%VM_BUILD%"
    qmake "%VM_ROOT%\Src\STK.pro" -spec win32-msvc CONFIG+=debug "VERSIONMATH_OUT=%VM_OUT%"
    nmake qmake_all
    nmake
    "%VM_OUT%\TestSTKd.exe" --regression "%VM_ROOT%\..\Bin"

官方 SOFA 测试复用 TestSTK.pro 的 sofa_test 选项，只链接 Math。测试自带 main，需使用独立的测试构建目录。

    if not exist "%VM_BUILD%\TestSOFA" mkdir "%VM_BUILD%\TestSOFA"
    cd /d "%VM_BUILD%\TestSOFA"
    qmake "%VM_ROOT%\Src\TestSTK\TestSTK.pro" -spec win32-msvc CONFIG+=debug CONFIG+=sofa_test "VERSIONMATH_OUT=%VM_OUT%"
    nmake debug
    "%VM_OUT%\TestSOFAd.exe"

上述命令假定数据根目录是仓库同级的 Bin。其他路径可替换 --regression 后的参数。所需文件和结果判读见 Src/TestSTK/README.md。省略目录会跳过外部数据检查，不计为完整集成验证。

本地验收记录
============

本地验收使用 Qt 6.11.1、MSVC x64 14.52、jom 和 Debug 目标。已通过 SOFA 官方测试、GeographicLib v2.2 的 tests/geodtest.c（链接 GisMath 的 geodesic.obj）、TestSTK 回归和默认示例。TestSTK 的八组用例见 Src/TestSTK/README.md。其中 TEME 基准与原 DLL 对照，带数据运行使用 DE423 和 IERS 公报，另验证了无数据回退、越界回退和缺失数据路径的预期失败。未验证其他编译器、Release 或外部应用部署。

额外用 200 组轨道和 90 组五椭球坐标检查往返，位置最大误差均小于 1e-7 米。可见时段用同一次过境比较 1°、3°、10°、30° 的椭圆和矩形视场，均只返回一段，保留约 3.95 秒的短过境。这里记录的精度用于验证数值往返，不代表实际轨道预报精度。

SatelliteToolKit 接口补齐后，原有 31 个导出符号全部保留，新增已声明的 InsertOribit(const PV&, double)，共 32 个。新时段接口的北京时间约定和已有地面站重载的 UTC 约定见 Src/SatelliteToolKit/README.md。

并发改造的历史基准（截至 684e51c）
================

在同一 Qt 6.11.1、MSVC x64 14.52 Debug 构建目录中，用 dumpbin /exports 比较并发改造前后的修饰名。Math 516、GisMath 22、Satellite 169、SatelliteToolKit 32，合计 739 个导出符号均未变化。旧客户端的内联读取需要重编才能使用新的同步逻辑，详见 Src/Satellite/README.md。

SOFA 官方测试、默认示例和带 DE423/IERS 的 TestSTK 八组回归通过。另以 1、4、8、无效值、2 的线程设置各运行两次带数据回归，10 次均通过，没有跳过外部数据检查。未指定数据目录时按约定跳过外部数据，显式指定不存在的目录时返回 1。并发测试覆盖内存池、椭球切换、深空传播、JPL 跨缓存读取与关闭重开、IERS 读写、NRLMSISE-00 及 PDOP 失败恢复。运行测试不能穷举所有线程调度。

PDOP 耗时中位数（毫秒），24 颗二体卫星，步长 60 秒，未加载外部数据

    样本数       原版        新版 1 线程   2 线程   4 线程   8 线程
       241      46.0918         3.7742    2.3424   2.2606   2.2893
      1441     253.5652        23.9702   14.8122  13.4350  13.0726

原 DLL 在替换前使用同一星座、站点、起止时间、步长和计时边界采样，短、长场景分别预热后测 5 次和 3 次。新版初测存在调度波动，短场景曾出现四线程比单线程慢。表内新版数据来自每项 5 组独立进程，轮换线程设置顺序，每组预热后测 31 次，取各组中位数的中位数。两个场景各版本、各线程数的校验和分别为 589.260741333094 和 3244.28805202071。单线程基线与四线程结果的差异包含重复计算和临时存储的消除。仅比较新版的 1 和 4 线程，实测提速分别约 1.67 倍和 1.78 倍。结果只代表本机 Debug 环境，不能推算其他机器或 Release 性能。

在本机强制最多 4 个任务时，24×42 和 24×43 的两组输入分处并行阈值两侧，采样到的进程线程数峰值分别为 4 和 8（含运行库线程）。调度规则见 Src/SatelliteToolKit/README.md，基准命令见 Src/TestSTK/README.md。构建目录内的 TestSTKd-parallel-baseline*.log、TestSTKd-parallel-verified-steady.log 及 TestSTKd-parallel-verified-stress.log 保留了本机对照结果。

排障时若 MSVC 在受限环境中启动后停在首个源文件并报 C1902，先检查该环境能否访问 PDB 服务。本机在同一工具链的正常开发者环境中复用构建目录即可，无需清缓存或重装工具链。

地形和水文的计算复用与验收（基线 7716d9a）
==========================================

TerrainCheck 和 VolumesCheck 是两个独立的 C++17 检查程序。构建命令分别见 Src/GisMath/README.md 和 Src/Hydrology/README.md。前者运行高程格网、三角网和简单多边形用例，后者需传入 flat-zones 样本目录。性能模式为可选入口，不替代默认回归。

    "%VM_OUT%\TerrainCheck.exe" --benchmark 5 257
    "%VM_OUT%\VolumesCheck.exe" --benchmark 5 257

本机 Ryzen 5 5600H，Qt 6.11.1，MSVC 14.52 x64 Release，/O2。两版用相同测试源码，旧版把从 7716d9a 导出的六个头文件目录置于仓库 Inc 前。用编译器 /showIncludes 核对引用来源。每个程序固定到同一逻辑处理器（掩码 0x100），两版交替先后运行 9 组。每项预热一次，组内计时 5 次取中位数，再取 9 组中位数。单位为毫秒，耗时变化按 新版 / 基线 − 1 计算，负值为减少。合成格网为 257 × 257 个顶点，包含缺测样本，水文还包含排除单元。

场景                        7716d9a         本轮   耗时变化   更快组数
geo_compare                24.8240     14.0907    -43.24%       8/9
geo_storage1               11.5118      8.2026    -28.75%       7/9
geo_storage16              93.4579     37.0893    -60.31%       9/9
indices                     2.6508      2.5906     -2.27%       5/9
polygon                     0.2836      0.2818     -0.63%       4/9
projected_compare          23.3646     12.9169    -44.72%       9/9
projected_storage1         12.1642      8.2670    -32.04%       8/9
projected_storage16        89.2932     35.0825    -60.71%       9/9
ray                       300.7192    229.5142    -23.68%       8/9
sample                      2.1481      1.8044    -16.00%       7/9

两个 16 水位场景均为 9 组全胜。单水位、冲淤、格网采样和射线查询也有改善。索引生成与多边形剖分的差异小，未观察到稳定提速。计时包含公开计算入口及结果生成，不含样本准备、射线索引构建和输出验证。不同机器、业务地形及编译选项应另行测量。

每次计时后将结果与本进程预热值逐项核对。跨版本同时核对计数、校验和及有序指纹。指纹覆盖所选输出中的全部数值，含状态、覆盖面积、库容点、索引、逐顶点差分及射线结果，缺测 NaN 按统一值处理。257 边长的十项共 1409116 个标量。边长 3、129、257、513 的十项指纹分别与基线一致。重复次数、边长和参数个数的非法输入均按命令行约定返回 2。

新旧头文件通过同一套扩展回归。新版另通过链接既有 Mathd.dll 的 VolumesCheckRK4d 检查。极端量级、多个水位先后溢出、有效面顺序、共享顶点与缺测范围均有定向用例。误差与测量数据适用范围以水文模块说明为准。

仅更新头文件中的算法实现，公开函数签名与对象布局保持不变。使用这些内联函数的程序需重新编译才能采用新算法。四个既有 Debug DLL 的 SHA-256 与 739 个导出序号和修饰名不变。旧客户端及当前 TestSTK 的四线程带数据回归、SOFA 官方验证通过。Satellite 的轨道计算和 SatelliteToolKit 的椭球交地没有读取地形高程，不把这两条路径换成三角网求交。水文仍使用传入的水平面积，不从经纬度步长或三维表面推算。

本机原构建目录中的 t14-final257-perf.csv 保存逐组记录，t14-inc-*.log 记录编译器头文件路径，t14-abi-before.log 和 t14-abi-after.log 保存 DLL 哈希与导出数量。对比头文件保存在构建目录的 baseline-7716d9a/Inc 下，未创建额外的 Git 工作树。

四线程 PDOP 与跨模块计算验证（基线 a60dfa1）
===========================================

本机使用 Ryzen 5 5600H、Qt 6.11.1、MSVC 14.52 x64 Debug 和 jom。四库增量构建到 verified，未覆盖 Lib 或共享 Bin。实现和输入约定见各模块 README，复现命令见 Src/TestSTK/README.md。

四线程二体星座 PDOP 的下降如何判断
----------------------------------

此前 3fec129 至 a60dfa1 的四线程中位耗时增加 6.88%。同一算例复测 12 组时增加 7.70%，轮换替换 SatelliteToolKit 与其他三个 DLL 后两版相差 2.20%。在完全相同的程序和 DLL 上分两组测量，中位耗时也曾相差 18.15%。这些数据不能把下降归因到某一处改动。

可以确认的开销在两版中都存在。24 颗二体卫星、1441 个时刻的算例中，每次通用求逆需要两个 4 阶矩阵、右端、索引和缩放向量，合计 13 次内存池申请及对应释放。按源码计数，整轮仅这些临时量就要获取同一个互斥锁 37466 次。该数字表示加锁次数，不代表发生等待的次数。只改为复用工作区、累加上三角和按需回代时，7 组四线程中位耗时从 10.7482 降至 8.2666 毫秒，减少 23.09%。最终版还将二体准备移出分块循环，站心旋转矩阵按只读方式复用。并行阈值和仰角判定不变。

用未重新链接的 a60dfa1 客户端，在同一处理器亲和性下轮换三个版本的全部六种先后顺序，每种两轮，每轮预热后测 31 次。四线程 PDOP 中位耗时分别为 3fec129 的 10.2991、a60dfa1 的 9.8085、本轮的 6.6571 毫秒。本轮相对两版分别减少 35.36% 和 32.13%，各有 10/12 轮更快。三版校验和均为 3244.2880520207059。

当前版本与 a60dfa1 对照
-----------------------

以下另用同一份扩展后的 TestSTKd.exe 交替加载两套 DLL。各项取独立进程内耗时中位数，再取各组中位数。单位为毫秒，负值表示耗时减少。单线程亲和性掩码为 0x100，四线程为 0x154。最后一列为本轮更快的组数。

场景                         a60dfa1       本轮       耗时变化    更快组数
二体星座 PDOP 4 线程          12.0621      8.6273      −28.48%       9/9
二体星座 PDOP 1 线程          25.8220     20.9388      −18.91%       8/9
混合星座 PDOP 4 线程          12.9866     10.8100      −16.76%       7/9
混合星座 PDOP 1 线程          25.6531     23.8146       −7.17%       7/9
二体传播 1 线程                1.1547      1.1629       +0.71%       3/9
J2 传播 1 线程                 1.2077      1.2022       −0.46%       4/9
TLE 过境 1 线程                0.8802      0.7686      −12.68%       7/9
地理计算 geo                  10.4755      4.7958      −54.22%     13/13
近点角和短周期 anomaly        14.7693     13.7973       −6.58%     10/13
椭圆交地 footprint             3.7828      1.6816      −55.55%     12/13
四元数 quat（原实现对照）      0.8853      0.8498       −4.01%      9/13

PDOP 每组 21 次，传播与过境每组 65 次。分钟参数为 1440，过境为 10。混合星座和过境加载外部数据。最后四项均在单线程下每组 17 次，交地 8 批，其余 1440 批。近点角组合基准的短测曾出现反向波动，收益小于部分轮次间的差异。四元数的两种改法均未显示稳定收益，保留原实现。四元数和单独传播的微小差异不视为算法提速。以上结果仅适用于本机 Debug，未测 Release 或其他平台。

数值、回归与兼容性
------------------

按 17 位有效数字逐项核对 40366 个传播、PDOP 和过境输出，以及 27384 个局部基准输出，共 67750 项与 a60dfa1 一致。局部基准含抽取的矩阵元素与汇总值。回归另逐点对照非零姿态椭圆边界，并用完整求逆核验交错混合星座和稀疏几何。

旧 DLL 已复现根数不足六维时短周期转换返回内存池残值。修复后两个方向均返回六个零。SOFA 官方测试、默认示例和带 DE423、IERS 的 TestSTK 八组回归通过。线程设置为 1、4、8 和无效字符串时均无数据跳过。省略数据目录、显式指定缺失目录和非法参数的行为符合约定。四库公开头文件未改，导出序号和修饰名逐项相同，Math 516、GisMath 22、Satellite 169、SatelliteToolKit 32，共 739 项。a60dfa1 的旧客户端直接加载新 DLL 通过带数据回归。

本机构建目录下的 pdop-a60-investigation.log、p13-lu-benchmark.csv 和 p13-three.csv 记录原因排查及分步对照。p13-optimized-benchmark.csv、p13-kernels-benchmark.csv 保存表中计时，p13-optimized-comparison.log 和 p13-kernels-extra.log 保存数值对照。p13-abi-before.log、p13-abi-after.log 保存 DLL 哈希与导出数量。

历史验证记录（3fec129 至 a60dfa1）
====================================

四库的计算入口、边界和调用关系见各模块 README。使用 Qt 6.11.1、MSVC 14.52 x64 Debug 和 jom 增量构建，产物写到构建目录的 verified，未覆盖 Lib 或共享 Bin。四个 DLL 的导出序号和修饰名逐一匹配，Math 516、GisMath 22、Satellite 169、SatelliteToolKit 32，共 739 项。原版 TestSTKd.exe 未重新链接，加载新 DLL 通过带数据回归。公开签名和成员布局保持不变。已将旧版四元数分量设置函数内联到应用的调用方需重编译，才能使用新的缓存失效逻辑。

四元数先读缓存再修改分量，以及 RIC 输入不足六维时读出内存池旧值，都在修改对应 DLL 前复现，并用相同测试程序验证修复。SOFA 官方测试和 TestSTK 八组回归均通过。使用 DE423 和 finals2000A.data，VERSIONMATH_THREADS 分别设为 1、4、8 和无效字符串，均无跳过。无数据回退、缺失路径及参数错误的退出码符合约定。示例移除零次循环和空计时，其他非计时输出与基线一致。

同一份新版 TestSTKd.exe 依次加载两套 DLL。按 17 位有效数字比对二体和 J2 各 2881 个时刻的 34572 个位置速度分量、两种星座各 1 和 4 线程的 5764 个 PDOP 值，以及零姿态过境的 30 个时刻、时长和足迹分量，共 40366 项逐项一致。非零姿态另用单点可见性和射线交地接口验证。基准参数与单位见 TestSTK/README.md。

本机耗时中位数（毫秒），括号内为各组中位数的最小值到最大值。变化按 新版 / 基线 − 1 计算，负值表示耗时减少。

场景                     3fec129                    a60dfa1                    变化
二体传播 1 线程           1.0893 (1.07～1.17)        1.0998 (1.08～1.14)        +0.96%
J2 传播 1 线程            1.1439 (1.12～1.20)        1.1310 (1.11～1.76)        −1.13%
TLE 过境 1 线程           0.9098 (0.89～1.14)        0.8921 (0.80～1.30)        −1.95%
二体星座 PDOP 1 线程     25.7212 (23.32～39.33)     24.9680 (22.15～27.44)      −2.93%
二体星座 PDOP 4 线程     12.0349 (8.83～17.95)      12.8625 (9.30～17.17)       +6.88%
混合星座 PDOP 1 线程     25.8475 (25.01～29.42)     24.8304 (23.68～27.92)      −3.94%
混合星座 PDOP 4 线程     12.9116 (10.73～17.50)     10.9510 (7.02～17.15)      −15.19%

每个场景固定处理器亲和性，交替安排两版的先后顺序，独立运行 9 组，取各组中位数的中位数。传播和过境每组预热后计时 81 次，PDOP 每组 21 次。传播与 PDOP 的分钟参数为 1440，过境为 10。混合星座和过境加载外部数据。四线程各组波动较大，二体星座在 9 组中有 4 组新版更快，混合星座有 7 组。结果仅代表此次本机 Debug 运行，未测 Release。

构建目录 Src/build/Desktop_Qt_6_11_1_MSVC2022_64bit_Debug 下的 r12-comparison.log、r12-final-benchmark.csv、r12-abi-before.log 和 r12-abi-after.log 分别保存逐项比较、计时、两版 DLL 的 SHA-256 与导出数量。

历史验证记录（3e8f49d 至 3fec129）
====================

以提交 3e8f49d 的 x64 Debug 产物为基线。四库的复用入口及模型差异见各模块 README。仓库 Lib 下的早期 DLL 导出集合不同，未用作对照，也未被覆盖。公开 Inc 头文件未改动。dumpbin /exports 逐项比较导出序号和修饰名，Math 516、GisMath 22、Satellite 169、SatelliteToolKit 32 项全部一致。未重新链接的基线 TestSTKd.exe 在新版四个 DLL 上通过带数据回归。补充用例后的同一份 TestSTKd.exe 在基线和新版 DLL 上都通过带数据回归。

SOFA 官方测试、默认示例和 TestSTK 八组回归通过。使用 DE423 和 finals2000A.data，分别以 VERSIONMATH_THREADS 为 1、4、8 和无效字符串运行，均无外部数据跳过。省略目录时仅跳过外部数据检查，显式指定缺失目录时返回 1，非法基准轮数或模式返回 2。用例和参数见 Src/TestSTK/README.md。

用同一份 TestSTKd.exe 的 --samples 输出 17 位有效数字，分别比较两版 DLL 在相同线程设置下的结果。纯二体和混合星座 PDOP 各跑 1 线程和 4 线程，每组 24 小时、1441 点。加上 TLE 短过境的椭圆和矩形共 30 个输出值，合计 5794 个值逐项相同。

二体和 J2 传播对照
==================

为单独测量统一传播函数的影响，本项以四库初次复用完成后、统一传播前的本地 DLL 为基线。两版均运行同一份 TestSTKd.exe。kepler 和 j2 各自从历元前 24 小时到历元后 24 小时每分钟采样一次，每个模型 2881 个时刻。两版输出的位置、速度共 34572 个分量按 17 位有效数字逐项相同。旧测试程序加载新版 DLL、扩展后的测试程序加载旧版 DLL 均通过带数据回归。四库共 739 项导出序号和修饰名保持一致。

    模型              统一前（毫秒）    统一后（毫秒）    单轮耗时变化
    二体                    1.1205           1.1437          +2.07%
    J2                      2.9301           1.2500         −57.34%

计时包含每轮 2881 次 CalPV 调用和六分量结果收集。固定本机单个逻辑处理器（亲和性掩码 0x100），每种模型交替运行新旧版本 9 对独立进程。每个进程先预热一次，再计时 81 轮，表中取各进程中位数的中位数。二体保留缓存四元数，两个版本的实测耗时范围有重叠。J2 直接用 SOFA 旋转位置和速度，省去每个时刻临时矩阵的分配与复制。以上为本机 x64 Debug 结果，不能推算 Release 性能。命令和采样顺序见 Src/TestSTK/README.md。

构建目录 Src/build/Desktop_Qt_6_11_1_MSVC2022_64bit_Debug 下的 orbit-comparison.log 记录逐值对照，orbit-final-benchmark.csv 保存计时结果，orbit-abi-before.log 和 orbit-abi-after.log 记录两版 DLL 的 SHA-256 和导出数量。3e8f49d 的导出基线记录在 reuse-abi-before.log。

上一轮计算优化的历史基准（684e51c 至 3e8f49d）
============================================

只看校验和无法定位局部偏差。试验中先算 J2000→TEME 再左乘 TEME→ECF 会改变浮点运算顺序，混合星座第 596 分钟的 PDOP 差约 2.07e-9。最终实现复用同一时刻的地球定向和恒星时，按原顺序分别计算两套旋转，直接写入栈矩阵。

下表对照 684e51c 和 3e8f49d 两个提交的本机耗时中位数（毫秒），降幅按 1 − 新版耗时 / 基线耗时计算

    场景                    线程上限      基线        新版       耗时降幅
    纯二体 241 点                 1      3.8664      3.6335       6.02%
    纯二体 241 点                 4      2.6001      2.1718      16.47%
    混合星座 241 点               1      4.7136      4.4415       5.77%
    混合星座 241 点               4      2.5329      2.3728       6.32%
    纯二体 1441 点                1     23.9333     21.9484       8.29%
    纯二体 1441 点                4     13.1831     11.2639      14.56%
    混合星座 1441 点              1     27.7979     24.1627      13.08%
    混合星座 1441 点              4     15.7637     13.3491      15.32%
    1° 椭圆及矩形各一次过境       1      0.9575      0.8972       6.30%

Qt 6.11.1、MSVC x64 14.52、Ryzen 5 5600H。纯二体 24 星用零地球定向修正，混合 25 星和过境场景加载公报及星历。PDOP 步长 60 秒。每项用 7 对独立进程交替安排新旧顺序，每个进程先预热一次，再对 241 点、1441 点和过境分别计时 31、21、61 轮，取各进程中位数的中位数。初测受处理器调度影响较大，正式对照固定进程亲和性掩码为 0x100（单线程）或 0x154（4 线程）。单次耗时仍有波动，结果只适用于本机 Debug 构建。

验证目录下的 reduce-final-fixed.csv 和 reduce-final-long.csv 分别保存短场景和全天计时。reduce-comparison.log 保存逐点对比，reduce-abi-before.log 和 reduce-abi-after.log 保存库的 SHA-256 和导出数量。上述日志均在 Src/build/Desktop_Qt_6_11_1_MSVC2022_64bit_Debug 下。
