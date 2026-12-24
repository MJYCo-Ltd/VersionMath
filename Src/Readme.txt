VersionMath 开发与验证

模块文档
========

以下路径均以仓库根目录为基准。项目总览、依赖图和一次卫星过境的调用流程见 README.md。

* Src/Math/README.md 介绍向量矩阵、姿态、插值、积分、内存池与 SOFA。
* Src/GisMath/README.md 介绍五种椭球、经纬高、站心坐标、测地线与射线求交。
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

并发与 PDOP 验证
================

在同一 Qt 6.11.1、MSVC x64 14.52 Debug 构建目录中，用 dumpbin /exports 比较并发改造前后的修饰名。Math 516、GisMath 22、Satellite 169、SatelliteToolKit 32，合计 739 个导出符号均未变化。旧客户端的内联读取需要重编才能使用新的同步逻辑，详见 Src/Satellite/README.md。

SOFA 官方测试、默认示例和带 DE423/IERS 的 TestSTK 八组回归通过。另以 1、4、8、无效值、2 的线程设置各运行两次带数据回归，10 次均通过，没有跳过外部数据检查。未指定数据目录时按约定跳过外部数据，显式指定不存在的目录时返回 1。三条矩阵维度错误信息来自预期的负面用例。并发测试覆盖内存池、椭球切换、深空传播、JPL 跨缓存读取与关闭重开、IERS 读写、NRLMSISE-00 及 PDOP 失败恢复。运行测试不能穷举所有线程调度。

PDOP 耗时中位数（毫秒），24 颗二体卫星，步长 60 秒，未加载外部数据

    样本数       原版        新版 1 线程   2 线程   4 线程   8 线程
       241      46.0918         3.7742    2.3424   2.2606   2.2893
      1441     253.5652        23.9702   14.8122  13.4350  13.0726

原 DLL 在替换前使用同一星座、站点、起止时间、步长和计时边界采样，短、长场景分别预热后测 5 次和 3 次。新版初测存在调度波动，短场景曾出现四线程比单线程慢。表内新版数据来自每项 5 组独立进程，轮换线程设置顺序，每组预热后测 31 次，取各组中位数的中位数。两个场景各版本、各线程数的校验和分别为 589.260741333094 和 3244.28805202071。单线程基线与四线程结果的差异包含重复计算和临时存储的消除。仅比较新版的 1 和 4 线程，实测提速分别约 1.67 倍和 1.78 倍。结果只代表本机 Debug 环境，不能推算其他机器或 Release 性能。

在本机强制最多 4 个任务时，24×42 和 24×43 的两组输入分处并行阈值两侧，采样到的进程线程数峰值分别为 4 和 8（含运行库线程）。调度规则见 Src/SatelliteToolKit/README.md，基准命令见 Src/TestSTK/README.md。构建目录内的 TestSTKd-parallel-baseline*.log、TestSTKd-parallel-verified-steady.log 及 TestSTKd-parallel-verified-stress.log 保留了本机对照结果。

排障时若 MSVC 在受限环境中启动后停在首个源文件并报 C1902，先检查该环境能否访问 PDB 服务。本机在同一工具链的正常开发者环境中复用构建目录即可，无需清缓存或重装工具链。
