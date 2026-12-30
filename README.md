# VersionMath

VersionMath 是一组用 C、C++ 实现的数学、地理、水文和卫星计算库。需要计算某一时刻的卫星位置，可以从 `Satellite` 开始。需要一段时间内的轨迹或地面站可见时段，可以直接使用 `SatelliteToolKit`。向量矩阵等传统接口链接 `Math`，测地线等接口还需链接 `GisMath`。地形格网、三角网、简单多边形和水文计算只需 C++17 头文件。

## 按任务找入口

| 想完成的任务 | 模块文档 | 从这些入口开始 |
| --- | --- | --- |
| 做向量、矩阵和姿态运算，插值或积分 | [Math](Src/Math/README.md) | [VecMat.h](Inc/Math/VecMat.h)、[YPRAngle.h](Inc/Math/YPRAngle.h)、[Intpol.h](Inc/Math/Intpol.h) |
| 转换经纬高、计算地面距离、方位和仰角 | [GisMath](Src/GisMath/README.md) | [GisMath.h](Inc/GisMath/GisMath.h) |
| 查询地形高程、生成有效面索引、射线求交与简单多边形剖分 | [GisMath 格网](Src/GisMath/README.md#规则经纬度高程格网)、[Math 几何](Src/Math/README.md#三角网与简单多边形) | [TerrainGrid.h](Inc/GisMath/TerrainGrid.h)、[TriangleMesh.h](Inc/Math/TriangleMesh.h)、[SimplePolygon.h](Inc/Math/SimplePolygon.h) |
| 计算有效水面面积、静态几何库容和两期冲淤 | [Hydrology](Src/Hydrology/README.md) | [经纬度](Inc/Hydrology/Volumes.h)、[NAD83 UTM 15N 投影](Inc/Hydrology/ProjectedVolumes.h)、[数值回归](Src/Hydrology/VolumesCheck.pro) |
| 换算时间和参考系，传播轨道，查询日月位置或计算摄动力 | [Satellite](Src/Satellite/README.md) | [TimeSys.h](Inc/Satellite/TimeSys.h)、[CoorSys.h](Inc/Satellite/CoorSys.h)、[Kepler.h](Inc/Satellite/Kepler.h)、[SGP4.h](Inc/Satellite/SGP4.h) |
| 生成轨迹和星座，判断可见性、计算覆盖范围或定位精度因子 | [SatelliteToolKit](Src/SatelliteToolKit/README.md) | [数据结构](Inc/SatelliteToolKit/SatelliteToolKit_TypeDef.h)、[任务接口](Inc/SatelliteToolKit/SatelliteToolKit.h) |
| 找调用示例、数值基准和回归用例 | [TestSTK](Src/TestSTK/README.md) | [main.cpp](Src/TestSTK/Src/main.cpp)、[Regression.cpp](Src/TestSTK/Src/Regression.cpp) |

## 模块如何连接

[STK.pro](Src/STK.pro) 构建 Math、GisMath、Satellite、SatelliteToolKit 和 TestSTK。图中箭头从调用方指向它直接链接的库。`TestSOFA` 是同一测试工程的另一种构建配置。地形和水文的测试工程 [TerrainCheck](Src/GisMath/README.md#地形定向回归) 和 [VolumesCheck](Src/Hydrology/README.md#可复跑验收) 需单独构建。采样和几何分项分别用 `TerrainCheck --benchmark-sampling` 和 `TerrainCheck --benchmark-geometry`，多水位库容用 `VolumesCheck --benchmark-storage`。对照方法、性能结果与 DLL 兼容性见[开发与验证](Src/Readme.txt)。

```mermaid
flowchart TD
    T[TestSTK] --> K[SatelliteToolKit]
    T --> S[Satellite]
    T --> G[GisMath]
    T --> M[Math]
    K --> S
    K --> G
    K --> M
    S --> G
    S --> M
    G --> M
    F[TestSOFA] --> M
```

- **Math** 统一编译 SOFA，提供向量、矩阵、旋转和数值计算。其他模块通过 Math 使用 SOFA。
- **GisMath** 管理测地椭球，把地理坐标、地固坐标和站心方向联系起来。
- **Hydrology** 以 C++17 头文件复用 GisMath 的格网和 Math 的补偿求和，独立测试，不增加动态库链接。
- **Satellite** 管理时间、天文数据及轨道模型。它使用 Math 做运算，也使用 GisMath 求卫星所在位置的经纬高，例如计算大气密度时所需的高度。
- **SatelliteToolKit** 组合前三个库，把某个时刻的状态扩展成轨迹，并计算卫星与地面站或其他卫星的几何关系。

## 顺着一次卫星过境读源码

假设已有两行轨道根数（TLE），要判断一颗卫星何时能被地面站观测到。先区分两个问题。

**只看某时刻的仰角是否超过门限**，可以沿以下路径阅读。

1. [轨道采样](Src/SatelliteToolKit/Src/SatelliteToolKit_Oribit.cpp)中的全局函数 `SGP4` 把北京时间范围换成 UTC 约简儒略日（MJD），按毫秒生成采样时刻。
2. [CSGP4::CalPV](Src/Satellite/Src/SGP4.cpp) 给出各时刻在 TEME 参考系中的位置和速度。[CCoorSys](Src/Satellite/Src/CoorSys.cpp) 分别把它们转换到 J2000 和地固系（ECF）。
3. [GisMath::XYZ2LBH](Src/GisMath/Src/GisMath_Geographic.cpp) 把地固位置转换为经纬高。每个采样点的时间、位置速度和经纬高在 `SatellitePos` 的各数组中使用相同下标。
4. [IsVisible](Src/SatelliteToolKit/Src/SatelliteToolKit_Visible.cpp) 的地面站重载接收两个地固位置。它将卫星相对站点的向量旋转到东、北、天坐标系，再用 [CVecMat::AzEl](Src/Math/Src/VecMat.cpp) 求仰角并与门限比较。

**要找地面目标落入星载传感器视场的起止时刻**，使用 [VisiblePeriod](Src/SatelliteToolKit/Src/SatelliteToolKit_Period.cpp) 的地面站重载。它内部传播 TLE，结合姿态和椭圆或矩形视场搜索区间边界，无需先生成一条轨迹。该重载接收北京时间和以度为单位的站点经纬度，返回 UTC 日历。其他约定见 [SatelliteToolKit 文档](Src/SatelliteToolKit/README.md)。

## 目录与构建

| 位置 | 用途 |
| --- | --- |
| [Inc/](Inc/) | 调用方使用的公开头文件，按库分目录。[VersionMathCommon.h](Inc/VersionMathCommon.h) 引用 SOFA 常数并补充项目专用常数。 |
| [NoQt.h](Inc/NoQt.h) | 为 Math、GisMath 和 Satellite 定义跨平台的动态库导入、导出宏。SatelliteToolKit 在自己的全局头文件中定义这些宏。 |
| [Src/](Src/) 下的各模块目录 | `.pro` 列出构建文件，`Src/` 存放实现，库内的 `Inc/` 存放私有头文件和第三方声明。 |
| [VersionMath.pri](Src/VersionMath.pri) | 统一头文件路径、模块链接关系、Debug 名称后缀和 Windows 输出目录。 |
| [开发与验证说明](Src/Readme.txt) | 第三方来源、版本与许可、Windows 增量构建命令、数据文件和本地验收记录。 |

首次接入时，先按[开发与验证说明](Src/Readme.txt)构建所需库。要确认某个接口能否直接用于业务，查看对应模块文档的实现范围，再对照[回归用例](Src/TestSTK/Src/Regression.cpp)。
