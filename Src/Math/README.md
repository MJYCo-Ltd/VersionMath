# Math · 基础数学与数值算法

当调用方需要向量和矩阵运算、姿态旋转、插值或积分器时使用 Math。模块提供通用数值能力，不持有地理坐标或卫星业务状态。项目入口见 [仓库说明](../../README.md) 和 [Src 开发与验证说明](../Readme.txt)。

## 职责与公开入口

公共头文件集中在 [`Inc/Math`](../../Inc/Math)，导出宏由 [`Math_global.h`](../../Inc/Math/Math_global.h) 定义。主要类型位于 `Math` 命名空间，常用插值和积分器位于 `Numerical` 命名空间。`CMemPool` 是全局类。模块编译入口为 [`Math.pro`](Math.pro)，实现位于 [`Src`](Src)。

| 能力 | 公开入口 | 实现与职责 |
| --- | --- | --- |
| 向量和矩阵 | [`Vector.h`](../../Inc/Math/Vector.h)、[`Matrix.h`](../../Inc/Math/Matrix.h)、[`VecMat.h`](../../Inc/Math/VecMat.h) | [`Vector.cpp`](Src/Vector.cpp) 和 [`Matrix.cpp`](Src/Matrix.cpp) 管理数据及基本运算。[`VecMat.cpp`](Src/VecMat.cpp) 提供点积、叉积、范数、旋转矩阵、转置、求逆、矩阵乘法及向量变换。三维基础运算和 3×3 路径复用 SOFA，其他维度使用通用循环。 |
| 姿态表示 | [`Quaternion.h`](../../Inc/Math/Quaternion.h)、[`YPRAngle.h`](../../Inc/Math/YPRAngle.h)、[`EulerAngle.h`](../../Inc/Math/EulerAngle.h) | [`Quaternion.cpp`](Src/Quaternion.cpp)、[`YPRAngle.cpp`](Src/YPRAngle.cpp) 和 [`EulerAngle.cpp`](Src/EulerAngle.cpp) 分别实现四元数运算、YPR 姿态角转换和欧拉角序列矩阵生成。`CYPRAngle` 将六种轴序及其别名映射到 `CEulerAngle`，共用同一套矩阵生成逻辑。SOFA 的轴旋转函数按左乘累积，因此 `RPY(roll,pitch,yaw)` 的矩阵等于 `E321(yaw,pitch,roll)`。 |
| 插值 | [`Intpol.h`](../../Inc/Math/Intpol.h) | [`Intpol.cpp`](Src/Intpol.cpp) 中的 `Numerical::Intpol` 提供 Neville、Lagrange、Newton 和三次样条标量接口，以及多分量向量三次样条。`ItCubicSpline` 的两个重载共用节点检查与三对角分解。多维样本只分解一次，逐维复用工作区。 |
| 数值积分 | [`DE.h`](../../Inc/Math/DE.h)、[`RK4.h`](../../Inc/Math/RK4.h)、[`RKF78.h`](../../Inc/Math/RKF78.h)、[`GJ4.h`](../../Inc/Math/GJ4.h) | [`DE.cpp`](Src/DE.cpp) 中的 `Numerical::CDE` 提供变步长多步积分和插值。[CRK4](Src/RK4.cpp) 提供四阶 Runge–Kutta 步进，[CRKF78](Src/RKF78.cpp) 提供高阶 Runge–Kutta–Fehlberg 步进，[CGJ4](Src/GJ4.cpp) 提供定步长 Gauss–Jackson 轨道积分。调用方提供微分方程回调、状态维数和辅助数据。 |
| 离散量累加 | [CompensatedSum.h](../../Inc/Math/CompensatedSum.h) | `Math::CompensatedSum` 采用 Neumaier 补偿求和。`Add` 拒绝非有限值和溢出，失败时保留先前值。`Value` 返回校正总和。面积、分量和净值共用此实现，应用及可选 RK4 对照见 [Hydrology](../Hydrology/README.md)。 |
| 平面点与多边形 | [`Transit.h`](../../Inc/Math/Transit.h) | [`Transit.cpp`](Src/Transit.cpp) 中的 `Math::CTransit::ContainsPoint` 使用顶点的 X、Y 分量，按射线与多边形边界交点数的奇偶判断点是否在内部。 |
| 通用数学函数 | [`MathCommonAlgorithm.h`](../../Inc/Math/MathCommonAlgorithm.h) | [`MathCommonAlgorithm.cpp`](Src/MathCommonAlgorithm.cpp) 提供角度归一化、模运算、限制输入范围的反三角函数、线性代数辅助和勒让德函数等通用能力。头文件将其定位为内部辅助，`Math::zero_to_two_pi` 保留为角度归一化兼容入口。 |
| 内存分配 | [`MemPool.h`](../../Inc/Math/MemPool.h)、[`tlsf.h`](Inc/tlsf.h) | [`MemPool.cpp`](Src/MemPool.cpp) 中的 `CMemPool` 以单例管理池化内存，并使用 [`tlsf.c`](Src/tlsf.c)。`CVector` 和 `CMatrix` 使用该池管理数据缓冲区。TLSF 头文件是实现支撑，日常调用优先使用向量和矩阵接口。 |
| SOFA 天文基础 | [`Sofa/sofa.h`](../../Inc/Math/Sofa/sofa.h)、[`Sofa/sofam.h`](../../Inc/Math/Sofa/sofam.h) | SOFA 的 C API、常数和矩阵、时间、坐标、天文计算由 Math 统一编译。`Math.pro` 收集 [Src/Sofa](Src/Sofa) 中的 247 个库源文件，从 `sofa.h` 原型生成 Windows 导出表。其他模块通过 Math 库调用，不重复编译 SOFA。 |

## 三角网与简单多边形

以下两个公开头文件要求 C++17，仅依赖标准库。数学层不持有场景、地图或显示资源。调用方负责将数据转换到同一局部直角坐标系，保留双精度，确定长度单位及版本。

- [TriangleMesh.h](../../Inc/Math/TriangleMesh.h) 提供 `Math::IntersectLineTriangle`、`Math::IntersectRayTriangle` 和 `Math::TriangleMeshIndex`。直线相交返回有符号参数，接受正值、零和负值，未命中时不写输出。射线和索引查询复用该判定，另按起点和最近距离筛选。射线为 `origin + t * direction`，调用前将 `nearest` 设为正无穷或已有上界。命中时更新为更小的参数 t，失败时保持原值。只有方向为单位向量时 t 才表示长度。`RayTriangleTolerance` 可指定行列式的相对或绝对阈值、边界容差和起点排除区间。
- `TriangleMeshIndex::Build` 按三角形构造包围盒树，只保存索引结构。顶点须可用下标读取三个有限分量，索引为三个一组的零基 `uint32_t`。空输入或非法索引会使该树无可用面。`Intersect` 需传入构建时的同一组顶点和索引。即使数量相同，内容变化后也应重新建树。构建与查询不得并发修改同一份缓冲区。
- `TriangleMeshIndex::Intersect` 每条射线只校验一次起点、方向和方向长度。候选面仍检查索引和顶点，与单面射线入口共用起点阈值及最近距离判定。树按面数对半划分，每个叶节点最多 8 面。深度优先遍历每层最多保留一个待访问的兄弟节点，使用容量为 `size_t` 有效位数的局部栈，查询间不共享可变状态。
- [SimplePolygon.h](../../Inc/Math/SimplePolygon.h) 的 `Math::TriangulateSimplePolygon` 接受局部米制双精度单环，输出清理后的顶点和三角索引。支持简单凹环、两种绕序、竖直面和可选闭合点。去除相邻重复点后投影一次，删除共线中间点时同步更新三维点和投影点。失败清空输出。内环及折叠曲面不在支持范围内。该接口不计算测地面积或土方量。
- 自交检查先为每条投影边计算按距离容差外扩的包围盒，只对包围盒重叠的非邻边计算四个有向面积。端点接触判断复用同一包围盒和有向面积。仍会枚举所有非邻边对，包围盒大量重叠时收益有限。
- 耳切按原顺序选择第一个可切的耳。对候选点先检查闭合对角边所在的半平面，再检查另两边。三次判断均保留原面积容差。细长三角形附近，面积容差允许的偏移可能超过距离容差，直接用距离容差过滤三角形包围盒可能改变剖分顺序。

[三角网检查](TriangleMeshCheck.cpp)和[多边形检查](SimplePolygonCheck.cpp)通过[地形定向回归入口](../GisMath/README.md#地形定向回归)运行。用逐面射线查询核对共边、顶点、斜射及有限距离上界下的最近命中。简单环测试核对清理后的顶点和切耳索引顺序，覆盖细长耳、距离和面积容差两侧的接触、非邻边交叉、共线重叠及失败清空。

## 常见调用路径

- 线性代数从 `CVector`、`CMatrix` 开始，组合运算通过 `CVecMat`。需要处理多组三维向量时，使用矩阵变换接口，并先用 `CVecMat::IsValid` 检查和准备输出空间。
- 姿态角可由 `CYPRAngle` 或 `CEulerAngle` 转成矩阵，再用于 `CMatrix`、`CQuaternion` 或向量旋转。角度单位为弧度，调用前明确约定轴序和左右乘方向。以绕 Z 轴正转 90° 为例，`R_z(π/2) * X` 得到 `−Y`，`X * R_z(π/2)` 得到 `Y`。
- 插值调用 `Numerical::Intpol` 的对应标量或向量重载。微分方程求解先实现匹配的回调签名，再配置积分器并调用步进或积分方法。
- `CVector`、`CMatrix` 的存储和基础运算属于 Math。地理坐标、椭球选择和测地线由 [GisMath](../GisMath/README.md) 负责，轨道与时间系统由 [Satellite](../Satellite/README.md) 负责，轨道任务和可见性由 [SatelliteToolKit](../SatelliteToolKit/README.md) 负责，集成示例和回归入口见 [TestSTK](../TestSTK/README.md)。

## 矩阵和向量拼接

[VecMat.cpp](Src/VecMat.cpp) 中的拼接运算按左右操作数的顺序排列数据，输入保持不变。

- `A & B` 在下方接行，要求列数相同。`row & A` 和 `A & row` 分别在首行和末行插入向量，长度须等于 `A` 的列数。
- `A | B` 在右侧接列，要求行数相同。`col | A` 和 `A | col` 分别在首列和末列插入向量，长度须等于 `A` 的行数。
- 矩阵拼接共用 `CopyMatrixBlock`，行列向量分别由 `SetRow` 和 `SetCol` 写入。形状不匹配时返回空矩阵。
- 向量与向量、向量与标量用 `&` 顺序连接，共用 `CopyVector`。`CVecMat::Stack(a, b)` 直接调用 `a & b`。

## 旋转与批量变换

矩阵与向量左右乘共用 `MultiplyMatrixVector`。矩阵在左时按行求积，在右时按列求积。3×3 矩阵分别调用 SOFA 的 `iauRxp` 和 `iauTrxp`，维数不匹配时返回空向量。

`CEulerAngle::CreateMatrix` 按 `EULERROTATE` 的枚举顺序查 12 组轴序，从单位阵依次左乘三次轴旋转。无效轴序返回单位阵。

`CQuaternion::GetMatrix` 和 `Translate` 通过 `InitCoefficient` 按需归一化并刷新九个旋转系数。矩阵重建成功时直接保留传入矩阵的系数。修改分量或做原地算术后，下一次变换重新计算。重建失败时恢复单位四元数。`q * v` 共用系数公式，直接使用当前分量，非单位四元数的结果可能与归一化变换不同。已内联旧 `SetX/Y/Z/S` 的客户端需用新版头文件重编译，才能让这些调用使缓存失效。

[`VectorMatrix3.h`](Inc/VectorMatrix3.h) 将分行存储的矩阵复制到连续的 3×3 数组。下面三个入口共用 `TransformVectors3`，逐组三个分量调用 SOFA 的 `iauRxp`，都支持原地变换。

| 入口 | 输入与输出约定 |
| --- | --- |
| `CVecMat::IsValid` → `CVecMat::CalReault` | 前者要求非空输入且维数是 3 的倍数，必要时扩大输出。后者要求矩阵有 3 列、至少 3 行，只使用前三行。分组不完整或输出不足返回 `false`。若绕过前者，后者对非空矩阵和空输入直接返回 `true`。 |
| `CMatrix::Translate` | 要求 3×3 矩阵和至少三个输入分量。只转换完整的三元组，按需扩大输出，尾部不足三个分量的部分不处理。 |
| `CQuaternion::Translate` | 至少需要三个输入分量，使用当前旋转系数，只处理完整的三元组。 |

## LU 分解与回代

[`LU_Decomp`](Src/MathCommonAlgorithm.cpp) 原地分解方阵并记录行交换，`LU_BackSub` 可用同一分解依次求解多个右端。行缩放因子在 4 阶及以下使用栈数组，更大矩阵用按阶数分配的 `CVector`。缩放选主元、全零行失败和零主元的处理沿用原规则。

需要完整逆矩阵时使用 `CVecMat::Inv`。[PDOP](../SatelliteToolKit/README.md#pdop-计算与并行控制) 只需要空间三个对角元，因此分解一次，依次回代前三个单位向量并读取对应分量。矩阵、置换和右端缓冲区由调用任务独占。

## 使用限制

- `CVector` 和 `CMatrix` 的下标访问不做边界检查。向量缩至零时释放缓冲区并清空指针，可重新分配。维度不兼容时，部分运算符会输出诊断并返回空结果。三维叉积只接受三个分量。 按维数构造的 `CVector(n)` 可能复用内存池里的旧数据。需要零向量时应显式赋零。
- `ItNeville` 和 `ItNewton` 共用一次调用内的插值工作区。1～3 点使用栈数组，更多点从内存池借用空间，结束时自动归还。点数非正、任一输入数组为空或分配失败时返回 0。调用方仍需保证节点互异。
- `ItCubicSpline` 要求至少两个有限且严格递增的节点，查询点也要有限。向量重载要求节点和样本数一致、各样本维数相同。区间外返回最近端点，校验失败时标量返回 0，向量返回空向量。
- `CMemPool` 使用同一把互斥锁保护初始化、扩容、分配、归还和释放。显式 `Release()` 遇到存活分配时推迟到最后一次 `Remove` 后释放缓冲区。库内的常量向量和矩阵也会占用内存池，因此调用 `Release()` 后进程内存占用可能不会立即减少。
- 各线程可独立创建和销毁向量与矩阵。修改同一个向量、矩阵、四元数或积分器实例时，调用者仍需同步其状态及回调辅助数据。
- 矩阵构造、复制及 `Resize` 共用行分配逻辑，仍逐行存储。复制构造和两种数组构造共用逐行复制逻辑。连续数组按目标列数换行，`double[][3]` 的源行宽始终为 3。比如取 3 行 2 列时，每行跳过第三项。空源、零维或二维源请求超过 3 列时得到空矩阵，调用方仍须保证源行数充足。
- 内存池默认首次分配 300 MiB，后续按需求扩容。单次申请失败时只扩容重试一次，申请尺寸必须在当前 TLSF 支持范围内。Windows DLL 使用方通过向量和矩阵分配数据，直接调用未导出的 `CMemPool::Create<T>` 模板会导致 LNK2019。
