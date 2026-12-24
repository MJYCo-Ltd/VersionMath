#ifndef SATELLITETOOLKIT_H
#define SATELLITETOOLKIT_H

#include<string>
#include<vector>
#include <Math/VecMat.h>
#include <SatelliteToolKit/SatelliteToolKit_global.h>
#include <SatelliteToolKit/SatelliteToolKit_TypeDef.h>

/**
 * @brief 初始化卫星工具包的环境
 * @param sErrorInfo 错误信息
 * @return
 */
bool SATELLITETOOLKIT_EXPORT InitSatelliteToolKit(const std::string &sPath, std::string& sErrorInfo);

/**
 * @brief 释放卫星工具包占用的资源
 */
void SATELLITETOOLKIT_EXPORT CloseSatelliteToolKit();

/**
 * @brief 根据开普勒六根数计算卫星轨道
 * @param stStartTime 开始计算时间
 * @param stEndTime   结束时间
 * @param nStep       计算步长 [秒]
 * @param stKepler    开普勒六根数
 * @param stSatPos    轨道数据，uStepMs 以毫秒记录，包含起点和终点各一次
 * @return 失败时返回 false 并清空 stSatPos
 */
bool SATELLITETOOLKIT_EXPORT TwoBody(const BJTime& stStartTime,
                                     const BJTime& stEndTime,
                                     unsigned int nStep,
                                     const Kepler&  stKepler,
                                     SatellitePos& stSatPos);

/**
 * @brief 根据两行星历计算卫星轨道
 * @param stStartTime 开始计算时间
 * @param stEndTime   结束时间
 * @param nStepMs     计算步长 [毫秒]
 * @param sLine1       第一行星历
 * @param sLine2       第二行星历
 * @param stSatPos    轨道数据，uStepMs 以毫秒记录，包含起点和终点各一次
 * @return 失败时返回 false 并清空 stSatPos
 */
bool SATELLITETOOLKIT_EXPORT SGP4(const BJTime& stStartTime,
                                  const BJTime& stEndTime,
                                  unsigned int nStepMs,
                                  const std::string&  sLine1,
                                  const std::string&  sLine2,
                                  SatellitePos& stSatPos);

/**
 * @brief 计算太阳高度角在给定上下限内的时段。需先加载 JPL 星历。
 * @param stStartTime         开始时间 [北京时间]
 * @param stEndTime           结束时间 [北京时间]
 * @param fIncidentMinAngle   最小入射角度[弧度][0~fIncidentMaxAngle)
 * @param fIncidentMaxAngle   最大入射角度[弧度](fIncidentMinAngle,π/2]
 * @param stGeo               地面目标位置
 *                            经度、纬度、高度 [rad,rad,m]
 * @return 起止日历为北京时间，持续时间为秒。没有符合条件的时段或查询失败时返回空数组。
 */
std::vector<Period> SATELLITETOOLKIT_EXPORT SolarAltitude(const BJTime& stStartTime,
                                                     const BJTime& stEndTime,
                                                     float   fIncidentMinAngle,
                                                     float   fIncidentMaxAngle,
                                                     const Pos&   stGeo);

/**
 * @brief 计算太阳高度角
 * @param stTime  北京时间
 * @param stGeo   地面目标位置 经度、纬度、高度 [rad,rad,m]
 * @return
 */
double SATELLITETOOLKIT_EXPORT CalSolarAltitude(const BJTime& stTime,const Pos& stGeo);

/**
 * @brief 计算卫星相对地面可见弧段
 * @param stStartTime  开始时间     [北京时间]
 * @param stEndTime    结束时间     [北京时间]
 * @param stSatElement  使用其中的 TLE 数据
 * @param stPos        地面站经度、纬度 [度]，沿用椭球面高度 0 米
 * @param emRotate     载荷旋转顺序
 * @param satPRY       载荷旋转角度  [rad,rad,rad][绕X轴旋转,绕Y轴旋转,绕Z轴旋转]
 * @param dHAngle      水平视角     [rad] X轴方向
 * @param dVAngle      垂直视角     [rad] Y轴方向
 * @param emType       形状类型
 * @return 按时间排序的可见弧段。此重载历史上用 BJTime 字段存放 UTC，持续时间以秒计。
 */
std::vector<Period> SATELLITETOOLKIT_EXPORT VisiblePeriod(const BJTime& stStartTime,
                                                     const BJTime& stEndTime,
                                                     const Satellite_Element& stSatElement,
                                                     const Pos&   stPos,
                                                     RotateType emRotate,
                                                     const Pos& satPRY,
                                                     double  dHAngle,
                                                     double  dVAngle,
                                                     ShapeType emType);

/**
 * @brief 判断卫星和地面站是否可见
 * @param satECFPos          卫星位置    wgs84 坐标[m,m,m]
 * @param station3D          地面站位置  wgs84 坐标[m,m,m]
 * @param fVisibleAngle   最小可见角度  [弧度][0~π/2]
 * @return
 */
SATELLITETOOLKIT_EXPORT bool IsVisible(const Pos& satECFPos, const Pos& station3D, double dVisibleAngle);

/**
 * @brief 判断两个星是否可见
 * @param satECIPV        指定卫星的ECI位置 卫星的位置速度[ECI m,m,m m/s,m/s,m/s]
 * @param satoTherECIPV   观测星的ECI位置  卫星的位置速度[ECI m,m,m m/s,m/s,m/s]
 * @param dConeAngle      圆锥半角       [弧度][0~π/2]
 * @return
 */
SATELLITETOOLKIT_EXPORT bool IsVisible(const PV& satECIPV, const PV& satoTherECIPV, double dConeAngle);

/**
 * @brief 判断传感器是否可视
 * @param satPV           卫星的位置速度[ECF m,m,m m/s,m/s,m/s]
 * @param stationPos      地面位置     [m,m,m]
 * @param satPRY          卫星的姿态   [弧度,弧度,弧度][绕X轴旋转,绕Y轴旋转,绕Z轴旋转]
 * @param fVisibleHAngle  水平方向上的角度   [弧度] X轴方向
 * @param fVisibleVAngle  垂直方向上的角度   [弧度] Y轴方向
 * @param eRotate         旋转顺序
 * @return
 */
SATELLITETOOLKIT_EXPORT bool EllipseVisible(const PV& satECFPV, const Pos& station3DPos, const Pos& satPRY,
                                       double dVisibleHAngle, double dVisibleVAngle, RotateType eRotate);
SATELLITETOOLKIT_EXPORT bool RectangleVisible(const PV& satECFPV, const Pos& station3DPos, const Pos& satPRY,
                                              double dVisibleHAngle, double dVisibleVAngle, RotateType eRotate);

/**
 * @brief 在两条轨迹的时间交集内计算星间可见时段
 * @param stSatPosEye    观测星，vTimes 为递增的 UTC MJD，与 vJ2000 一一对应
 * @param stSatPosTarget 被观测星，时间和状态要求与观测星相同，采样步长可不同
 * @param fVisibleAngle  观测星的半角[弧度](0~π/2)
 * @return 起止日历为北京时间，持续时间为秒，vLLa 为空。
 */
std::vector<Period> SATELLITETOOLKIT_EXPORT VisiblePeriod(const SatellitePos& stSatPosEye,
                                                     const SatellitePos& stSatPosTarget,
                                                     float fVisibleAngle);

/**
 * @brief 计算载荷坐标系内各射线与地球椭球的交点
 * @param satPV     卫星的位置速度[ECF m,m,m m/s,m/s,m/s]
 * @param rotateMatrix 载荷姿态旋转矩阵
 * @param vAngle    局部方向向量列表，每项为 (x,y,z)
 * @return 命中点的经度、纬度和高度 [度、度、米]
 */
std::vector<Pos> SATELLITETOOLKIT_EXPORT Intersect(const PV& satPV,
                                              const Math::CMatrix &rotateMatrix,
                                              const std::vector<Pos>& vAngle);

/**
 * @brief 计算椭圆视场边界与地面的交点
 * @param satPV     地固系位置和速度 [米、米每秒]
 * @param satPRY    绕 X、Y、Z 轴的姿态角 [弧度]
 * @param eRotate   旋转顺序
 * @param dHAngle   水平半角 [弧度](0~π/2)
 * @param dVAngle   垂直半角 [弧度](0~π/2)
 * @return 交点的经度、纬度和高度 [度、度、米]
 */
std::vector<Pos> SATELLITETOOLKIT_EXPORT IntersectCircle(const PV& satPV,
                                                    const Pos& satPRY,
                                                    RotateType eRotate,
                                                    double dHAngle,
                                                    double dVAngle);

/**
 * @brief 卫星圆形载荷过某一点的时间段
 * @param stSatPos     递增的 UTC MJD 序列 vTimes 和对应的 vECF，按零姿态计算
 * @param stPos        地面位置 经度、纬度、高度 [弧度、弧度、米]
 * @param fAngle       圆锥半角[弧度](0~π/2)
 * @return 起止日历为北京时间，持续时间为秒，vLLa 为空。
 */
std::vector<Period> SATELLITETOOLKIT_EXPORT IntersectCircle(const SatellitePos& stSatPos,
                                                       const Pos& stPos,
                                                       float fAngle);

/**
 * @brief 计算某位置方锥与地面相交区
 * @param satPV     地固系位置和速度 [米、米每秒]
 * @param satPRY    绕 X、Y、Z 轴的姿态角 [弧度]
 * @param eRotate   旋转顺序
 * @param dHAngle   方锥水平半角[弧度](0~π/2)
 * @param dVAngle   方锥垂直半角[弧度](0~π/2)
 * @return 按边界排列的经度、纬度和高度 [度、度、米]，无交区时返回空数组。
 */
std::vector<Pos> SATELLITETOOLKIT_EXPORT IntersectRectangle(const PV& satPV,
                                                       const Pos& satPRY,
                                                       RotateType eRotate,
                                                       double dHAngle,
                                                       double dVAngle);

/**
 * @brief 根据地面位置计算卫星的姿态
 * @param satPV       卫星的位置速度[ECF m,m,m m/s,m/s,m/s]
 * @param rPos        地面位置     [m,m,m]
 * @param eRoteType   旋转顺序
 * @param satPRY      所求的姿态值
 * @return            可以计算姿态值为true，不可以计算为false
 */
bool SATELLITETOOLKIT_EXPORT CalPRY(const PV& satPV,
                                    const Pos& rPos,
                                    RotateType eRoteType,
                                    Pos& satPRY);

/**
 * @brief 卫星方形载荷过某一点的时间段
 * @param stSatPos     递增的 UTC MJD 序列 vTimes 和对应的 vECF，按零姿态计算
 * @param stPos        地面位置 经度、纬度、高度 [弧度、弧度、米]
 * @param fHAngle      方锥水平半角[弧度](0~π/2)
 * @param fVAngle      方锥垂直半角[弧度](0~π/2)
 * @return 起止日历为北京时间，持续时间为秒，vLLa 为空。
 */
std::vector<Period> SATELLITETOOLKIT_EXPORT IntersectRectangle(const SatellitePos& stSatPos,
                                                       const Pos& stPos,
                                                       float fHAngle,
                                                       float fVAngle);

/**
 * @brief 根据给定的轨道根数生成卫星星座
 * @param satTemplet    给定的卫星轨道
 * @param nPlanes       面数
 * @param nNumSats      每个面上的卫星数量
 * @param nFactor       相位因子 [0~nPlanes-1]
 * @param dRAANDelt     升交点差值 [弧度][0~2π]
 * @return      卫星轨道星历数组
 */
std::vector<Satellite_Element> SATELLITETOOLKIT_EXPORT CreateConstellatory(Satellite_Element satTemplet,
                                              int nPlanes,
                                              int nNumSats,
                                              int nFactor,
                                              double dRAANDelt);

/**
 * @brief 根据给定的轨道根数生成卫星星座
 * @param satTemplet    给定的卫星轨道
 * @param nPlanes       面数
 * @param nNumSats      每个面上的卫星数量
 * @param dDelt         相位差值   [rad]
 * @param dRAANDelt     升交点差值 [弧度][0~2π]
 * @return      卫星轨道星历数组
 */
std::vector<Satellite_Element> SATELLITETOOLKIT_EXPORT CreateConstellatoryBase(Satellite_Element satTemplet,
                                              int nPlanes,
                                              int nNumSats,
                                              double dDelt,
                                              double dRAANDelt);

/**
 *  根据给定的星历数据，分析指定位置的PDOP值
 *  vSatellite 卫星根数
 *  stEndTime   开始时间
 *  stEndTime   结束时间
 *  dDeltaTime  步长    [s]
 *  rPos        地面位置 [经纬高](deg,deg,m)
 */
std::vector<double> SATELLITETOOLKIT_EXPORT CalPDOP(const std::vector<Satellite_Element>& vSatellite,
                       const BJTime& stStartTime,
                       const BJTime& stEndTime,
                       double dDeltaTime,
                       const Pos& rPos);

/**
 * @brief 计算两颗卫星和地面站的夹角
 * @param vAx   卫星A在ecf下的位置速度 [m,m,m m/s,m/s,m/s]
 * @param vBx   卫星B在ecf下的位置速度 [m,m,m m/s,m/s,m/s]
 * @param rGroundStation 地面站的位置 [rad,rad,m]
 * @return
 */
std::vector<double> SATELLITETOOLKIT_EXPORT Cal2SatGroundAngle(const std::vector<PV>& vAx,
                                  const std::vector<PV>& vBx,
                                  const Pos& rGroundStation);

/**
 * @brief 计算两个地面站与卫星的夹角
 * @param vAx       所求的卫星的位置和速度
 * @param rGoundA
 * @param rGoundB
 * @return
 */
std::vector<double> SATELLITETOOLKIT_EXPORT CalSat2GroundAngle(const std::vector<PV>& vAx,
                                 const Pos& rGoundA,
                                 const Pos& rGoundB);

/**
 * @brief 根据指定轨道计算附近的轨道
 * @param nNum            所求轨道数量
 * @param stInsertTime    接近时刻
 * @param originOribit    原始轨道
 * @param dDistance       最远距离 [m]
 * @return
 */
std::vector<Kepler> SATELLITETOOLKIT_EXPORT CallDeribs(int nNum,const BJTime& stInsertTime,
                                                 const Satellite_Element& originOribit,double dDistance);

/**
 * @brief 判断两点是否被地球遮挡
 * @param rPos1
 * @param rPos2
 * @return
 */
bool SATELLITETOOLKIT_EXPORT InsertEarth(const Pos& rPos1, const Pos& rPos2);
bool SATELLITETOOLKIT_EXPORT InsertEarth(const Math::CVector& vR1, const Math::CVector& vR2);
bool SATELLITETOOLKIT_EXPORT InsertEllipseEarth(const Pos&rPos1, const Pos& rPos2);
bool SATELLITETOOLKIT_EXPORT InsertEllipseEarth(const Math::CVector& vR1, const Math::CVector& vR2);

/**
 * @brief 计算与卫星相交的轨道
 * @param originOribit
 * @param dAngle      [rad] 相差角度
 * @param stInsertTime 相交时刻
 * @return 相交时刻的轨道六根数
 */
Kepler SATELLITETOOLKIT_EXPORT InsertOribit(const Satellite_Element& originOribit,double dAngle,const BJTime& stInsertTime);

/**
 * @brief 由交点处的瞬时状态生成相交轨道
 * @param rPV 交点的 J2000 位置和速度 [米、米每秒]
 * @param dAngle 本体系内相对于 X 轴的方向角 [弧度]
 * @return 成功时返回六根数，输入未含历元，stEpoch 各字段为零。无效状态返回 Kepler{}。
 */
Kepler SATELLITETOOLKIT_EXPORT InsertOribit(const PV& rPV,double dAngle);

/**
 * @brief 通过卫星的位置姿态计算旋转矩阵
 * @param satPV 卫星的位置 速度
 * @return
 */
Math::CMatrix SATELLITETOOLKIT_EXPORT CalSatMatrix(const PV& satPV);
Math::CMatrix SATELLITETOOLKIT_EXPORT CalSatMatrix(const Math::CVector& vPV);
#endif
