#ifndef SATELLITETOOLKITCOMMON_H
#define SATELLITETOOLKITCOMMON_H
#include <vector>
#include <Math/VecMat.h>
#include <Math/YPRAngle.h>
#include <SatelliteToolKit/SatelliteToolKit_TypeDef.h>

using namespace std;
using namespace Math;
namespace SatelliteToolKitDetail {
struct StationFrame { Pos position; double globalToLocal[3][3]; };
bool PrepareStation(const Pos& geoRadians, StationFrame& out);
bool PrepareStation(const Pos& geoRadians, const Pos& positionEcf, StationFrame& out);
// offset is target minus station in ECF, without normalization.
double StationElevation(const StationFrame& station, const Pos& targetEcf, Pos* offset = nullptr);
double SolarElevation(double mjd, const StationFrame& station);
Math::YPRROTATE RotationOrder(RotateType rotation);
bool GroundIntersection(const CVector& position, const CVector& direction, Pos& result);
}


/**
 * @brief 判断时间是否有效
 * @param stStartTime 开始有效
 * @param stEndTime   结束有效
 * @param dMJDStart   开始的约简儒略日
 * @param dMJDEnd     结束的约简儒略日
 * @return
 */
bool JudgeTimeValid(const BJTime &stStartTime, const BJTime &stEndTime,
                    double& dMJDStart, double& dMJDEnd);

// One validity rule and construction path for the satellite body axes.
bool SatelliteBodyFrame(const CVector& state, CMatrix& frame, double* speed = nullptr);
bool SatelliteBodyFrame(const PV& state, CMatrix& frame);

// Shared single-time evaluations; margin is a search aid, visible is authoritative.
bool EvaluateSatelliteVisibility(const PV& eye, const PV& target, double angle,
                                bool& visible, double& margin);
bool EvaluateGroundVisibility(const PV& state, const Pos& ground, const Pos& attitude,
                             double horizontal, double vertical, RotateType rotation,
                             ShapeType shape, bool& visible, double& margin);
double FieldOfViewMargin(double horizontal, double vertical, double angle,
                         const CVector& direction, ShapeType shape);

/**
 * @brief 判断点是否与载荷相交
 * @param satECFPV
 * @param station3DPos
 * @param satPRY
 * @param eRotate
 * @return
 */
bool JudgeIsInsert(const PV& satECFPV, const Pos& station3DPos, const Pos& satPRY,
                   RotateType eRotate, CVector& vInsert, double &dAngle);

///**
// * @brief 判断两点是否被地球遮挡
// * @param rPos1
// * @param rPos2
// * @return
// */
//bool  InsertEarth(const Pos& rPos1,const Pos& rPos2);
//bool  InsertEarth(const CVector& vR1, const CVector& vR2);

/**
 * @brief 计算卫星的旋转矩阵
 * @param satPV       卫星位置速度
 * @param satPRY      卫星姿态
 * @param eRotate     卫星旋转顺序
 * @return
 */
CMatrix CalSatRoteMatrix(const PV& satPV, const Pos& satPRY, RotateType eRotate);

///**
// * @brief 通过卫星的位置姿态计算旋转矩阵
// * @param satPV 卫星的位置 速度
// * @return
// */
//CMatrix CalSatMatrix(const PV& satPV);
//CMatrix CalSatMatrix(const CVector& vPV);

/**
 * @brief 通过旋转模型计算旋转矩阵
 * @param satPRY
 * @param eROtate
 * @return
 */
CMatrix CalRotateMatrix(const Pos& satPRY, RotateType eRotate);

/**
 * @brief 计算太阳高度角
 * @param dMJD               约简儒略日
 * @param stGruondStation    地面站经纬度信息
 * @return
 */
double CalSolarAltitude(double dMJD, const Pos& gruondStationGeo);

/**
 * @brief 是否相交
 * @param satPos    卫星位置
 * @param rDir      旋转后载荷指向
 * @param dMaxAngle 载荷最大的角度
 * @return
 */
bool CanIntersection(const Pos& satPos, const CVector &rDir, const double& dMaxAngle);

/**
 * @brief 判断角度是否在椭圆内
 * @param dHAngle
 * @param dVAngle
 * @param dAngle
 * @return
 */
bool EllipseVisible(const double& dVisibleHAngle, const double& dVisibleVAngle, const double& dAngle, const CVector& vInsert);

/**
 * @brief 判断角度是否在矩形内
 * @param dVisibleHAngle
 * @param dVisibleVAngle
 * @param dAngle
 * @param vInsert
 * @return
 */
bool RectangleVisible(const double& dVisibleHAngle, const double& dVisibleVAngle, const double& dAngle, const CVector& vInsert);
#endif // SATELLITETOOLKITCOMMON_H
