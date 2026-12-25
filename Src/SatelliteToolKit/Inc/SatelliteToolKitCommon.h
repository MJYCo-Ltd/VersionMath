#ifndef SATELLITETOOLKITCOMMON_H
#define SATELLITETOOLKITCOMMON_H
#include <vector>
#include <cmath>
#include <VersionMathCommon.h>
#include <Math/VecMat.h>
#include <Math/YPRAngle.h>
#include <SatelliteToolKit/SatelliteToolKit_TypeDef.h>

using namespace std;
using namespace Math;
namespace SatelliteToolKitDetail {
inline bool FinitePosition(const Pos& value) {
    return std::isfinite(value.dX) && std::isfinite(value.dY) && std::isfinite(value.dZ);
}
inline bool FiniteState(const CVector& value) {
    if (value.Size() != 6) return false;
    for (int i=0; i<6; ++i) if (!std::isfinite(value(i))) return false;
    return true;
}
inline bool ValidHalfAngle(double angle) {
    return std::isfinite(angle) && angle > 0.0 && angle < DPI/2;
}
inline bool ValidFieldAngles(double horizontal, double vertical) {
    return ValidHalfAngle(horizontal) && ValidHalfAngle(vertical);
}
struct GroundAttitude {
    bool zero;
    CMatrix rotation;
    GroundAttitude(const Pos& attitude, RotateType order);
    CMatrix Frame(const PV& state) const;
};
struct GroundVisibility {
    bool forward, visible;
    double angle, margin;
};
bool EvaluateGroundView(const PV& state, const Pos& ground, const GroundAttitude& attitude,
                        double horizontal, double vertical, ShapeType shape, GroundVisibility& result);
struct StationFrame { Pos position; double globalToLocal[3][3]; };
bool PrepareStation(const Pos& geoRadians, StationFrame& out);
bool PrepareStation(const Pos& geoRadians, const Pos& positionEcf, StationFrame& out);
// offset is target minus station in ECF, without normalization.
double StationElevation(const StationFrame& station, const Pos& targetEcf, Pos* offset = nullptr);
double SolarElevation(double mjd, const StationFrame& station);
Math::YPRROTATE RotationOrder(RotateType rotation);
bool GroundIntersection(const CVector& position, const CVector& direction, Pos& result);
bool EllipsoidBlocked(const CVector& first, const CVector& ray, double rayLength);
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
bool FieldOfViewVisible(double horizontal, double vertical, double angle,
                        const CVector& direction, ShapeType shape, double* margin = nullptr);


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

#endif // SATELLITETOOLKITCOMMON_H
