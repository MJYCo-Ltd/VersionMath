#include <cmath>
#include <algorithm>
#include <limits>
#include <VersionMathCommon.h>
#include <Math/VecMat.h>
#include <Math/Sofa/sofa.h>
#include <Math/YPRAngle.h>
#include <Satellite/Date.h>
#include <Satellite/JPLEphemeris.h>
#include <Satellite/TimeSys.h>
#include <Satellite/CoorSys.h>
#include <GisMath/GisMath.h>
#include <SatelliteToolKit/SatelliteToolKit.h>

#include "../Inc/SatelliteToolKitCommon.h"
#include "../Inc/OrbitSampling.h"

using namespace Aerospace;
using namespace Math;

namespace {
bool SphereBlocked(const CVector& first, const CVector& second, const CVector* ray = nullptr);
bool GroundDirection(const PV& satECFPV, const Pos& station3DPos,
                     const CMatrix& matrix, CVector& vInsert, double& dAngle);
}

/// 判断时间是否有效
bool JudgeTimeValid(const BJTime &stStartTime, const BJTime &stEndTime,
                    double& dMJDStart, double& dMJDEnd)
{
    if (stStartTime.uHour > 23 || stEndTime.uHour > 23 ||
        stStartTime.uMinute > 59 || stEndTime.uMinute > 59 ||
        stStartTime.uSecond > 59 || stEndTime.uSecond > 59 ||
        stStartTime.uMSecond > 999 || stEndTime.uMSecond > 999)
        return false;
    CDate dateStart = SatelliteToolKitDetail::ToDate(stStartTime);
    CDate dateEnd = SatelliteToolKitDetail::ToDate(stEndTime);
    if (!dateStart || !dateEnd)
        return false;

    dMJDStart = dateStart.GetMJD();
    dMJDEnd = dateEnd.GetMJD();

    if(dMJDStart > dMJDEnd)
    {
        return(false);
    }

    return(true);
}

namespace {
bool GroundDirection(const PV& satECFPV, const Pos& station3DPos,
                     const CMatrix& tmpMatrix, CVector& vInsert, double& dAngle)
{
    /// 构建卫星本体到全局的转换矩阵
    CVector Pos(satECFPV.stP.dX,satECFPV.stP.dY,satECFPV.stP.dZ);


    CVector StationPos(station3DPos.dX,station3DPos.dY,station3DPos.dZ);
    CVector vGlobal = StationPos - Pos;

    /// 将全局的坐标转成局部坐标
    vInsert = tmpMatrix * vGlobal;

    CVector Center(0,0,1);
    double dDot = CVecMat::Dot(vInsert,Center);

    /// 如果与面平行
    const double length = vInsert.Length();
    if (!std::isfinite(length) || length <= 1e-7)
    {
        dAngle = std::numeric_limits<double>::quiet_NaN();
        return false;
    }
    dAngle = acos((std::max)(-1.0,(std::min)(1.0,dDot/length)));
    if(fabs(dDot) < DF_ZERO || dDot < 0 || SphereBlocked(Pos,StationPos,&vGlobal))
    {
        return(false);
    }
    else
    {
        /// 计算与z=1平面相交的点
        double dScale = 1.0 / vInsert.GetZ();
        vInsert *= dScale;
        return(true);
    }
}
}

bool InsertEllipseEarth(const Pos&rPos1, const Pos& rPos2)
{
    CVector vR1(rPos1.dX,rPos1.dY,rPos1.dZ);
    CVector vR2(rPos2.dX,rPos2.dY,rPos2.dZ);
    return InsertEllipseEarth(vR1,vR2);
}

/// 判断两点是否在地球之外
bool InsertEarth(const Pos &rPos1, const Pos &rPos2)
{
    CVector vR1(rPos1.dX,rPos1.dY,rPos1.dZ);
    CVector vR2(rPos2.dX,rPos2.dY,rPos2.dZ);
    return InsertEarth(vR1,vR2);
}

bool InsertEarth(const CVector &vR1, const CVector &vR2)
{
    return SphereBlocked(vR1,vR2);
}

namespace {
bool SphereBlocked(const CVector& vR1, const CVector& vR2, const CVector* ray)
{
    double dR1 = vR1.Length();

    double dDot = CVecMat::Dot(vR1,vR2);

    ///两者夹角
    double dB   = acos(dDot/dR1/vR2.Length());
    double dA   = acos(R_Earth/dR1);

    if(dA > dB)
    {
        return(false);
    }

    CVector vCross = CVecMat::Cross(vR1,vR2);
    double dS = vCross.Length();
    return dS / (ray ? ray->Length() : (vR1-vR2).Length()) < R_Earth;
}
}

bool InsertEllipseEarth(const CVector& vR1,const CVector& vR2)
{
    const CVector ray = vR2-vR1;
    return SatelliteToolKitDetail::EllipsoidBlocked(vR1,ray,ray.Length());
}

bool SatelliteToolKitDetail::EllipsoidBlocked(const CVector& vR1, const CVector& vGlobal, double dLength)
{
    CVector vInsertEarth(3);
    double dInsertLength;
    if(GisMath::CalLineInterEarth(vR1,vGlobal,vInsertEarth))
    {
        dInsertLength = (vInsertEarth-vR1).Length();
        if(dInsertLength < dLength)
        {
            return(true);
        }
    }
    return(false);
}
namespace SatelliteToolKitDetail {
GroundAttitude::GroundAttitude(const Pos& attitude, RotateType order)
    : zero(fabs(attitude.dX) < DF_ZERO && fabs(attitude.dY) < DF_ZERO && fabs(attitude.dZ) < DF_ZERO)
{
    if (!zero) rotation = CalRotateMatrix(attitude,order);
}
CMatrix GroundAttitude::Frame(const PV& state) const
{
    if (zero) return CalSatMatrix(state);
    return rotation*CalSatMatrix(state);
}
bool EvaluateGroundView(const PV& state, const Pos& ground, const GroundAttitude& attitude,
                        double horizontal, double vertical, ShapeType shape, GroundVisibility& result)
{
    if (shape != eEllipse && shape != eRectangle) return false;
    CVector direction;
    result.forward = GroundDirection(state,ground,attitude.Frame(state),direction,result.angle);
    result.visible = false;
    if (!std::isfinite(result.angle)) return false;
    result.margin = (std::min)(horizontal,vertical)-result.angle;
    if (result.forward)
        result.visible = FieldOfViewVisible(horizontal,vertical,result.angle,direction,shape,&result.margin);
    else if (result.margin >= 0.0)
        result.margin = -result.margin-1e-12;
    return true;
}
namespace {
bool PrepareStationFrame(const Pos& geoRadians, const Pos& positionEcf, StationFrame& out)
{
    if (!FinitePosition(positionEcf))
        return false;
    out.position = positionEcf;
    const CMatrix rotation = GisMath::GLOBAL2LOCAL(geoRadians.dX,geoRadians.dY);
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            out.globalToLocal[i][j] = rotation(i,j);
    return true;
}
}
bool PrepareStation(const Pos& geoRadians, const Pos& positionEcf, StationFrame& out)
{
    if (!FinitePosition(geoRadians)) return false;
    return PrepareStationFrame(geoRadians,positionEcf,out);
}
bool PrepareStation(const Pos& geoRadians, StationFrame& out)
{
    if (!FinitePosition(geoRadians)) return false;
    Pos position;
    if (!GisMath::LBH2XYZ(geoRadians.dX,geoRadians.dY,geoRadians.dZ,
                          position.dX,position.dY,position.dZ)) return false;
    return PrepareStationFrame(geoRadians,position,out);
}
double StationElevation(const StationFrame& station, const Pos& targetEcf, Pos* offset)
{
    double global[3] = {targetEcf.dX-station.position.dX,
                        targetEcf.dY-station.position.dY,
                        targetEcf.dZ-station.position.dZ};
    if (offset) *offset = {global[0],global[1],global[2]};
    double local[3];
    // Match iauRxp's accumulation order while reading the const station matrix.
    for (int i=0; i<3; ++i) {
        double sum = 0.0;
        for (int j=0; j<3; ++j)
            sum += station.globalToLocal[i][j]*global[j];
        local[i] = sum;
    }
    // Preserve CVecMat::AzEl's quotient and zero-direction NaN semantics.
    return atan(local[2]/sqrt(local[0]*local[0]+local[1]*local[1]));
}
double SolarElevation(double dMJD, const StationFrame& station)
{
    const double failure = std::numeric_limits<double>::quiet_NaN();
    CJPLEphemeris* pJPL = CJPLEphemeris::GetInstance();
    if (!pJPL) return failure;
    CTimeSys timeSys(dMJD);
    const CVector sun = pJPL->GetSunPos(timeSys.GetTT());
    if (sun.Size() != 3 || !std::isfinite(sun(0)) || !std::isfinite(sun(1)) ||
        !std::isfinite(sun(2)) || sun.Length() <= 1e-7) return failure;
    CVector ecf;
    if (!CCoorSys::J20002ECF(dMJD,sun,ecf) || ecf.Size() != 3)
        return failure;
    return StationElevation(station,Pos{ecf(0),ecf(1),ecf(2)});
}
}
double CalSolarAltitude(double dMJD,const Pos& ground)
{
    CJPLEphemeris* ephemeris = CJPLEphemeris::GetInstance();
    if (!ephemeris || !ephemeris->IsInit()) return -1;
    SatelliteToolKitDetail::StationFrame station;
    if (!SatelliteToolKitDetail::PrepareStation(ground,station))
        return std::numeric_limits<double>::quiet_NaN();
    return SatelliteToolKitDetail::SolarElevation(dMJD,station);
}

/// 计算卫星旋转矩阵
CMatrix CalSatMatrix(const PV &satPV)
{
    return CalSatMatrix(SatelliteToolKitDetail::PVToVector(satPV));
}

CMatrix CalSatMatrix(const CVector& vPV)
{
    CMatrix frame;
    if (!SatelliteBodyFrame(vPV,frame))
    {
        frame.Resize(3,3);
        frame = 0.0;
    }
    return frame;
}

namespace {
bool BodyFrame(double position[3], double velocityVector[3], CMatrix& frame, double* speed)
{
    double rZ[3] = {-position[0],-position[1],-position[2]}, rY[3], rX[3];
    iauPxp(rZ,velocityVector,rY);
    iauPxp(rY,rZ,rX);
    const double radius = iauPm(rZ), velocity = iauPm(velocityVector);
    const double normal = iauPm(rY), xLength = iauPm(rX);
    const double relativeMinimum = radius*velocity*1e-12;
    // Math::Normalize leaves axes of length <=1e-7 untouched. A relative
    // angular-momentum check also rejects nearly collinear orbital states.
    if (!std::isfinite(radius) || !std::isfinite(velocity) ||
        !std::isfinite(normal) || !std::isfinite(xLength) ||
        !std::isfinite(relativeMinimum) || radius <= 1e-7 || velocity <= 0.0 ||
        normal <= (std::max)(1e-7,relativeMinimum) || xLength <= 1e-7)
        return false;

    if (xLength != 1.0) iauSxp(1.0/xLength,rX,rX);
    if (normal != 1.0) iauSxp(1.0/normal,rY,rY);
    if (radius != 1.0) iauSxp(1.0/radius,rZ,rZ);

    frame.Resize(3,3);
    for (int i=0; i<3; ++i)
    {
        frame(0,i) = rX[i];
        frame(1,i) = rY[i];
        frame(2,i) = rZ[i];
    }
    if (speed)
        *speed = velocity;
    return true;
}

}
bool SatelliteBodyFrame(const PV& state, CMatrix& frame)
{
    if (!SatelliteToolKitDetail::FinitePosition(state.stP) ||
        !SatelliteToolKitDetail::FinitePosition(state.stV)) return false;
    double position[3]={state.stP.dX,state.stP.dY,state.stP.dZ};
    double velocity[3]={state.stV.dX,state.stV.dY,state.stV.dZ};
    return BodyFrame(position,velocity,frame,nullptr);
}
bool SatelliteBodyFrame(const CVector& state, CMatrix& frame, double* speed)
{
    if (!SatelliteToolKitDetail::FiniteState(state)) return false;
    double position[3]={state(0),state(1),state(2)};
    double velocity[3]={state(3),state(4),state(5)};
    return BodyFrame(position,velocity,frame,speed);
}
Math::YPRROTATE SatelliteToolKitDetail::RotationOrder(RotateType rotation)
{
    switch (rotation) {
    case Rota_PYR: case Rota_YZX: return PYR;
    case Rota_RYP: case Rota_XZY: return RYP;
    case Rota_RPY: case Rota_XYZ: return RPY;
    case Rota_YPR: case Rota_ZYX: return YPR;
    case Rota_YRP: case Rota_ZXY: return YRP;
    case Rota_PRY: case Rota_YXZ: default: return PRY;
    }
}
CMatrix CalRotateMatrix(const Pos& attitude, RotateType rotation)
{
    return CYPRAngle::CreateMatrix(attitude.dX,attitude.dY,attitude.dZ,
                                   SatelliteToolKitDetail::RotationOrder(rotation));
}

/// 判断载荷和地球是否相交
bool CanIntersection(const Pos &satPos, const CVector &rDir, const double &dMaxAngle)
{
    CVector vCenter(0,0,1);

    /// 两者夹角
    double dSigm = acos(CVecMat::Dot(rDir,vCenter));

    CVector vSatPos(satPos.dX,satPos.dY,satPos.dZ);

    double dSatSigm =  asin(R_Earth/vSatPos.Length());


    /// 判断是否相交
    return((dSatSigm + dMaxAngle) >= dSigm);
}

static double FieldOfViewMargin(double horizontal, double vertical, double angle,
                         const CVector& direction, ShapeType shape)
{
    if (shape == eEllipse && fabs(vertical-horizontal) < 1e-10)
        return vertical-angle;
    if ((std::min)(horizontal,vertical) > angle)
        return (std::min)(horizontal,vertical)-angle;
    const double x = direction.GetX()/tan(horizontal);
    const double y = direction.GetY()/tan(vertical);
    if (shape == eEllipse)
        return 1.0-x*x-y*y;
    return (std::min)(1.0-fabs(x),1.0-fabs(y));
}

bool FieldOfViewVisible(double horizontal, double vertical, double angle,
                        const CVector& direction, ShapeType shape, double* margin)
{
    const double value = FieldOfViewMargin(horizontal,vertical,angle,direction,shape);
    if (margin) *margin = value;
    return shape == eEllipse ? value >= 0.0 : value > 0.0;
}
