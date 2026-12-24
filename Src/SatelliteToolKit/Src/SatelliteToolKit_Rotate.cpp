#include <cmath>
#include <Math/VecMat.h>
#include <Math/Quaternion.h>
#include <Math/YPRAngle.h>
#include <Satellite/SGP4.h>
#include <Satellite/Kepler.h>
#include <Satellite/Date.h>
#include <Satellite/CoorSys.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include <VersionMathCommon.h>
#include "../Inc/SatelliteToolKitCommon.h"
#include "../Inc/OrbitSampling.h"

namespace {

Kepler InsertOrbit(const Math::CVector& vECI, double dAngle, const BJTime& stEpoch)
{
    Kepler tmpKepler{};
    if (vECI.Size() != 6 || !std::isfinite(dAngle))
        return tmpKepler;
    Math::CMatrix frame;
    double dVelocityLength;
    if (!SatelliteBodyFrame(vECI,frame,&dVelocityLength))
        return tmpKepler;

    Math::CVector vLocal = Math::CVector(1,0,0) * Math::CVecMat::R_z(dAngle);
    Math::CVector vGlobal = vLocal * frame;
    vGlobal.Normalize();
    Math::CVector vNewV = dVelocityLength * vGlobal;
    Math::CVector vAdjustedECI(vECI);
    vAdjustedECI(3) = vNewV(0);
    vAdjustedECI(4) = vNewV(1);
    vAdjustedECI(5) = vNewV(2);

    const Math::CVector vKepler = Satellite::CKepler::ClassicalElements(GM_Earth, vAdjustedECI);
    if (vKepler.Size() != 6)
        return tmpKepler;
    for (int i = 0; i < 6; ++i)
        if (!std::isfinite(vKepler(i)))
            return tmpKepler;
    return SatelliteToolKitDetail::VectorToKepler(vKepler, stEpoch);
}

}

/// 计算姿态
bool CalPRY(const PV& satPV,const Pos& rPos,RotateType eRoteType,Pos& satPRY)
{
    if(InsertEarth(satPV.stP,rPos))
    {
        return(false);
    }

    CMatrix tmpMatrix = CalSatMatrix(satPV);
    CVector globalPos(rPos.dX - satPV.stP.dX,rPos.dY - satPV.stP.dY,rPos.dZ - satPV.stP.dZ);
    CVector localPos = tmpMatrix * globalPos;

    CVector vZ(0,0,1);
    localPos.Normalize();

    /// 根据叉乘 计算法向量
    CVector vAxis = CVecMat::Cross(vZ,localPos);

    /// 根据点乘 计算旋转角度
    double dDot = CVecMat::Dot(vZ,localPos);
    double dAngle =acos(dDot);
    CQuaternion quatation(vAxis,dAngle);
    CMatrix rotateMatrix = quatation.GetMatrix();

    YPR_Rotate tmpRotate;
    CYPRAngle::CalTransform(rotateMatrix,SatelliteToolKitDetail::RotationOrder(eRoteType),tmpRotate);

    satPRY.dX = tmpRotate.dX;
    satPRY.dY = tmpRotate.dY;
    satPRY.dZ = tmpRotate.dZ;

    return(true);
}

/// 计算相交时刻的卫星轨道
Kepler InsertOribit(const Satellite_Element& originOribit,double dAngle,const BJTime& stInsertTime)
{
    Math::CVector vECI;
    if (!SatelliteToolKitDetail::J2000State(originOribit,stInsertTime,vECI))
        return {};
    return InsertOrbit(vECI,dAngle,stInsertTime);
}

Kepler InsertOribit(const PV& rPV, double dAngle)
{
    return InsertOrbit(SatelliteToolKitDetail::PVToVector(rPV),dAngle,BJTime{});
}
