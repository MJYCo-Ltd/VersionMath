#include <cmath>
#include <algorithm>
#include <Math/VecMat.h>
#include <GisMath/GisMath.h>
#include <Satellite/CoorSys.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include "../Inc/SatelliteToolKitCommon.h"

using namespace Math;
using namespace Aerospace;

/// 地面站对卫星的可见
bool IsVisible(const Pos& satECFPos, const Pos& station3D, double dVisibleAngle)
{
    double dL,dB,dH;
    if (!GisMath::XYZ2LBH(station3D.dX, station3D.dY, station3D.dZ, dL, dB, dH))
        return false;

    SatelliteToolKitDetail::StationFrame station;
    if (!SatelliteToolKitDetail::PrepareStation(Pos{dL,dB,dH},station3D,station)) return false;
    return SatelliteToolKitDetail::StationElevation(station,satECFPos) > dVisibleAngle;
}

/// 判断两个星是否可见
bool IsVisible(const PV& satECIPV, const PV& satoTherECIPV, double dConeAngle)
{
    bool visible;
    double margin;
    return EvaluateSatelliteVisibility(satECIPV,satoTherECIPV,dConeAngle,visible,margin) && visible;
}

bool EvaluateSatelliteVisibility(const PV& satECIPV, const PV& satoTherECIPV,
                                 double dConeAngle, bool& visible, double& margin)
{
    CMatrix tmpMatrix;
    if (!SatelliteBodyFrame(satECIPV,tmpMatrix))
        return false;
    /// 构建卫星本体到全局的转换矩阵
    CVector Pos(satECIPV.stP.dX,satECIPV.stP.dY,satECIPV.stP.dZ);

    CVector StationPos(satoTherECIPV.stP.dX,satoTherECIPV.stP.dY,satoTherECIPV.stP.dZ);
    CVector vGlobal = StationPos - Pos;

    double dLength = vGlobal.Length();
    if (!std::isfinite(dLength) || dLength <= 1e-7)
        return false;
    /// 将全局的坐标转成局部坐标
    CVector vInsert = tmpMatrix * vGlobal;

    CVector Center(0,0,1);
    double dDot = CVecMat::Dot(vInsert,Center);
    const double cosine = dDot/dLength;
    if (!std::isfinite(cosine))
        return false;
    double dAngle = acos((std::max)(-1.0,(std::min)(1.0,cosine)));

    margin = dConeAngle-dAngle;
    const bool blocked = SatelliteToolKitDetail::EllipsoidBlocked(Pos,vGlobal,dLength);
    visible = !blocked && margin > 0.0;
    if (blocked)
        margin = -fabs(margin)-1e-12;
    return true;
}

/// 卫星对地面目标的可见
bool EllipseVisible(const PV& satECFPV, const Pos& station3DPos, const Pos& satPRY,
               double dVisibleHAngle, double dVisibleVAngle, RotateType eRotate)
{
    SatelliteToolKitDetail::GroundVisibility result;
    return SatelliteToolKitDetail::EvaluateGroundView(satECFPV,station3DPos,
            SatelliteToolKitDetail::GroundAttitude(satPRY,eRotate),dVisibleHAngle,
            dVisibleVAngle,eEllipse,result) && result.visible;
}

bool RectangleVisible(const PV& satECFPV, const Pos& station3DPos, const Pos& satPRY,
                      double dVisibleHAngle, double dVisibleVAngle, RotateType eRotate)
{
    SatelliteToolKitDetail::GroundVisibility result;
    return SatelliteToolKitDetail::EvaluateGroundView(satECFPV,station3DPos,
            SatelliteToolKitDetail::GroundAttitude(satPRY,eRotate),dVisibleHAngle,
            dVisibleVAngle,eRectangle,result) && result.visible;
}
