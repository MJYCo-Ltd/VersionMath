#include <cmath>
#include "GisMath_Common.h"

namespace {
Math::CMatrix LocalRotation(double lon, double lat, bool inverse)
{
    double rotation[3][3];
    iauIr(rotation);
    iauRz(lon, rotation);
    iauRy(-lat, rotation);
    double enu[3][3];
    for (int j = 0; j < 3; ++j)
    {
        enu[0][j] = rotation[1][j];
        enu[1][j] = rotation[2][j];
        enu[2][j] = rotation[0][j];
    }
    if (inverse)
        iauTr(enu, enu);
    return Math::CMatrix(enu, 3, 3);
}

Math::CMatrix LocalOffsetRotation(double azim, double elev, double roll)
{
    return Math::CVecMat::R_z(azim) * Math::CVecMat::R_x(-elev)
         * Math::CVecMat::R_y(-roll);
}

Math::CVector AzElToLocal(double azim, double elev, double dist)
{
    // Angles are radians and distance is metres. Azimuth runs clockwise from
    // north; VecPolar runs counterclockwise from east in the ENU plane.
    return Math::CVecMat::VecPolar(DPI*0.5-azim,elev,dist);
}

bool TransformCoordinates(double lon, double lat, const Math::CVector& input,
                          Math::CVector& output,
                          Math::CMatrix (*rotation)(double, double))
{
    if (!Math::CVecMat::IsValid(input,output))
        return false;
    return Math::CVecMat::CalReault(rotation(lon,lat),input,output);
}

Math::CVector LocalOffsetEndXYZ(double lon, double lat,
                               double x, double y, double z,
                               const Math::CVector& offset)
{
    // Preserve the original row-vector multiplication order.
    const Math::CVector global = offset * GisMath::GLOBAL2LOCAL(lon,lat);
    return Math::CVector(x + global(0), y + global(1), z + global(2));
}

Math::CVector GlobalDeltaToLocal(double lon, double lat,
                                 double x1, double y1, double z1,
                                 double x2, double y2, double z2)
{
    return GisMath::GLOBAL2LOCAL(lon, lat)
         * Math::CVector(x2 - x1, y2 - y1, z2 - z1);
}

bool GeoEndFromLocal(const geod_geodesic& ellipsoid,
                     double lon, double lat, double height,
                     const Math::CVector& offset,
                     double& lon2, double& lat2, double& height2)
{
    double xyz[3];
    if (!GisLBH2XYZ(ellipsoid,lon,lat,height,xyz[0],xyz[1],xyz[2]))
        return false;
    const Math::CVector end = LocalOffsetEndXYZ(lon,lat,xyz[0],xyz[1],xyz[2],offset);
    return GisXYZ2LBH(ellipsoid,end(0),end(1),end(2),lon2,lat2,height2);
}

Math::CVector GeoDeltaToLocal(double dLon1, double dLat1, double dHeight1,
                              double dLon2, double dLat2, double dHeight2)
{
    const auto& ellipsoid = CurrentEllipsoid();
    double xyz1[3], xyz2[3];
    if (!GisLBH2XYZ(ellipsoid, dLon1, dLat1, dHeight1, xyz1[0], xyz1[1], xyz1[2]) ||
        !GisLBH2XYZ(ellipsoid, dLon2, dLat2, dHeight2, xyz2[0], xyz2[1], xyz2[2]))
        return Math::CVector();

    return GlobalDeltaToLocal(dLon1, dLat1,
                              xyz1[0], xyz1[1], xyz1[2],
                              xyz2[0], xyz2[1], xyz2[2]);
}

/// 从站心 ENU 向量计算方位角、俯仰角和距离
void LocalVectorToAzEl(const Math::CVector& vLocal,
                       double &dAzim, double &dElev, double &dDist)
{
    Math::CVecMat::AzEl(vLocal,dAzim,dElev);
    dDist = vLocal.Length();
}
}

/// 全局坐标到局部坐标的转换
bool GisMath::GLOBAL2LOCAL(double dL, double dB, const Math::CVector &vGlobal, Math::CVector &vLocal)
{
    return TransformCoordinates(dL,dB,vGlobal,vLocal,
                                GLOBAL2LOCAL);
}

/// 局部坐标转到全局坐标
bool GisMath::LOCAL2GLOBAL(double dL, double dB, const Math::CVector &vLocal, Math::CVector &vGlobal)
{
    return TransformCoordinates(dL,dB,vLocal,vGlobal,
                                LOCAL2GLOBAL);
}

/// 将全局坐标转成局部坐标
Math::CMatrix GisMath::GLOBAL2LOCAL(double dL, double dB)
{
    return LocalRotation(dL, dB, false);
}

/// 局部坐标转成全局坐标
Math::CMatrix GisMath::LOCAL2GLOBAL(double dL, double dB)
{
    return LocalRotation(dL, dB, true);
}

/// 根据给定的地理坐标，俯仰、方位、距离，计算所求点的地理坐标
int GisMath::GeoCalEndGeo(double dLon, double dLat, double dHeight, double dAzim, double dElev, double dDist, double &dLon2, double &dLat2, double &dHeight2)
{
    const auto& ellipsoid = CurrentEllipsoid();
    const Math::CVector offset = AzElToLocal(dAzim,dElev,dDist);
    GeoEndFromLocal(ellipsoid,dLon,dLat,dHeight,offset,dLon2,dLat2,dHeight2);
    return 0;
}

/// 根据给定经纬度，俯仰、方位、翻滚、偏移地址，计算所求点的地理坐标
int GisMath::GeoCalEndGeo(double dLon, double dLat, double dHeight,
                          double dAzim, double dElev, double dRoll,
                          double dX, double dY, double dZ,
                          double &dLon2, double &dLat2, double &dHeight2)
{
    const auto& ellipsoid = CurrentEllipsoid();
    const Math::CVector offset = LocalOffsetRotation(dAzim,dElev,dRoll)
                              * Math::CVector(dX,dY,dZ);
    return GeoEndFromLocal(ellipsoid,dLon,dLat,dHeight,offset,dLon2,dLat2,dHeight2) ? 0 : -1;
}

/// 根据给定的世界坐标，俯仰、方位、距离，计算所求点的世界坐标
int GisMath::XYZCalEndXYZ(double dX, double dY, double dZ, double dAzim, double dElev, double dDist, double &dX2, double &dY2, double &dZ2)
{
    const auto& ellipsoid = CurrentEllipsoid();
    double dLon,dLat,dHeight;
    if (!GisXYZ2LBH(ellipsoid,dX,dY,dZ,dLon,dLat,dHeight))
        return 0;
    const Math::CVector offset = AzElToLocal(dAzim,dElev,dDist);
    const Math::CVector end = LocalOffsetEndXYZ(dLon,dLat,dX,dY,dZ,offset);
    dX2 = end(0);
    dY2 = end(1);
    dZ2 = end(2);
    return 0;
}

/// 根据两个地理坐标计算第二个相对于第一个的方位角、俯仰角
int GisMath::CalAzElGeo(double dLon1, double dLat1, double dHeight1, double dLon2, double dLat2, double dHeight2, double &dAzim, double &dElev, double &dDist)
{
    const Math::CVector vLocal = GeoDeltaToLocal(dLon1, dLat1, dHeight1,
                                                 dLon2, dLat2, dHeight2);
    if (vLocal.IsEmpty())
        return 0;

    LocalVectorToAzEl(vLocal, dAzim, dElev, dDist);

    return(0);
}

int GisMath::CalAzElGeo(double dLon1, double dLat1, double dHeight1,
                        double dLon2, double dLat2, double dHeight2,
                        double dAzim, double dElev, double dRoll,
                        double &dX, double &dY, double &dZ)
{
    Math::CVector vTemp = GeoDeltaToLocal(dLon1, dLat1, dHeight1,
                                          dLon2, dLat2, dHeight2);
    if (vTemp.IsEmpty())
        return -1;

    /// 反向使用与正向相同的组合矩阵的转置。
    vTemp = vTemp * LocalOffsetRotation(dAzim,dElev,dRoll);

    dX = vTemp(0);
    dY = vTemp(1);
    dZ = vTemp(2);

    return(0);
}

/// 根据两个世界坐标计算第二个相对于第一个的方位角、俯仰角
int GisMath::CalAzElXYZ(double dX1, double dY1, double dZ1, double dX2, double dY2, double dZ2, double &dAzim, double &dElev, double &dDist)
{
    const auto& ellipsoid = CurrentEllipsoid();
    double dLon,dLat,dHeight;
    if (!GisXYZ2LBH(ellipsoid,dX1,dY1,dZ1,dLon,dLat,dHeight))
        return 0;

    Math::CVector vLocal = GlobalDeltaToLocal(dLon, dLat,
                                              dX1, dY1, dZ1,
                                              dX2, dY2, dZ2);
    LocalVectorToAzEl(vLocal,dAzim,dElev,dDist);

    return(0);
}

bool GisMath::WGS842GJC02(double& dLon,double& dLat)
{
    double x=dLon - 105.0;
    double y=dLat - 35.0;

    const double rootX = sqrt(abs(x));
    const double xyTerm = 0.1 * x * y;
    double dTempLat = -100.0 + 2.0 * x + 3.0 * y + 0.2 * y * y + xyTerm + 0.2 * rootX;
    double dTempLon = 300.0 + x + 2.0 * y + 0.1 * x * x + xyTerm + 0.1 * rootX;
    const double common = (20.0 * sin(6.0 * x * DPI) + 20.0 * sin(2.0 * x * DPI)) * 2.0 / 3.0;
    dTempLat += common;
    dTempLon += common;
    dTempLat += (20.0 * sin(y * DPI) + 40.0 * sin(y / 3.0 * DPI)) * 2.0 / 3.0;
    dTempLat += (160.0 * sin(y / 12.0 * DPI) + 320 * sin(y * DPI / 30.0)) * 2.0 / 3.0;
    dTempLon += (20.0 * sin(x * DPI) + 40.0 * sin(x / 3.0 * DPI)) * 2.0 / 3.0;
    dTempLon += (150.0 * sin(x / 12.0 * DPI) + 300.0 * sin(x / 30.0 * DPI)) * 2.0 / 3.0;

    double radLat = dLat *DD2R;
    double magic = sin(radLat);
    magic = 1 - 0.00669342162296594323 * magic * magic;
    double sqrtMagic = sqrt(magic);
    dTempLat = (dTempLat * 180.0) / ((6378245.0 * (1 - 0.00669342162296594323)) / (magic * sqrtMagic) * DPI);
    dTempLon = (dTempLon * 180.0) / (6378245.0 / sqrtMagic * cos(radLat) * DPI);
    dLat += dTempLat;
    dLon += dTempLon;
    return(true);
}
