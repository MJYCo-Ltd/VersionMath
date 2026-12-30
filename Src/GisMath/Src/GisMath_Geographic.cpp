#include <cmath>
#include <Math/MemPool.h>
#include "GisMath_Common.h"

namespace {
int InverseGeodesic(double lon1, double lat1, double lon2, double lat2, double& distance,
                    double* azimuth1, double* azimuth2)
{
    const auto& ellipsoid = CurrentEllipsoid();
    geod_inverse(&ellipsoid, lat1 * DR2D, lon1 * DR2D,
                 lat2 * DR2D, lon2 * DR2D, &distance, azimuth1, azimuth2);
    if (azimuth1) *azimuth1 = iauAnp(*azimuth1 * DD2R);
    if (azimuth2) *azimuth2 = iauAnp(*azimuth2 * DD2R);
    return 0;
}
}

/// 经纬度和xyz的转换
bool GisLBH2XYZ(const geod_geodesic& ellipsoid, double dL, double dB, double dH, double &dX, double &dY, double &dZ)
{
    double dTemp[3];

    if(0 == iauGd2gce(ellipsoid.a,ellipsoid.f,dL,dB,dH,dTemp))
    {
        dX = dTemp[0];
        dY = dTemp[1];
        dZ = dTemp[2];
        return(true);
    }
    else
    {
        return(false);
    }
}

/// 经纬度和xyz的转换
bool GisXYZ2LBH(const geod_geodesic& ellipsoid, double dX, double dY, double dZ, double &dL, double &dB, double &dH)
{
    double dTemp[3];
    dTemp[0] = dX;
    dTemp[1] = dY;
    dTemp[2] = dZ;

    return(0 == iauGc2gde(ellipsoid.a,ellipsoid.f,dTemp,&dL,&dB,&dH));
}

/// 经纬度和xyz的转换
bool GisMath::LBH2XYZ(double lon, double lat, double height, double& x, double& y, double& z)
{
    return GisLBH2XYZ(CurrentEllipsoid(), lon, lat, height, x, y, z);
}

bool GisMath::XYZ2LBH(double x, double y, double z, double& lon, double& lat, double& height)
{
    return GisXYZ2LBH(CurrentEllipsoid(), x, y, z, lon, lat, height);
}

namespace {
bool ConvertCoordinates(const Math::CVector& input, Math::CVector& output,
                        bool (*convert)(const geod_geodesic&, double, double, double,
                                        double&, double&, double&))
{
    if (!Math::CVecMat::IsValid(input,output))
        return false;
    const auto& ellipsoid = CurrentEllipsoid();
    for (unsigned int i=0; i<input.Size(); i+=3)
    {
        if (!convert(ellipsoid,input(i),input(i+1),input(i+2),
                     output(i),output(i+1),output(i+2)))
            return false;
    }
    return true;
}
}

bool GisMath::LBH2XYZ(const Math::CVector &vGeo, Math::CVector &v3D)
{
    return ConvertCoordinates(vGeo,v3D,GisLBH2XYZ);
}

/// 经纬度和xyz的转换
bool GisMath::XYZ2LBH(const Math::CVector &v3D, Math::CVector &vGeo)
{
    return ConvertCoordinates(v3D,vGeo,GisXYZ2LBH);
}

/// 贝塞尔大地主题解算 正解
int  GisMath::CalBaiser(double dLon, double dLat, double dAzim, double dDist, double &dLon2, double &dLat2)
{

    const auto& ellipsoid = CurrentEllipsoid();
    /// 弧度转成度
    dLon *= DR2D;
    dLat *= DR2D;
    dAzim *= DR2D;

    geod_direct(&ellipsoid,dLat,dLon,dAzim,dDist,&dLat2,&dLon2,0);


    /// 度转成弧度
    dLat2 *= DD2R;
    dLon2 *= DD2R;

    return(0);
}

/// 贝塞尔大地主题解算 反解
int GisMath::CalBaiserF(double dLon1, double dLat1, double dLon2, double dLat2, double &dAzim1, double &dAzim2, double &dDist)
{

    return InverseGeodesic(dLon1, dLat1, dLon2, dLat2,
                           dDist, &dAzim1, &dAzim2);
}

/// 计算两个地理坐标的弧长
double GisMath::CalArcLen(double dLon1, double dLat1, double dLon2, double dLat2, GisMath::LENGTH_TYPE lenTYpe)
{
    double dDist;
    InverseGeodesic(dLon1, dLat1, dLon2, dLat2, dDist, nullptr, nullptr);

    switch (lenTYpe)
    {
    default:
        return(dDist);
    case KM:
        return(dDist*M2KM);
    case NMI:
        return(dDist*M2NMI);
    }
}

/// 计算多边形围成的面积
double GisMath::CalclutaGeoArea(const Math::CVector &vGeoIn, GisMath::AREA_TYPE type)
{
    const auto& ellipsoid = CurrentEllipsoid();
    /// 不足以构成多边形
    int n_xy = vGeoIn.Size()/2;
    if(n_xy < 3)
    {
        return(-1);
    }

    /// 构建临时数据
    double dArea,dLength,
            *dLon=new double [n_xy](),
            *dLat=new double [n_xy]();
    for(short i=0; i<n_xy; ++i)
    {
        dLon[i] = vGeoIn(i*2);
        dLat[i] = vGeoIn(i*2+1);
    }

    /// 计算多边形面积
    geod_polygonarea(&ellipsoid,dLat,dLon,n_xy,&dArea,&dLength);

    /// 释放空间
    delete []dLon;
    delete []dLat;

    switch (type)
    {
    default:
        return(fabs(dArea));
    case KMsqu:
        return(fabs(dArea)*Msqu2KMsqu);
    }
}
