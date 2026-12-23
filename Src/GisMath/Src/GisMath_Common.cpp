#include <cmath>
#include "GisMath_Common.h"

/*****************************************************
 * 东北天坐标系 笛卡尔坐标系，以物体的重心为坐标原点，物体的正东方向为X轴正方向，
 *            物体重心与地心连线的反方向(天)为Z轴正方向，
 *            根据右手定则，确定Y轴指向(指向正北)。
 *            该坐标系又称站心坐标系，因该坐标常用于地面站观测物体，因此原点又称站心。
 *****************************************************/

geod_geodesic       PJ_GEOD;
static bool         S_INIT(false);
/// 检查是否初始化
void CheckInit()
{
    if(!S_INIT)
    {
        GisMath::InitGis(GisMath::WGS_84);
    }
}

/// 初始化地理信息系统
void GisMath::InitGis(ELLIPSOID typeEllipsoid)
{
    double a, f;
    switch (typeEllipsoid)
    {
    case BJ_54:
        a = 6378245.0;
        f = 1.0 / 298.3;
        break;
    case GRS_80:
    case CGCS_2000:
        iauEform(GRS_80,&a,&f);
        break;
    case WGS_72:
        iauEform(WGS_72,&a,&f);
        break;
    case WGS_84:
    default:
        iauEform(WGS_84,&a,&f);
        break;
    }

    /// 初始化系数
    geod_init(&PJ_GEOD,a,f);
    S_INIT = true;
}

bool GisMath::CalLineInterEllipsoid(const Math::CVector& pt,const Math::CVector& stDir,Math::CVector& rInsertPos,
                                                    double dA,double dB)
{
    Math::CVector vDir(stDir);
    vDir.Normalize();

    double a2 = dA*dA;
    double b2 = dB*dB;
    double dx = vDir.GetX();
    double dy = vDir.GetY();
    double dz = vDir.GetZ();
    double ex = pt.GetX();
    double ey = pt.GetY();
    double ez = pt.GetZ();

    double A   = b2*(dx*dx + dy*dy) + a2*dz*dz;
    double B   = 2 * (b2*(dx*ex + dy*ey) + a2*dz*ez);
    double C   = b2*(ex*ex + ey*ey) + a2*ez*ez - a2*b2;

    /// 求该视线与椭球的两个交点
    double delta = B*B-4*A*C;
    if(delta<0) return false; //没有交点

    double deltaS = sqrt(delta);
    double t1 = (-B + deltaS)/(2*A);
    double t2 = (-B - deltaS)/(2*A);

    /// 如果t1,t2都小于0，表示在射线的反方向和椭球相交
    if(t1<0 && t2<0)
    {
        return(false);
    }

    /// 首先取射线方向
    /// 如果两个交点都在射线方向则取距离近的交点(第一个交点)
    double t = t1 < 0 ? t2 : t1 > t2 ? t2 : t1;

    if(rInsertPos.Size() < 3)
    {
        rInsertPos.Resize(3);
    }

    ///  根据直线参数方程：X = Dt + E，可得直线与椭球的交点坐标
    rInsertPos(0) = t * dx + ex;
    rInsertPos(1) = t * dy + ey;
    rInsertPos(2) = t * dz + ez;

    return(true);
}

/// 求射线与椭球的交点
bool GisMath::CalLineInterEarth(const Math::CVector &pt, const Math::CVector &stDir, Math::CVector &rInsertPos)
{
    CheckInit();
    return(CalLineInterEllipsoid(pt,stDir,rInsertPos,PJ_GEOD.a,PJ_GEOD.b));
}
