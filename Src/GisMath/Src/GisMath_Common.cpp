#include <cmath>
#include <array>
#include <atomic>
#include "GisMath_Common.h"

/*****************************************************
 * 东北天坐标系 笛卡尔坐标系，以物体的重心为坐标原点，物体的正东方向为X轴正方向，
 *            物体重心与地心连线的反方向(天)为Z轴正方向，
 *            根据右手定则，确定Y轴指向(指向正北)。
 *            该坐标系又称站心坐标系，因该坐标常用于地面站观测物体，因此原点又称站心。
 *****************************************************/

namespace {
const std::array<geod_geodesic, 5>& Ellipsoids()
{
    // Serialize GeographicLib's own first-use initialization without modifying it.
    static const std::array<geod_geodesic, 5> ellipsoids = [] {
        std::array<geod_geodesic, 5> result{};
        for (int i = 0; i < 5; ++i)
        {
            const auto type = static_cast<GisMath::ELLIPSOID>(i + 1);
            double a, f;
            if (type == GisMath::BJ_54)
            {
                a = 6378245.0;
                f = 1.0 / 298.3;
            }
            else
                iauEform(type == GisMath::CGCS_2000 ? GisMath::GRS_80 : type, &a, &f);
            geod_init(&result[i], a, f);
        }
        return result;
    }();
    return ellipsoids;
}

std::atomic<const geod_geodesic*>& SelectedEllipsoid()
{
    static std::atomic<const geod_geodesic*> selected{&Ellipsoids()[0]};
    return selected;
}
}

const geod_geodesic& CurrentEllipsoid()
{
    return *SelectedEllipsoid().load(std::memory_order_acquire);
}

void GisMath::InitGis(ELLIPSOID typeEllipsoid)
{
    const int index = typeEllipsoid >= WGS_84 && typeEllipsoid <= CGCS_2000
            ? static_cast<int>(typeEllipsoid) - 1 : 0;
    SelectedEllipsoid().store(&Ellipsoids()[index], std::memory_order_release);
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
    const auto& ellipsoid = CurrentEllipsoid();
    return(CalLineInterEllipsoid(pt,stDir,rInsertPos,ellipsoid.a,ellipsoid.b));
}
