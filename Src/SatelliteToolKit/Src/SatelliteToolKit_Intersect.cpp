#include <algorithm>
#include <cmath>
#include <Math/Sofa/sofa.h>
#include <VersionMathCommon.h>
#include <GisMath/GisMath.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include "../Inc/SatelliteToolKitCommon.h"

namespace
{
bool ValidFieldOfView(const Pos& attitude, RotateType rotation, double horizontal, double vertical)
{
    return SatelliteToolKitDetail::ValidFieldAngles(horizontal,vertical) &&
           SatelliteToolKitDetail::FinitePosition(attitude) && rotation >= Rota_PRY && rotation <= Rota_ZXY;
}

bool IntersectionFrame(const PV& pv, const CMatrix& rotation,
                       CVector& position, CMatrix& frame)
{
    position.Set(pv.stP.dX,pv.stP.dY,pv.stP.dZ);
    if (rotation.Row() != 3 || rotation.Col() != 3)
        return false;
    for (int i=0; i<3; ++i)
    {
        for (int j=0; j<3; ++j)
            if (!std::isfinite(rotation(i,j)))
                return false;
    }
    return SatelliteBodyFrame(pv,frame);
}

bool GroundCoordinate(const CVector& hit, Pos& result)
{
    if (!GisMath::XYZ2LBH(hit.GetX(),hit.GetY(),hit.GetZ(),
                         result.dX,result.dY,result.dZ) ||
        !SatelliteToolKitDetail::FinitePosition(result))
        return false;
    result.dX *= DR2D;
    result.dY *= DR2D;
    return true;
}

bool GroundIntersectionWithWorkspace(const CVector& position, const CVector& direction,
                                     CVector& hit, Pos& result)
{
    const double length = direction.Length();
    if (!(length > 0) || !std::isfinite(length))
        return false;
    return GisMath::CalLineInterEarth(position,direction,hit) &&
           GroundCoordinate(hit,result);
}
}

bool SatelliteToolKitDetail::GroundIntersection(const CVector& position, const CVector& direction, Pos& result)
{
    CVector hit(3);
    return GroundIntersectionWithWorkspace(position,direction,hit,result);
}

namespace {
template<class Direction>
vector<Pos> IntersectRays(const PV& satPV,
                      const CMatrix& rotateMatrix,
                      size_t count, Direction at)
{
    vector<Pos> vResult;

    CVector satGlobalPos(3);
    CMatrix tmpMatrix;
    if (!IntersectionFrame(satPV,rotateMatrix,satGlobalPos,tmpMatrix))
        return vResult;
    double attitude[3][3], body[3][3];
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
        attitude[i][j]=rotateMatrix(i,j); body[i][j]=tmpMatrix(i,j);
    }
    CVector direction(3), hit(3);
    vResult.reserve(count);
    for (size_t index=0; index<count; ++index)
    {
        const Pos one = at(index);
        double input[3]={one.dX,one.dY,one.dZ}, intermediate[3], output[3];
        iauTrxp(attitude,input,intermediate);
        iauTrxp(body,intermediate,output);
        direction.Set(output[0],output[1],output[2]);
        Pos tmpPos;
        // This interface represents one boundary: dropping a missed ray would bridge a gap.
        if (!GroundIntersectionWithWorkspace(satGlobalPos,direction,hit,tmpPos))
            return vector<Pos>();
        vResult.push_back(tmpPos);
    }
    return(vResult);
}

}
vector<Pos> Intersect(const PV& satPV, const CMatrix& rotation, const vector<Pos>& directions)
{
    return IntersectRays(satPV,rotation,directions.size(),[&](size_t i) { return directions[i]; });
}
/// 计算圆与地球相交的区域
vector<Pos> IntersectCircle(const PV& satPV,
                            const Pos& satPRY,
                            RotateType eRotate,
                            double dHAngle,
                            double dVAngle)
{
    vector<Pos> vResult;

    if (!ValidFieldOfView(satPRY,eRotate,dHAngle,dVAngle))
        return vResult;

    /// 计算旋转矩阵
    CMatrix rotateMatrix = CalRotateMatrix(satPRY,eRotate);
    CVector vDir(0.,0.,1.);
    vDir = vDir * rotateMatrix;

    double dMaxAngle = dHAngle > dVAngle ? dHAngle : dVAngle;
    if(!CanIntersection(satPV.stP,vDir,dMaxAngle))
    {
        return(vResult);
    }

    //// x=a cosθ　 y=b sinθ
    double dA = tan(dHAngle);
    double dB = tan(dVAngle);

    static const vector<Pos> unitCircle = [] {
        vector<Pos> points;
        for (double angle=0; angle<D2PI; angle+=DD2R)
            points.push_back(Pos{cos(angle),sin(angle),1});
        return points;
    }();
    return IntersectRays(satPV,rotateMatrix,unitCircle.size(),[&](size_t i) {
        return Pos{dA*unitCircle[i].dX,dB*unitCircle[i].dY,1};
    });
}


vector<Pos> IntersectRectangle(const PV& satPV,
                               const Pos& satPRY,
                               RotateType eRotate,
                               double dHAngle,
                               double dVAngle)
{
    vector<Pos> vResult;

    if (!ValidFieldOfView(satPRY,eRotate,dHAngle,dVAngle))
        return vResult;

    const CMatrix rotation = CalRotateMatrix(satPRY,eRotate);
    CVector position(3);
    CMatrix frame;
    if (!IntersectionFrame(satPV,rotation,position,frame))
        return vResult;
    const CMatrix transform = rotation * frame;

    // Read both ellipsoid axes in one coordinate batch.
    CVector axesGeo(0.,0.,0.,0.,DPI*0.5,0.),axesXYZ(6);
    if (!GisMath::LBH2XYZ(axesGeo,axesXYZ))
        return vResult;
    const double a = axesXYZ(0), b = axesXYZ(5);
    const CVector observer(position.GetX()/a,position.GetY()/a,position.GetZ()/b);
    const double distance = observer.Length();
    if (!(distance > 1) || !std::isfinite(distance*distance))
        return vResult;

    // In scaled-sphere coordinates the limb is the circle observer.dot(point)=1.
    const CVector normal = observer / distance;
    CVector axis = CVecMat::Cross(normal,std::fabs(normal.GetZ()) < 0.9 ?
                                  CVector(0.,0.,1.) : CVector(1.,0.,0.));
    axis.Normalize();
    const CVector second = CVecMat::Cross(normal,axis);
    const double radius = std::sqrt(1-1/(distance*distance));
    const CVector center = observer / (distance*distance);
    const CVector localCenter = transform *
            (CVector(a*center.GetX(),a*center.GetY(),b*center.GetZ())-position);
    const CVector localU = transform *
            CVector(a*radius*axis.GetX(),a*radius*axis.GetY(),b*radius*axis.GetZ());
    const CVector localV = transform *
            CVector(a*radius*second.GetX(),a*radius*second.GetY(),b*radius*second.GetZ());

    // These four homogeneous half-planes are exactly |x/z|<=tan(H), |y/z|<=tan(V).
    // Their intersection also enforces forward-facing rays (z>0).
    const CVector planes[] = {
        CVector(std::cos(dHAngle),0.,std::sin(dHAngle)),
        CVector(-std::cos(dHAngle),0.,std::sin(dHAngle)),
        CVector(0.,std::cos(dVAngle),std::sin(dVAngle)),
        CVector(0.,-std::cos(dVAngle),std::sin(dVAngle))
    };
    vector<double> angles;
    for (int i=0; i<360; ++i)
        angles.push_back(i*DD2R);
    for (const CVector& plane : planes)
    {
        const double c = CVecMat::Dot(plane,localCenter);
        const double u = CVecMat::Dot(plane,localU);
        const double v = CVecMat::Dot(plane,localV);
        const double amplitude = std::hypot(u,v);
        if (amplitude > 0 && std::fabs(c) <= amplitude)
        {
            const double phase = std::atan2(v,u);
            const double offset = std::acos(-c/amplitude);
            for (double angle : {phase-offset,phase+offset})
            {
                angle = std::fmod(angle+D2PI,D2PI);
                angles.push_back(angle);
            }
        }
    }
    std::sort(angles.begin(),angles.end());
    angles.erase(std::unique(angles.begin(),angles.end(),[](double x,double y) {
        return std::fabs(x-y) < 1e-12;
    }),angles.end());

    struct Vertex
    {
        CVector direction;
        bool limb;
    };
    vector<Vertex> boundary;
    for (double angle : angles)
        boundary.push_back({localCenter+std::cos(angle)*localU+std::sin(angle)*localV,true});

    // Clip the limb disk in its own planar section. Analytic circle/plane roots above
    // retain exact limb crossings; intersections of two planes retain exact FOV corners.
    for (const CVector& plane : planes)
    {
        if (boundary.empty())
            return vResult;
        vector<Vertex> clipped;
        Vertex previous = boundary.back();
        double previousSide = CVecMat::Dot(plane,previous.direction);
        for (const Vertex& current : boundary)
        {
            const double side = CVecMat::Dot(plane,current.direction);
            if ((side >= 0) != (previousSide >= 0))
            {
                const double t = previousSide/(previousSide-side);
                if (t < 1e-12)
                    clipped.push_back(previous);
                else if (t > 1-1e-12)
                    clipped.push_back(current);
                else
                    clipped.push_back({previous.direction+t*(current.direction-previous.direction),false});
            }
            if (side >= 0)
                clipped.push_back(current);
            previous = current;
            previousSide = side;
        }
        boundary.swap(clipped);
    }
    if (boundary.size() < 3)
        return vResult;

    double area = 0;
    for (size_t i=1; i+1<boundary.size(); ++i)
        area += CVecMat::Cross(boundary[i].direction-boundary[0].direction,
                               boundary[i+1].direction-boundary[0].direction).Length();
    if (!(area > 0) || !std::isfinite(area))
        return vResult;

    for (size_t i=0; i<boundary.size(); ++i)
    {
        const Vertex& current = boundary[i];
        const Vertex& nextVertex = boundary[(i+1)%boundary.size()];
        const CVector& next = nextVertex.direction;
        bool limbArc = current.limb && nextVertex.limb;
        if (limbArc)
            for (const CVector& plane : planes)
                if (std::fabs(CVecMat::Dot(plane,current.direction)) <= 1e-12*current.direction.Length() &&
                    std::fabs(CVecMat::Dot(plane,next)) <= 1e-12*next.Length())
                    limbArc = false;
        double cosine = CVecMat::Dot(current.direction,next)/
                (current.direction.Length()*next.Length());
        cosine = std::max(-1.,std::min(1.,cosine));
        const int samples = limbArc ? 1 :
                std::max(1,static_cast<int>(std::ceil(std::acos(cosine)/DD2R)));
        for (int j=0; j<samples; ++j)
        {
            const CVector local = current.direction+(double(j)/samples)*(next-current.direction);
            const CVector global = local * rotation * frame;
            Pos point;
            // Tangencies are known analytically; a quadratic discriminant can round below zero.
            const bool valid = (j == 0 && current.limb) ?
                    GroundCoordinate(position+global,point) : SatelliteToolKitDetail::GroundIntersection(position,global,point);
            if (!valid)
                return vector<Pos>();
            if (vResult.empty() || std::fabs(point.dX-vResult.back().dX) > 1e-10 ||
                std::fabs(point.dY-vResult.back().dY) > 1e-10)
                vResult.push_back(point);
        }
    }
    if (vResult.size() > 1 && std::fabs(vResult.front().dX-vResult.back().dX) <= 1e-10 &&
        std::fabs(vResult.front().dY-vResult.back().dY) <= 1e-10)
        vResult.pop_back();
    return vResult.size() >= 3 ? vResult : vector<Pos>();
}
