#include <cmath>
#include <algorithm>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include <VersionMathCommon.h>
#include <Math/Quaternion.h>
#include <Math/VecMat.h>
#include <Math/YPRAngle.h>
#include <Math/EulerAngle.h>
#include <Math/Intpol.h>
#include <Math/MathCommonAlgorithm.h>
#include <GisMath/GisMath.h>
#include <Satellite/Atmosphere.h>
#include <Satellite/CoorSys.h>
#include <Satellite/Date.h>
#include <Satellite/IRESInfo.h>
#include <Satellite/JPLEphemeris.h>
#include <Satellite/Kepler.h>
#include <Satellite/SGP4.h>
#include <Satellite/TimeSys.h>
#include <Satellite/J2.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include <Math/Sofa/sofa.h>

namespace {
bool Check(bool condition, const char *name)
{
    if(!condition) std::cerr << "FAIL: " << name << '\n';
    return condition;
}

bool Near(double actual, double expected, double tolerance)
{
    return std::isfinite(actual) && std::fabs(actual - expected) <= tolerance;
}

bool CheckNear(double actual, double expected, double tolerance, const char *name)
{
    const bool ok=Near(actual, expected, tolerance);
    if(!ok) std::cerr << "FAIL: " << name << " actual=" << actual << " expected=" << expected
                      << " tolerance=" << tolerance << '\n';
    return ok;
}

bool CheckMatrix(const Math::CMatrix& actual,const Math::CMatrix& expected,const char *name)
{
    bool ok=Check(actual.Row()==expected.Row() && actual.Col()==expected.Col(),name);
    if(actual.Row()==expected.Row() && actual.Col()==expected.Col())
        for(unsigned int i=0;i<actual.Row();++i) for(unsigned int j=0;j<actual.Col();++j)
            ok &= CheckNear(actual(i,j),expected(i,j),1e-12,name);
    return ok;
}

bool EmptySamples(const SatellitePos& samples)
{
    return samples.vJ2000.empty() && samples.vECF.empty() && samples.vLLA.empty() && samples.vTimes.empty();
}

bool MathRegression()
{
    using namespace Math;
    bool ok = true;
    const CVector x(1,0,0), y(0,1,0), z(0,0,1);
    const CVector cross = CVecMat::Cross(x,y);
    ok &= Check(cross.Size()==3 && cross(0)==0 && cross(1)==0 && cross(2)==1, "Math cross product");
    ok &= CheckNear(CVecMat::Dot(x,y),0.0,1e-12,"Math 3D dot product orthogonal");
    ok &= CheckNear(CVecMat::Dot(x,x),1.0,1e-12,"Math 3D dot product unit vector");
    ok &= CheckNear(CVector(2,-3,6).Length(), 7.0, 1e-12, "Math vector length");

    const CMatrix rz = CVecMat::R_z(0.5*3.14159265358979323846);
    const CVector leftRot = rz*x;
    const CVector rightRot = x*rz;
    ok &= Check(leftRot.Size()==3 && Near(leftRot(0),0,1e-12) && Near(leftRot(1),-1,1e-12), "Math matrix-vector rotation");
    ok &= Check(rightRot.Size()==3 && Near(rightRot(0),0,1e-12) && Near(rightRot(1),1,1e-12), "Math vector-matrix rotation");
    const CMatrix product = rz*CVecMat::Transp(rz);
    ok &= Check(CVecMat::Id(3).IsId(), "Math identity matrix recognition");
    CMatrix nonIdentity=product;
    nonIdentity(1,0)=1;
    ok &= Check(!nonIdentity.IsId(), "Math non-identity matrix recognition");
    ok &= Check(product.Row()==3 && product.Col()==3 && Near(product(0,0),1,1e-12) &&
                Near(product(1,1),1,1e-12) && Near(product(2,2),1,1e-12), "Math matrix product and transpose");
    const CQuaternion q(CVector::Z_AXIS, 0.5*3.14159265358979323846);
    const CVector qrot = q*x;
    ok &= Check(qrot.Size()==3 && Near(qrot(0),0,1e-12) && Near(qrot(1),-1,1e-12), "Math quaternion rotation");

    CVector reused(6);
    reused.Resize(0);
    reused.Resize(6);
    reused(0)=11; reused(1)=12; reused(2)=13;
    CVector live(6);
    live(0)=21; live(1)=22; live(2)=23;
    ok &= Check(reused(0)==11 && reused(1)==12 && reused(2)==13 &&
                live(0)==21 && live(1)==22 && live(2)==23,
                "Math resize-zero-reallocate preserves independent vectors");

    CVector batch(6), batchOut(6);
    batch(0)=1; batch(1)=0; batch(2)=0;
    batch(3)=0; batch(4)=1; batch(5)=0;
    ok &= Check(CVecMat::CalReault(rz,batch,batchOut) && batchOut.Size()==6 &&
                Near(batchOut(0),0,1e-12) && Near(batchOut(1),-1,1e-12) &&
                Near(batchOut(3),1,1e-12) && Near(batchOut(4),0,1e-12),
                "Math batched six-dimensional rotation");
    CVector shortBatchOut(3);
    shortBatchOut(0)=99;
    ok &= Check(!CVecMat::CalReault(rz,batch,shortBatchOut) && shortBatchOut.Size()==3 && shortBatchOut(0)==99 &&
                !CVecMat::CalReault(CMatrix::NULL_MATRIX,batch,batchOut),
                "Math CalReault rejects short output and invalid matrix");
    CVector inPlace(batch);
    ok &= Check(CVecMat::CalReault(rz,inPlace,inPlace) &&
                Near(inPlace(0),0,1e-12) && Near(inPlace(1),-1,1e-12) &&
                Near(inPlace(3),1,1e-12) && Near(inPlace(4),0,1e-12),
                "Math in-place batched rotation");

    CMatrix m(2,3);
    m(0,0)=1; m(0,1)=2; m(0,2)=3;
    m(1,0)=4; m(1,1)=5; m(1,2)=6;
    const CVector mv = m*CVector(1,2,3);
    CVector row(2); row(0)=2; row(1)=1;
    const CVector vm = row*m;
    ok &= Check(mv.Size()==2 && mv(0)==14 && mv(1)==32, "Math generic matrix-vector path");
    ok &= Check(vm.Size()==3 && vm(0)==6 && vm(1)==9 && vm(2)==12, "Math generic vector-matrix path");
    CVector invalidColumn(2);
    ok &= Check((m*invalidColumn).IsEmpty(), "Math rejects invalid matrix-vector shape");
    CVector invalidRow(1);
    ok &= Check((invalidRow*m).IsEmpty(), "Math rejects invalid vector-matrix shape");
    CMatrix a(2,2), b(2,2);
    a(0,0)=1; a(0,1)=2; a(1,0)=3; a(1,1)=4;
    b(0,0)=2; b(0,1)=0; b(1,0)=1; b(1,1)=2;
    const CMatrix ab = a*b;
    ok &= Check(ab(0,0)==4 && ab(0,1)==4 && ab(1,0)==10 && ab(1,1)==8, "Math general matrix product");
    ok &= Check((a*CMatrix(3,1)).IsEmpty(), "Math rejects invalid matrix product shape");

    const double roll=0.31,pitch=-0.42,yaw=0.73;
    const CMatrix rx=CVecMat::R_x(roll),ry=CVecMat::R_y(pitch),rzYaw=CVecMat::R_z(yaw);
    const Math::YPRROTATE yprTypes[]={Math::XYZ,Math::XZY,Math::YXZ,Math::YZX,Math::ZXY,Math::ZYX};
    const Math::YPRROTATE yprAliases[]={Math::RPY,Math::RYP,Math::PRY,Math::PYR,Math::YRP,Math::YPR};
    const CMatrix independentYpr[]={rx*ry*rzYaw,rx*rzYaw*ry,ry*rx*rzYaw,
                                    ry*rzYaw*rx,rzYaw*rx*ry,rzYaw*ry*rx};
    for(int i=0;i<6;++i)
    {
        const CMatrix matrix=Math::CYPRAngle::CreateMatrix(roll,pitch,yaw,yprTypes[i]);
        ok &= CheckMatrix(matrix,independentYpr[i],"Math YPR independent axis composition");
        ok &= CheckMatrix(Math::CYPRAngle::CreateMatrix(roll,pitch,yaw,yprAliases[i]),matrix,
                          "Math YPR order alias");
    }
    const Math::EULERROTATE eulerTypes[]={Math::E123,Math::E132,Math::E213,Math::E231,Math::E312,Math::E321};
    const double eulerAngles[][3]={{roll,pitch,yaw},{roll,yaw,pitch},{pitch,roll,yaw},
                                   {pitch,yaw,roll},{yaw,roll,pitch},{yaw,pitch,roll}};
    const CMatrix independentEuler[]={rzYaw*ry*rx,ry*rzYaw*rx,rzYaw*rx*ry,
                                      rx*rzYaw*ry,ry*rx*rzYaw,rx*ry*rzYaw};
    for(int i=0;i<6;++i)
        ok &= CheckMatrix(Math::CEulerAngle::CreateMatrix(eulerAngles[i][0],eulerAngles[i][1],eulerAngles[i][2],eulerTypes[i]),
                          independentEuler[i],
                          "Math Euler independent axis composition");
    ok &= CheckMatrix(Math::CYPRAngle::CreateMatrix(roll,pitch,yaw,Math::RPY),
                      Math::CEulerAngle::CreateMatrix(yaw,pitch,roll,Math::E321),
                      "Math RPY equals E321(yaw,pitch,roll)");
    ok &= CheckNear(Math::zero_to_two_pi(-4*DPI-0.25),D2PI-0.25,1e-12,
                    "Math wraps negative multiple revolutions");

    const double sx[]={0,1,2,4},sy[]={2,4,1,-2};
    ok &= CheckNear(Numerical::Intpol::ItCubicSpline(4,sx,sy,1.5),2.7608695652173911,1e-12,
                    "Math scalar cubic spline nonuniform sample");
    ok &= CheckNear(Numerical::Intpol::ItCubicSpline(4,sx,sy,0),2,1e-12,"Math scalar cubic spline first endpoint");
    ok &= CheckNear(Numerical::Intpol::ItCubicSpline(4,sx,sy,4),-2,1e-12,"Math scalar cubic spline last endpoint");
    std::vector<double> splineX(sx,sx+4);
    std::vector<Math::CVector> splineY(4,Math::CVector(2));
    for(int i=0;i<4;++i) { splineY[i](0)=sy[i]; splineY[i](1)=2*sy[i]+1; }
    const CVector vectorSpline=Numerical::Intpol::ItCubicSpline(splineX,splineY,1.5);
    const CVector vectorSplineFirst=Numerical::Intpol::ItCubicSpline(splineX,splineY,0);
    const CVector vectorSplineLast=Numerical::Intpol::ItCubicSpline(splineX,splineY,4);
    ok &= Check(vectorSpline.Size()==2 && vectorSplineFirst.Size()==2 && vectorSplineLast.Size()==2,
                "Math vector cubic spline output dimensions");
    if(vectorSpline.Size()==2)
    {
        ok &= CheckNear(vectorSpline(0),2.7608695652173911,1e-12,"Math vector cubic spline shares scalar result");
        ok &= CheckNear(vectorSpline(1),6.5217391304347822,1e-12,"Math vector cubic spline second component");
    }
    if(vectorSplineFirst.Size()==2)
    {
        ok &= CheckNear(vectorSplineFirst(0),2,1e-12,"Math vector cubic spline first endpoint");
        ok &= CheckNear(vectorSplineFirst(1),5,1e-12,"Math vector cubic spline first endpoint second component");
    }
    if(vectorSplineLast.Size()==2)
    {
        ok &= CheckNear(vectorSplineLast(0),-2,1e-12,"Math vector cubic spline last endpoint");
        ok &= CheckNear(vectorSplineLast(1),-3,1e-12,"Math vector cubic spline last endpoint second component");
    }
    const std::vector<double> noSplineX;
    const std::vector<Math::CVector> noSplineY;
    const std::vector<double> shortSplineX={0,1,2};
    ok &= Check(Numerical::Intpol::ItCubicSpline(noSplineX,noSplineY,1.5).IsEmpty(),
                "Math vector cubic spline empty input");
    ok &= Check(Numerical::Intpol::ItCubicSpline(shortSplineX,splineY,1.5).IsEmpty(),
                "Math vector cubic spline mismatched sample counts");
    std::vector<Math::CVector> mixedDimensions=splineY;
    mixedDimensions[2].Resize(1);
    ok &= Check(Numerical::Intpol::ItCubicSpline(splineX,mixedDimensions,1.5).IsEmpty(),
                "Math vector cubic spline mismatched component dimensions");
    return ok;
}

bool GisRegression()
{
    bool ok = true;
    double x=0,y=0,z=0;
    ok &= Check(GisMath::LBH2XYZ(0,0,0,x,y,z), "GIS default WGS84 conversion");
    ok &= CheckNear(x,6378137.0,1e-3,"GIS default WGS84 semi-major axis");
    const GisMath::ELLIPSOID types[] = {GisMath::WGS_84,GisMath::GRS_80,GisMath::WGS_72,GisMath::BJ_54,GisMath::CGCS_2000};
    const double axes[] = {6378137.0,6378137.0,6378135.0,6378245.0,6378137.0};
    const double polarAxes[] = {6356752.314245179,6356752.314140356,6356750.520016094,6356863.018773047,6356752.314140356};
    const double halfPi=DPI/2.0;
    for(int i=0;i<5;++i)
    {
        GisMath::InitGis(types[i]);
        ok &= Check(GisMath::LBH2XYZ(0,0,0,x,y,z), "GIS ellipsoid selection conversion");
        ok &= CheckNear(x,axes[i],0.02,"GIS ellipsoid semi-major axis");
        ok &= CheckNear(y,0,1e-6,"GIS equator origin Y");
        ok &= CheckNear(z,0,1e-6,"GIS equator origin Z");
        Math::CVector equatorialGeo(6),equatorialXyz;
        equatorialGeo(0)=0; equatorialGeo(1)=0; equatorialGeo(2)=0;
        equatorialGeo(3)=halfPi; equatorialGeo(4)=0; equatorialGeo(5)=0;
        ok &= Check(GisMath::LBH2XYZ(equatorialGeo,equatorialXyz) && equatorialXyz.Size()==6,
                    "GIS batch equatorial conversion");
        if(equatorialXyz.Size()==6)
        {
            ok &= CheckNear(equatorialXyz(0),axes[i],1e-6,"GIS batch equatorial first point");
            ok &= CheckNear(equatorialXyz(3),0,1e-6,"GIS batch equatorial quarter-turn X");
            ok &= CheckNear(equatorialXyz(4),axes[i],1e-6,"GIS batch equatorial quarter-turn Y");
            ok &= CheckNear(GisMath::CalArcLen(0,0,halfPi,0,GisMath::M),axes[i]*halfPi,1e-6,
                            "GIS equatorial arc uses selected ellipsoid");
        }
        double poleX=0,poleY=0,poleZ=0;
        ok &= Check(GisMath::LBH2XYZ(0,halfPi,0,poleX,poleY,poleZ),"GIS polar conversion");
        ok &= CheckNear(poleX,0,1e-6,"GIS pole X");
        ok &= CheckNear(poleY,0,1e-6,"GIS pole Y");
        ok &= CheckNear(poleZ,polarAxes[i],1e-6,"GIS ellipsoid semi-minor axis");
        const double lon=1.17, lat=-0.63, height=1234.5;
        double xx=0,yy=0,zz=0,ll=0,bb=0,hh=0;
        ok &= Check(GisMath::LBH2XYZ(lon,lat,height,xx,yy,zz), "GIS geodetic forward conversion");
        ok &= Check(GisMath::XYZ2LBH(xx,yy,zz,ll,bb,hh), "GIS geodetic inverse conversion");
        ok &= CheckNear(ll,lon,1e-11,"GIS longitude round trip");
        ok &= CheckNear(bb,lat,1e-11,"GIS latitude round trip");
        ok &= CheckNear(hh,height,1e-4,"GIS height round trip");
        double az1=0,az2=0,distance=0;
        ok &= Check(GisMath::CalBaiserF(lon,lat,lon+0.01,lat-0.005,az1,az2,distance)==0,
                    "GIS geodesic inverse");
        ok &= Check(std::isfinite(distance) && distance>50000 && distance<100000, "GIS geodesic distance range");
        double lon2=0,lat2=0;
        ok &= Check(GisMath::CalBaiser(lon,lat,az1,distance,lon2,lat2)==0, "GIS geodesic direct");
        ok &= CheckNear(lon2,lon+0.01,1e-10,"GIS geodesic longitude round trip");
        ok &= CheckNear(lat2,lat-0.005,1e-10,"GIS geodesic latitude round trip");
    }
    GisMath::InitGis(GisMath::WGS_84);
    ok &= Check(GisMath::LBH2XYZ(0,0,0,x,y,z),"GIS restores WGS84 after ellipsoid loop");
    ok &= CheckNear(x,6378137.0,1e-6,"GIS restored WGS84 semi-major axis");
    ok &= Check(GisMath::LBH2XYZ(0,halfPi,0,x,y,z),"GIS restored WGS84 polar conversion");
    ok &= CheckNear(z,6356752.314245179,1e-6,"GIS restored WGS84 semi-minor axis");
    return ok;
}

bool GisOffsetRegression()
{
    bool ok=true;
    GisMath::InitGis(GisMath::WGS_84);
    const double cases[][9]={
        {0,0,0, 0,0,0, 100,0,0},
        {0.7,-0.4,250, 0.3,-0.2,0.4, 13,-27,9}
    };
    for(const auto& c:cases)
    {
        double lon2=0,lat2=0,height2=0;
        ok &= Check(GisMath::GeoCalEndGeo(c[0],c[1],c[2],c[3],c[4],c[5],c[6],c[7],c[8],lon2,lat2,height2)==0,
                    "GIS attitude offset forward transform");
        double dx=0,dy=0,dz=0;
        ok &= Check(GisMath::CalAzElGeo(c[0],c[1],c[2],lon2,lat2,height2,c[3],c[4],c[5],dx,dy,dz)==0,
                    "GIS attitude offset inverse transform");
        ok &= CheckNear(dx,c[6],1e-7,"GIS offset round trip X");
        ok &= CheckNear(dy,c[7],1e-7,"GIS offset round trip Y");
        ok &= CheckNear(dz,c[8],1e-7,"GIS offset round trip Z");
    }
    return ok;
}

bool J2KeplerRegression()
{
    const double a=7000000,e=0.001,i=0.4,raan=0.7,peri=0.3,mean=1.1;
    const Math::CVector elements(a,e,i,raan,peri,mean);
    Satellite::CJ2 j2(a,e,i,raan,mean,peri);
    Satellite::CKepler kepler(a,e,i,raan,mean,peri);
    const Math::CVector atEpochJ2=j2.CalPV(0);
    const Math::CVector atEpochKepler=kepler.CalPV(0);
    const Math::CVector stateAtEpoch=Satellite::CKepler::State(GM_Earth,elements);
    bool ok=Check(atEpochJ2.Size()==6 && atEpochKepler.Size()==6 && stateAtEpoch.Size()==6,
                  "Satellite J2/Kepler epoch state dimensions");
    if(atEpochJ2.Size()==6 && atEpochKepler.Size()==6 && stateAtEpoch.Size()==6)
        for(int i=0;i<6;++i)
        {
            ok &= CheckNear(atEpochJ2(i),atEpochKepler(i),1e-6,"Satellite J2 and Kepler epoch state");
            ok &= CheckNear(atEpochJ2(i),stateAtEpoch(i),1e-6,"Satellite J2 and static Kepler epoch state");
        }
    const Math::CVector j2Later=j2.CalPV(3600);
    const Math::CVector keplerLater=kepler.CalPV(3600);
    if(j2Later.Size()==6 && keplerLater.Size()==6)
    {
        double positionDifference=0;
        for(int i=0;i<3;++i) positionDifference+=(j2Later(i)-keplerLater(i))*(j2Later(i)-keplerLater(i));
        ok &= Check(std::isfinite(positionDifference) && std::sqrt(positionDifference)>1e-3,
                    "Satellite J2 perturbation differs after epoch");
    }
    else ok &= Check(false,"Satellite J2/Kepler propagated state dimensions");
    return ok;
}

bool KeplerRegression()
{
    bool ok=true;
    const double cases[][6]={
        {7000000,0.0005,0.3,0.4,0.5,0.6},
        {7000000,0.0,0.3,0.4,0.5,0.6},
        {7000000,0.1,0.0,0.4,0.5,0.6},
        {7000000,0.0,0.0,0.0,0.0,0.6}
    };
    const char *names[]={"general","circular","equatorial","circular equatorial"};
    for(int c=0;c<4;++c)
    {
        const Math::CVector elements(cases[c],6);
        const Math::CVector original=Satellite::CKepler::State(GM_Earth,elements);
        const Math::CVector viaElements=Satellite::CKepler::State(
            GM_Earth,Satellite::CKepler::Elements(GM_Earth,original));
        const Math::CVector viaClassical=Satellite::CKepler::State(
            GM_Earth,Satellite::CKepler::ClassicalElements(GM_Earth,original));
        ok &= Check(original.Size()==6 && viaElements.Size()==6 && viaClassical.Size()==6,
                    "Satellite Kepler PV round-trip vector sizes");
        if(original.Size()==6 && viaElements.Size()==6 && viaClassical.Size()==6)
        {
            double elementsPositionError=0,elementsVelocityError=0;
            double classicalPositionError=0,classicalVelocityError=0;
            for(int i=0;i<3;++i)
            {
                elementsPositionError += (viaElements(i)-original(i))*(viaElements(i)-original(i));
                elementsVelocityError += (viaElements(i+3)-original(i+3))*(viaElements(i+3)-original(i+3));
                classicalPositionError += (viaClassical(i)-original(i))*(viaClassical(i)-original(i));
                classicalVelocityError += (viaClassical(i+3)-original(i+3))*(viaClassical(i+3)-original(i+3));
            }
            const std::string suffix=std::string(" Satellite Kepler ")+names[c];
            ok &= CheckNear(std::sqrt(elementsPositionError),0,1e-2,("Elements PV position"+suffix).c_str());
            ok &= CheckNear(std::sqrt(elementsVelocityError),0,1e-5,("Elements PV velocity"+suffix).c_str());
            ok &= CheckNear(std::sqrt(classicalPositionError),0,1e-2,("ClassicalElements PV position"+suffix).c_str());
            ok &= CheckNear(std::sqrt(classicalVelocityError),0,1e-5,("ClassicalElements PV velocity"+suffix).c_str());
        }
    }
    return ok;
}

bool SatelliteRegression()
{
    bool ok = true;
    const Aerospace::CDate j2000(2000,1,1,12,0,0,Aerospace::UTC);
    int year=0,month=0,day=0,hour=0,minute=0; double second=0;
    ok &= Check(j2000.GetDate(year,month,day,hour,minute,second) && year==2000 && month==1 && day==1 && hour==12 && minute==0,
                "Satellite UTC J2000 calendar");
    const Aerospace::CTimeSys time(j2000);
    ok &= CheckNear((time.GetTAI()-j2000.GetMJD())*86400.0,32.0,0.002,"Satellite UTC to TAI offset");
    ok &= CheckNear((time.GetTT()-time.GetTAI())*86400.0,32.184,0.002,"Satellite TAI to TT offset");

    const double mjd=51544.5;
    const Math::CMatrix tod=Aerospace::CCoorSys::J20002TOD(mjd);
    double sofaTod[3][3];
    const Aerospace::CTimeSys j2000Time(mjd);
    iauPnm80(DJM0,j2000Time.GetTT(),sofaTod);
    ok &= Check(tod.Row()==3 && tod.Col()==3,"Satellite J2000-to-TOD matrix shape");
    if(tod.Row()==3 && tod.Col()==3)
        for(unsigned int i=0;i<3;++i) for(unsigned int j=0;j<3;++j)
            ok &= CheckNear(tod(i,j),sofaTod[i][j],1e-12,"Satellite J2000-to-TOD SOFA PNM80");
    // Captured from the existing Lib/Satellited.dll + Mathd.dll public API at UTC MJD 51544.5.
    const double temeRef[3][3]={
        {0.99999999963956554,9.3133299120846816e-09,2.6849001067771058e-05},
        {-1.0064917149694248e-08,0.99999999960819264,2.7993117350774451e-05},
        {-2.6849000796542292e-05,-2.7993117610924934e-05,0.99999999924775818}
    };
    const Math::CMatrix teme=Aerospace::CCoorSys::J20002TEME(mjd);
    ok &= Check(teme.Row()==3 && teme.Col()==3,"Satellite J2000-to-TEME matrix shape");
    if(teme.Row()==3 && teme.Col()==3)
        for(unsigned int i=0;i<3;++i) for(unsigned int j=0;j<3;++j)
            ok &= CheckNear(teme(i,j),temeRef[i][j],1e-13,"Satellite J2000-to-TEME fixed legacy reference");
    Math::CVector coords(6),temeCoords,j2000RoundTrip;
    coords(0)=7000000; coords(1)=-1200000; coords(2)=2500000;
    coords(3)=1200; coords(4)=7100; coords(5)=-850;
    ok &= Check(Aerospace::CCoorSys::J20002TEME(mjd,coords,temeCoords) &&
                Aerospace::CCoorSys::TEME2J2000(mjd,temeCoords,j2000RoundTrip) &&
                temeCoords.Size()==6 && j2000RoundTrip.Size()==6,
                "Satellite six-component J2000/TEME conversion");
    if(j2000RoundTrip.Size()==6)
        for(int i=0;i<6;++i) ok &= CheckNear(j2000RoundTrip(i),coords(i),1e-7,"Satellite six-component coordinate round trip");

    const std::string near1="1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753";
    const std::string near2="2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667";
    const std::string deep1="1 04632U 70093B   04031.91070959 -.00000084  00000-0  10000-3 0  9955";
    const std::string deep2="2 04632  11.4628 273.1101 1450506 207.6000 143.9350  1.20231981 44145";
    Satellite::CSGP4 near(near1,near2);
    Satellite::CSGP4 deep(deep1,deep2);
    ok &= Check(bool(near) && bool(deep), "Satellite reference TLE validity");
    const Math::CVector pvNear=near.CalPV(near.GetTLEEpoch());
    const Math::CVector pvDeep=deep.CalPV(deep.GetTLEEpoch());
    const double nearRef[]={7022465.29266,-1400082.96755,39.95155,1893.841015,6405.893759,4534.807250};
    const double deepRef[]={2334114.50085,-41920440.35349,-38.67437,2826.321032,-65.091664,570.936053};
    const auto checkPv=[&ok](const Math::CVector& actual,const double expected[6],const char *name)
    {
        ok &= Check(actual.Size()==6,name);
        if(actual.Size()==6) for(int i=0;i<6;++i) ok &= CheckNear(actual(i),expected[i],i<3?0.02:2e-5,name);
    };
    checkPv(pvNear,nearRef,"Satellite near-earth SGP4 reference");
    checkPv(pvDeep,deepRef,"Satellite deep-space SGP4 reference");
    const Math::CVector pvNearLater=near.CalPV(near.GetTLEEpoch()+21600.0/86400.0);
    const Math::CVector pvDeepEarlier=deep.CalPV(deep.GetTLEEpoch()-311040.0/86400.0);
    const double nearLaterRef[]={-7154031.20202,-3783176.82504,-3536194.12294,4741.887409,-4151.817765,-2093.935425};
    // References: CelesTrak 6ffa459 datalib/SGP4-VER.TLE and software/cpp/TestSGP4/TestSGP4/{00005,04632}.e.
    const double deepEarlierRef[]={-29020025.87128,13819844.19063,-5713336.79183,-1768.068390,-3235.371192,-395.206135};
    checkPv(pvNearLater,nearLaterRef,"Satellite near-earth offset reference");
    checkPv(pvDeepEarlier,deepEarlierRef,"Satellite deep-space offset reference");
    ok &= Check(!near.SetTLE("invalid", "invalid") && !bool(near), "Satellite rejects invalid TLE");
    ok &= Check(near.SetTLE(near1,near2) && bool(near) && near.CalPV(near.GetTLEEpoch()).Size()==6,
                "Satellite restores valid TLE after rejection");
    const auto rejectAndRestore=[&near,&near1,&near2](const std::string& line1,const std::string& line2,const char *name)
    {
        const bool rejected=!near.SetTLE(line1,line2) && !bool(near) && near.CalPV(51544.5).IsEmpty();
        const bool restored=near.SetTLE(near1,near2) && bool(near) && near.CalPV(near.GetTLEEpoch()).Size()==6;
        return Check(rejected,name) && Check(restored,"Satellite restores TLE after rejected input");
    };
    std::string mismatchedCatalog=near2;
    mismatchedCatalog.replace(2,5,"04632");
    ok &= rejectAndRestore(near1,mismatchedCatalog,"Satellite rejects mismatched catalog numbers");
    std::string invalidEpoch=near1;
    invalidEpoch.replace(18,14,"00000.00000000");
    ok &= rejectAndRestore(invalidEpoch,near2,"Satellite rejects invalid TLE epoch");
    std::string xpLine=near1;
    xpLine[62]='4';
    ok &= rejectAndRestore(xpLine,near2,"Satellite rejects SGP4-XP TLE");

    const BJTime start(2000,6,28,2,50,0,0);
    Kepler orbit{};
    orbit.stEpoch=start;
    orbit.dA=7000000; orbit.dE=0.001; orbit.dI=0.4;
    orbit.dRAAN=0.7; orbit.dW=0.3; orbit.dMA=1.1;
    const Aerospace::CDate startDate(start.nYear,start.uMonth,start.uDay,start.uHour,start.uMinute,start.uSecond,Aerospace::BJ);
    const BJTime ends[]={BJTime(2000,6,28,2,52,0,0),BJTime(2000,6,28,2,52,30,0)};
    const unsigned int expectedCounts[]={3,4};
    const char *intervalNames[]={"integral","non-integral"};
    for(int interval=0;interval<2;++interval)
    {
        const BJTime& end=ends[interval];
        const Aerospace::CDate endDate(end.nYear,end.uMonth,end.uDay,end.uHour,end.uMinute,end.uSecond,Aerospace::BJ);
        SatellitePos twoBody,sgp4;
        ok &= Check(TwoBody(start,end,60,orbit,twoBody),"Satellite TwoBody sample interval");
        ok &= Check(SGP4(start,end,60000,near1,near2,sgp4),"Satellite SGP4 sample interval");
        ok &= Check(twoBody.uStepMs==60000 && sgp4.uStepMs==60000,"SatellitePos step stored in milliseconds");
        ok &= Check(twoBody.vTimes.size()==expectedCounts[interval] && sgp4.vTimes.size()==expectedCounts[interval],
                    intervalNames[interval]);
        if(twoBody.vTimes.size()==expectedCounts[interval] && sgp4.vTimes.size()==expectedCounts[interval])
        {
            ok &= CheckNear((twoBody.vTimes.front()-startDate.GetMJD())*86400.0,0,1e-3,"TwoBody first timestamp");
            ok &= CheckNear((sgp4.vTimes.front()-startDate.GetMJD())*86400.0,0,1e-3,"SGP4 first timestamp");
            ok &= CheckNear((twoBody.vTimes.back()-endDate.GetMJD())*86400.0,0,1e-3,"TwoBody endpoint timestamp");
            ok &= CheckNear((sgp4.vTimes.back()-endDate.GetMJD())*86400.0,0,1e-3,"SGP4 endpoint timestamp");
            for(unsigned int i=0;i<expectedCounts[interval];++i)
                ok &= CheckNear((twoBody.vTimes[i]-sgp4.vTimes[i])*86400.0,0,1e-3,"TwoBody/SGP4 matching timestamps");
        }
    }
    SatellitePos reusedTwoBody,reusedSgp4;
    const BJTime oneMinute(2000,6,28,2,51,0,0);
    const bool seededTwoBody=TwoBody(start,oneMinute,60,orbit,reusedTwoBody);
    const bool seededSgp4=SGP4(start,oneMinute,60000,near1,near2,reusedSgp4);
    ok &= Check(seededTwoBody && seededSgp4,"Satellite track failure-reuse setup");
    ok &= Check(!TwoBody(start,oneMinute,0,orbit,reusedTwoBody) && EmptySamples(reusedTwoBody),
                "Satellite TwoBody zero step clears reused samples");
    ok &= Check(!SGP4(start,oneMinute,0,near1,near2,reusedSgp4) && EmptySamples(reusedSgp4),
                "Satellite SGP4 zero step clears reused samples");
    const unsigned int overflowSeconds=(std::numeric_limits<unsigned int>::max)()/1000+1;
    ok &= Check(!TwoBody(start,oneMinute,overflowSeconds,orbit,reusedTwoBody) && EmptySamples(reusedTwoBody),
                "Satellite TwoBody seconds-to-milliseconds overflow clears reused samples");
    SatellitePos instantTwoBody,instantSgp4;
    ok &= Check(TwoBody(start,start,60,orbit,instantTwoBody) && instantTwoBody.vTimes.size()==1,
                "Satellite TwoBody same start and end");
    ok &= Check(SGP4(start,start,60000,near1,near2,instantSgp4) && instantSgp4.vTimes.size()==1,
                "Satellite SGP4 same start and end");

    Satellite_Element tleSeed{};
    tleSeed.elemType=SAT_TLE;
    tleSeed.stTLE.sLine1=near1; tleSeed.stTLE.sLine2=near2;
    const std::vector<Satellite_Element> constellation=CreateConstellatoryBase(tleSeed,2,1,0.2,0.6);
    ok &= Check(constellation.size()==2,"Satellite TLE constellation count");
    for(const Satellite_Element& one:constellation)
    {
        const bool paired=one.stTLE.sLine1.size()>=7 && one.stTLE.sLine2.size()>=7 &&
                          one.stTLE.sLine1[0]=='1' && one.stTLE.sLine2[0]=='2' &&
                          one.stTLE.sLine1.substr(2,5)==one.stTLE.sLine2.substr(2,5);
        const Satellite::CSGP4 reparsed(one.stTLE.sLine1,one.stTLE.sLine2);
        ok &= Check(paired && bool(reparsed),"Satellite constellation TLE line pairing and reparsing");
    }

    Satellite_Element origins[3]{};
    origins[0]=tleSeed;
    origins[1].elemType=SAT_TWOBODY;
    origins[1].stKepler=orbit;
    origins[2].elemType=SAT_PV;
    origins[2].stSatPV.stEpoch=start;
    const Math::CVector pvState=Satellite::CKepler::State(GM_Earth,
        Math::CVector(orbit.dA,orbit.dE,orbit.dI,orbit.dRAAN,orbit.dW,orbit.dMA));
    origins[2].stSatPV.stPV.stP={pvState(0),pvState(1),pvState(2)};
    origins[2].stSatPV.stPV.stV={pvState(3),pvState(4),pvState(5)};
    for(const Satellite_Element& origin:origins)
    {
        const Kepler inserted=InsertOribit(origin,0.2,start);
        const std::vector<Kepler> derivatives=CallDeribs(1,start,origin,1000);
        ok &= Check(std::isfinite(inserted.dA) && inserted.dA>0 && derivatives.size()==1 &&
                    std::isfinite(derivatives[0].dA) && derivatives[0].dA>0,
                    "Satellite insert orbit and derived orbit for TLE/Kepler/PV");
    }
    Satellite_Element badTle=tleSeed;
    badTle.stTLE.sLine1="bad";
    const Kepler invalidInserted=InsertOribit(badTle,0.2,start);
    ok &= Check(invalidInserted.dA==0 && CallDeribs(1,start,badTle,1000).empty(),
                "Satellite invalid TLE orbit helpers fail safely");

    const Pos clearA={7000000,0,0},clearB={6800000,0,0},blockedB={-7000000,0,0};
    ok &= Check(!InsertEllipseEarth(clearA,clearB) && InsertEllipseEarth(clearA,blockedB),
                "Satellite ellipsoid occultation visible and blocked cases");
    PV observer{},visibleTarget{},blockedTarget{};
    observer.stP=clearA; observer.stV={0,7500,0};
    visibleTarget.stP=clearB;
    blockedTarget.stP=blockedB;
    ok &= Check(IsVisible(observer,visibleTarget,5*DD2R) && !IsVisible(observer,blockedTarget,45*DD2R),
                "Satellite IsVisible unobstructed and Earth-blocked cases");

    std::vector<Satellite_Element> mixed={tleSeed,origins[1]};
    const Pos southPole={0,-90,0};
    ok &= Check(CalPDOP({},start,oneMinute,60,southPole).empty(),"Satellite CalPDOP empty input");
    ok &= Check(CalPDOP(mixed,start,oneMinute,0,southPole).empty(),"Satellite CalPDOP zero step");
    ok &= Check(CalPDOP(mixed,start,oneMinute,(std::numeric_limits<double>::max)(),southPole).empty(),
                "Satellite CalPDOP rejects step overflow");
    const std::vector<double> pdop=CalPDOP(mixed,start,oneMinute,60,southPole);
    ok &= Check(pdop.size()==2,"Satellite CalPDOP mixed TLE and TwoBody samples");
    for(double value:pdop) ok &= CheckNear(value,0,1e-12,"Satellite CalPDOP below-horizon mixed constellation");

    const BJTime visibleStart(2000,6,28,2,45,0,0),visibleEnd(2000,6,28,2,55,0,0);
    Satellite_Element visibleTle=tleSeed;
    const Pos station={148.985919040746,-0.720995642613,0};
    const Pos zeroAttitude={0,0,0};
    const double expectedDuration[][2]={{39.99085,40.02063},{134.50875,134.61436},{3.94547,3.94817}};
    const double angles[]={10*DD2R,30*DD2R,1*DD2R};
    const double durationTolerance=0.01;
    const ShapeType shapes[]={eEllipse,eRectangle};
    for(int angleIndex=0;angleIndex<3;++angleIndex)
        for(int shapeIndex=0;shapeIndex<2;++shapeIndex)
        {
            const ShapeType shape=shapes[shapeIndex];
            const std::vector<Period> periods=VisiblePeriod(visibleStart,visibleEnd,visibleTle,station,
                                                             Rota_PRY,zeroAttitude,angles[angleIndex],
                                                             angles[angleIndex],shape);
            ok &= Check(periods.size()==1,"Satellite visibility periods are deduplicated");
            if(periods.size()==1)
            {
                ok &= CheckNear(periods[0].dDurationTime,expectedDuration[angleIndex][shapeIndex],durationTolerance,
                                "Satellite visibility period duration");
                const std::vector<Pos>& footprint=periods[0].vLLa;
                bool hasFootprint=footprint.size()==4;
                double minLon=180,maxLon=-180,minLat=90,maxLat=-90;
                for(const Pos& point:footprint)
                {
                    hasFootprint &= std::isfinite(point.dX) && std::isfinite(point.dY) &&
                                    point.dX>=-180 && point.dX<=180 && point.dY>=-90 && point.dY<=90;
                    minLon=std::min(minLon,point.dX); maxLon=std::max(maxLon,point.dX);
                    minLat=std::min(minLat,point.dY); maxLat=std::max(maxLat,point.dY);
                }
                ok &= Check(hasFootprint && (maxLon-minLon>1e-3 || maxLat-minLat>1e-3),
                            "Satellite visibility footprint is populated");
            }
        }
    const BJTime clipStart(2000,6,28,2,49,59,0),clipEnd(2000,6,28,2,50,1,0);
    const std::vector<Period> clipped=VisiblePeriod(clipStart,clipEnd,visibleTle,station,Rota_PRY,
                                                     zeroAttitude,10*DD2R,10*DD2R,eEllipse);
    ok &= Check(clipped.size()==1,"Satellite clipped visibility interval retained");
    if(clipped.size()==1)
        ok &= CheckNear(clipped[0].dDurationTime,2.0,0.01,"Satellite visibility clipped to requested endpoints");
    return ok;
}

bool DataRegression(const std::string& root)
{
    if(root.empty())
    {
        const Aerospace::CDate utc(51544.0,Aerospace::UTC);
        const Aerospace::CTimeSys time(utc);
        const bool utcFallback=CheckNear((time.GetUT1()-utc.GetMJD())*86400.0,0,1e-6,
                                         "Satellite UT1 falls back to UTC without IERS data");
        std::cout << "SKIP: IERS/JPL and NRLMSISE data-dependent checks (no data root supplied)\n";
        return utcFallback;
    }
    std::string error;
    if(!InitSatelliteToolKit(root,error)) return Check(false, error.c_str());
    const Aerospace::CDate utc51544(51544.0,Aerospace::UTC);
    const Aerospace::CTimeSys time51544(utc51544);
    Aerospace::BulletinB bulletin;
    const bool bulletinFound=Aerospace::CIRESInfo::GetInstance()->GetBulletinB(utc51544.GetMJD(),bulletin);
    bool ok=Check(bulletinFound,"Satellite IERS BulletinB lookup");
    if(bulletinFound)
    {
        ok &= CheckNear(bulletin.dUT1_UTC,0.355499,1e-6,"Satellite IERS known UT1-UTC value");
        ok &= CheckNear((time51544.GetUT1()-utc51544.GetMJD())*86400.0,bulletin.dUT1_UTC,1e-6,
                        "Satellite GetUT1 matches BulletinB");
    }
    const Aerospace::CTimeSys outOfRange(1.0);
    ok &= CheckNear(outOfRange.GetUT1(),1.0,1e-12,"Satellite UT1 falls back to UTC outside IERS range");
    const Aerospace::CTimeSys time(Aerospace::CDate(60000.0,Aerospace::UTC));
    const Math::CVector sun=Aerospace::CJPLEphemeris::GetInstance()->GetSunPos(time.GetTT());
    const Math::CVector moon=Aerospace::CJPLEphemeris::GetInstance()->GetMoonPos(time.GetTT());
    ok &= Check(sun.Size()==3 && moon.Size()==3,"Satellite JPL positions available");
    if(sun.Size()==3) ok &= Check(Math::CVecMat::Norm(sun)>1.4e11 && Math::CVecMat::Norm(sun)<1.6e11,"Satellite Sun distance magnitude");
    if(moon.Size()==3) ok &= Check(Math::CVecMat::Norm(moon)>3.0e8 && Math::CVecMat::Norm(moon)<4.5e8,"Satellite Moon distance magnitude");
    const double density=Physical::CAtmosphere::GetDensity(60000.0,Math::CVector(6778137,0,0),sun,NRLMSISE2000);
    ok &= Check(std::isfinite(density) && density>0 && density<1e-5,"Satellite NRLMSISE density");
    const Math::CMatrix j2000ToEcf=Aerospace::CCoorSys::J20002ECF(51544.5);
    const Math::CMatrix temeToEcf=Aerospace::CCoorSys::TEME2ECF(51544.5);
    const Math::CMatrix j2000ToTeme=Aerospace::CCoorSys::J20002TEME(51544.5);
    const Math::CMatrix composed=temeToEcf*j2000ToTeme;
    ok &= Check(j2000ToEcf.Row()==3 && composed.Row()==3,"Satellite IERS frame composition matrix shapes");
    if(j2000ToEcf.Row()==3 && composed.Row()==3)
        for(unsigned int i=0;i<3;++i) for(unsigned int j=0;j<3;++j)
            ok &= CheckNear(composed(i,j),j2000ToEcf(i,j),1e-12,"Satellite J2000-to-ECF shared UT1/polar-motion path");
    CloseSatelliteToolKit();
    error.clear();
    const bool reopened=InitSatelliteToolKit(root,error);
    ok &= Check(reopened,"Satellite data reopen");
    CloseSatelliteToolKit();
    return ok;
}
}

int RunRegressionTests(const std::string& dataRoot)
{
    bool ok=MathRegression();
    ok=GisRegression() && ok;
    ok=GisOffsetRegression() && ok;
    ok=KeplerRegression() && ok;
    ok=J2KeplerRegression() && ok;
    ok=SatelliteRegression() && ok;
    ok=DataRegression(dataRoot) && ok;
    if(ok) std::cout << "PASS: TestSTK regression\n";
    return ok ? 0 : 1;
}
