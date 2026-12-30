#include <cmath>
#include <algorithm>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <thread>
#include <atomic>
#include <cstdlib>

#include <VersionMathCommon.h>
#include <Math/Quaternion.h>
#include <Math/VecMat.h>
#include <Math/YPRAngle.h>
#include <Math/EulerAngle.h>
#include <Math/Intpol.h>
#include <Math/MathCommonAlgorithm.h>
#include <Math/MemPool.h>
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

std::vector<Satellite_Element> CreatePdopMEOConstellation(const BJTime& epoch);
std::vector<Satellite_Element> CreatePdopMixedConstellation(const BJTime& epoch);
std::vector<Period> SampleTleVisibility(ShapeType shape,double halfAngle);

namespace {
const std::string nearLine1="1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753";
const std::string nearLine2="2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667";
const Pos passStation={148.985919040746,-0.720995642613,0};
const BJTime passStart(2000,6,28,2,45,0,0),passEnd(2000,6,28,2,55,0,0);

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

Math::CVector KeplerState(const Kepler& elements)
{
    return Satellite::CKepler::State(GM_Earth,Math::CVector(elements.dA,elements.dE,elements.dI,
                                                         elements.dRAAN,elements.dW,elements.dMA));
}

double CalendarMjd(const BJTime& time,Aerospace::DATE_TYPE type)
{
    return Aerospace::CDate(time.nYear,time.uMonth,time.uDay,time.uHour,time.uMinute,
                            time.uSecond+time.uMSecond/1000.0,type).GetMJD();
}

double BeijingMjd(const BJTime& time)
{
    return CalendarMjd(time,Aerospace::BJ);
}

double UtcMjd(const BJTime& time)
{
    return CalendarMjd(time,Aerospace::UTC);
}

BJTime BeijingCalendar(double utcMjd)
{
    Aerospace::CDate date(utcMjd,Aerospace::BJ);
    int year,month,day,hour,minute;
    double second;
    date.GetDate(year,month,day,hour,minute,second);
    const int milliseconds=static_cast<int>(std::llround(second*1000.0));
    return BJTime(year,month,day,hour,minute,milliseconds/1000,milliseconds%1000);
}

bool CheckPeriod(const Period& period,double base,double start,double end,const char *name)
{
    bool ok=CheckNear((BeijingMjd(period.stStart)-base)*86400.0,start,0.003,name);
    ok &= CheckNear((BeijingMjd(period.stEnd)-base)*86400.0,end,0.003,name);
    ok &= CheckNear(period.dDurationTime,end-start,0.003,name);
    return ok;
}

bool CheckSinglePeriod(const std::vector<Period>& periods,double base,double start,double end,const char *name)
{
    bool ok=Check(periods.size()==1,name);
    if(periods.size()==1) ok &= CheckPeriod(periods[0],base,start,end,name);
    return ok;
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
    // Seed every cache through a valid matrix before mutating it. In particular,
    // do not read a fresh copy constructor's cache on the legacy implementation.
    CQuaternion edited(CVecMat::Id(3));
    ok &= CheckMatrix(edited.GetMatrix(),CVecMat::Id(3),"Math quaternion identity cache fixture");
    edited.SetZ(1); edited.SetS(1);
    const CVector raw=edited*x;
    ok &= Check(raw.Size()==3 && Near(raw(0),-1,1e-12) && Near(raw(1),-2,1e-12) && Near(raw(2),0,1e-12),
                "Math nonunit quaternion vector product retains raw coefficients");
    ok &= CheckMatrix(edited.GetMatrix(),rz,"Math quaternion setters invalidate cached normalized matrix");
    edited=CVecMat::Id(3);
    edited.SetZ(1); edited.SetS(1);
    CVector translated(3); translated=99;
    ok &= Check(edited.Translate(x,translated) && translated.Size()==3 &&
                Near(translated(0),0,1e-12) && Near(translated(1),-1,1e-12) && Near(translated(2),0,1e-12),
                "Math quaternion Translate normalizes after setters");
    edited=CVecMat::Id(3);
    ok &= Check(edited.Translate(x,translated),"Math quaternion Translate seeds addition cache");
    edited+=CQuaternion(CVector::Z_AXIS,DPI);
    ok &= CheckMatrix(edited.GetMatrix(),rz,"Math quaternion addition invalidates cached matrix");
    edited=CVecMat::R_z(DPI);
    ok &= Check(edited.Translate(x,translated),"Math quaternion Translate seeds subtraction cache");
    edited-=CQuaternion(CVecMat::Id(3));
    ok &= CheckMatrix(edited.GetMatrix(),CVecMat::R_z(-DPI/2),"Math quaternion subtraction invalidates cached matrix");
    const CQuaternion copied(edited);
    const CVector copiedRaw=copied*x;
    ok &= Check(copiedRaw.Size()==3 && Near(copiedRaw(0),0,1e-12) && Near(copiedRaw(1),1,1e-12),
                "Math quaternion copy preserves rotation coefficients");
    CQuaternion assigned(CVecMat::Id(3));
    assigned=copied;
    ok &= CheckMatrix(assigned.GetMatrix(),CVecMat::R_z(-DPI/2),"Math quaternion assignment refreshes destination cache");
    ok &= Check(!assigned.Rebuild(CMatrix(2,2)),"Math quaternion rejects invalid rebuild matrix");
    ok &= CheckMatrix(assigned.GetMatrix(),CVecMat::Id(3),"Math quaternion failed matrix rebuild restores identity cache");
    assigned=rz;
    ok &= Check(!assigned.Rebuild(CVector(2),0.7),"Math quaternion rejects short rebuild axis");
    ok &= Check(assigned.Translate(x,translated) && translated.Size()==3 &&
                Near(translated(0),1,1e-12) && Near(translated(1),0,1e-12) && Near(translated(2),0,1e-12),
                "Math quaternion failed axis rebuild restores identity transform");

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

    const double flat[]={1,2,3,4,5,6};
    const double padded[3][3]={{1,2,99},{3,4,98},{5,6,97}};
    const CMatrix flatMatrix(flat,3,2), paddedMatrix(padded,3,2);
    const CMatrix nullFlat(static_cast<const double*>(nullptr),3,2);
    const CMatrix nullPadded(static_cast<const double (*)[3]>(nullptr),3,2);
    const bool sourceShapes=flatMatrix.Row()==3 && flatMatrix.Col()==2 && paddedMatrix.Row()==3 && paddedMatrix.Col()==2;
    ok &= Check(sourceShapes,"Math matrix source constructor dimensions");
    if(sourceShapes) for(unsigned int row=0;row<3;++row) for(unsigned int col=0;col<2;++col)
    {
        ok &= Check(flatMatrix(row,col)==flat[row*2+col] && paddedMatrix(row,col)==padded[row][col],
                    "Math flat and padded matrix source stride");
    }
    ok &= Check(nullFlat.IsEmpty() && nullPadded.IsEmpty(),"Math null matrix sources remain empty");
    ok &= Check(CMatrix(padded,1,4).IsEmpty(),"Math rejects padded matrix columns exceeding source row width");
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
    const CVector addedRow(7,8,9);
    CVector addedCol(2); addedCol(0)=10; addedCol(1)=11;
    const double rowAfter[]={1,2,3,4,5,6,7,8,9},rowBefore[]={7,8,9,1,2,3,4,5,6};
    const double colAfter[]={1,2,3,10,4,5,6,11},colBefore[]={10,1,2,3,11,4,5,6};
    ok &= CheckMatrix(m & addedRow,CMatrix(rowAfter,3,3),"Math append row to rectangular matrix");
    ok &= CheckMatrix(addedRow & m,CMatrix(rowBefore,3,3),"Math prepend row to rectangular matrix");
    ok &= CheckMatrix(m | addedCol,CMatrix(colAfter,2,4),"Math append column to rectangular matrix");
    ok &= CheckMatrix(addedCol | m,CMatrix(colBefore,2,4),"Math prepend column to rectangular matrix");
    const double bottom[]={7,8,9,10,11,12},vertical[]={1,2,3,4,5,6,7,8,9,10,11,12};
    const double side[]={7,8,9,10},horizontal[]={1,2,3,7,8,4,5,6,9,10};
    ok &= CheckMatrix(m & CMatrix(bottom,2,3),CMatrix(vertical,4,3),"Math concatenate matrix rows with offset");
    ok &= CheckMatrix(m | CMatrix(side,2,2),CMatrix(horizontal,2,5),"Math concatenate matrix columns with offset");
    const CVector joins[]={addedCol & 12.0,9.0 & addedCol,addedCol & addedRow,
                           CVector() & addedRow,addedRow & CVector(),CVector() & CVector()};
    const double joinValues[][5]={{10,11,12},{9,10,11},{10,11,7,8,9},{7,8,9},{7,8,9},{0}};
    const unsigned int joinSizes[]={3,3,5,3,3,0};
    for(int n=0;n<6;++n)
    {
        ok &= Check(joins[n].Size()==joinSizes[n],"Math vector concatenation size including empty operands");
        if(joins[n].Size()==joinSizes[n]) for(unsigned int j=0;j<joinSizes[n];++j)
            ok &= CheckNear(joins[n](j),joinValues[n][j],0,"Math vector concatenation order");
    }
    const CVector emptyAppend=CVector() & 12.0,emptyPrepend=12.0 & CVector();
    ok &= Check(emptyAppend.Size()==1 && emptyPrepend.Size()==1 &&
                emptyAppend(0)==12 && emptyPrepend(0)==12 &&
                (CMatrix() & CMatrix()).IsEmpty() && (CMatrix() | CMatrix()).IsEmpty(),
                "Math concatenation of empty operands");
    ok &= Check((m & addedCol).IsEmpty() && (addedCol & m).IsEmpty() &&
                (m | addedRow).IsEmpty() && (addedRow | m).IsEmpty() &&
                (m & CMatrix(1,2)).IsEmpty() && (m | CMatrix(3,1)).IsEmpty(),
                "Math concatenation rejects incompatible shapes");
    CMatrix a(2,2), b(2,2);
    a(0,0)=1; a(0,1)=2; a(1,0)=3; a(1,1)=4;
    b(0,0)=2; b(0,1)=0; b(1,0)=1; b(1,1)=2;
    const CMatrix ab = a*b;
    ok &= Check(ab(0,0)==4 && ab(0,1)==4 && ab(1,0)==10 && ab(1,1)==8, "Math general matrix product");
    ok &= Check((a*CMatrix(3,1)).IsEmpty(), "Math rejects invalid matrix product shape");
    for(unsigned int dimension:{3u,4u,5u})
    {
        CMatrix original(dimension,dimension);
        for(unsigned int row=0;row<dimension;++row) for(unsigned int col=0;col<dimension;++col)
            original(row,col)=((row+1)%dimension==col ? 10.0+row : 0.25*(row+col+1));
        CVector expected(dimension);
        for(unsigned int axis=0;axis<dimension;++axis) expected(axis)=axis%2 ? -2.0-axis : 1.0+axis;
        CVector rhs=original*expected,indices(dimension);
        CMatrix factor(original);
        const bool decomposed=Math::LU_Decomp(factor,indices);
        ok &= Check(decomposed,"Math LU small-stack and larger-workspace pivoted decomposition");
        if(decomposed)
        {
            Math::LU_BackSub(factor,indices,rhs);
            const CVector residual=original*rhs-original*expected;
            ok &= CheckNear(residual.Length(),0,1e-10,"Math pivoted LU solve independent residual");
            bool exchanged=false;
            for(unsigned int axis=0;axis<dimension;++axis) exchanged |= indices(axis)!=axis;
            ok &= Check(exchanged,"Math LU fixture exercises row pivot exchange");
        }
        CMatrix zeroRow(original);
        for(unsigned int col=0;col<dimension;++col) zeroRow(1,col)=0;
        ok &= Check(!Math::LU_Decomp(zeroRow,indices),"Math LU rejects zero row");
    }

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
    const Math::EULERROTATE repeatedTypes[]={Math::E121,Math::E131,Math::E212,Math::E232,Math::E313,Math::E323};
    const CMatrix repeatedExpected[]={CVecMat::R_x(yaw)*ry*rx,CVecMat::R_x(yaw)*CVecMat::R_z(pitch)*rx,
        CVecMat::R_y(yaw)*CVecMat::R_x(pitch)*CVecMat::R_y(roll),CVecMat::R_y(yaw)*CVecMat::R_z(pitch)*CVecMat::R_y(roll),
        rzYaw*CVecMat::R_x(pitch)*CVecMat::R_z(roll),rzYaw*ry*CVecMat::R_z(roll)};
    for(int order=0;order<6;++order)
        ok &= CheckMatrix(Math::CEulerAngle::CreateMatrix(roll,pitch,yaw,repeatedTypes[order]),repeatedExpected[order],
                          "Math repeated-axis Euler independent composition");
    ok &= CheckMatrix(Math::CEulerAngle::CreateMatrix(roll,pitch,yaw,static_cast<Math::EULERROTATE>(12)),
                      CVecMat::Id(3),"Math invalid Euler order returns identity");
    const double polynomialX[]={-3,-1,0,2,4},polynomialY[]={16,4,1,1,9}; // (x-1)^2
    for(int count:{0,-1})
    {
        ok &= CheckNear(Numerical::Intpol::ItNeville(count,polynomialX,polynomialY,-0.5),0,0,"Math Neville rejects nonpositive count");
        ok &= CheckNear(Numerical::Intpol::ItNewton(count,polynomialX,polynomialY,-0.5),0,0,"Math Newton rejects nonpositive count");
    }
    ok &= Check(Numerical::Intpol::ItNeville(3,nullptr,polynomialY,0)==0 &&
                Numerical::Intpol::ItNeville(3,polynomialX,nullptr,0)==0 &&
                Numerical::Intpol::ItNewton(3,nullptr,polynomialY,0)==0 &&
                Numerical::Intpol::ItNewton(3,polynomialX,nullptr,0)==0,
                "Math polynomial interpolation rejects null input arrays");
    for(int count:{1,3,5})
    {
        const double expected=count==1 ? 16 : 2.25;
        ok &= CheckNear(Numerical::Intpol::ItNeville(count,polynomialX,polynomialY,-0.5),expected,1e-12,
                        "Math Neville constant and quadratic interpolation with negative nodes");
        ok &= CheckNear(Numerical::Intpol::ItNewton(count,polynomialX,polynomialY,-0.5),expected,1e-12,
                        "Math Newton constant and quadratic interpolation with negative nodes");
    }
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
    std::atomic<bool> poolOk(true);
    std::vector<std::thread> poolWorkers;
    for(int worker=0;worker<8;++worker)
        poolWorkers.push_back(std::thread([&,worker]() {
            for(int pass=0;pass<100;++pass)
            {
                Math::CVector values(32);
                for(int i=0;i<32;++i) values(i)=worker*1000+pass*32+i;
                for(int i=0;i<32;++i)
                    if(values(i)!=worker*1000+pass*32+i) poolOk.store(false);
            }
        }));
    for(size_t worker=0;worker<poolWorkers.size();++worker) poolWorkers[worker].join();
    ok &= Check(poolOk.load(),"Math memory pool concurrent allocate write and release");
    {
        Math::CVector held(4);
        held(0)=17.0; held(1)=23.0; held(2)=31.0; held(3)=47.0;
        CMemPool::GetInstance()->Release();
        ok &= Check(held(0)==17.0 && held(1)==23.0 && held(2)==31.0 && held(3)==47.0,
                    "Math memory pool release defers while allocation remains active");
        Math::CVector afterRelease(1);
        afterRelease(0)=59.0;
        ok &= Check(afterRelease(0)==59.0,"Math memory pool allocation recovers after deferred release");
    }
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
        Math::CVector axesBatch;
        ok &= Check(GisMath::LBH2XYZ(Math::CVector(0,0,0,0,halfPi,0),axesBatch) && axesBatch.Size()==6,
                    "GIS deterministic equator and pole batch dimensions");
        if(axesBatch.Size()==6)
        {
            ok &= CheckNear(axesBatch(0),axes[i],1e-6,"GIS deterministic batch semi-major axis");
            ok &= CheckNear(axesBatch(5),polarAxes[i],1e-6,"GIS deterministic batch semi-minor axis");
            for(int axis:{1,2,3,4}) ok &= CheckNear(axesBatch(axis),0,1e-6,"GIS deterministic batch equator and pole zero components");
        }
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
    const double equatorAxes[]={6378137.0,6378137.0,6378135.0,6378245.0,6378137.0};
    ok &= CheckNear(GisMath::CalArcLen(0,0,DPI/2,0,GisMath::KM),6378.137*DPI/2,1e-8,"GIS arc length kilometres");
    double gcjLon=116.404,gcjLat=39.915;
    ok &= Check(GisMath::WGS842GJC02(gcjLon,gcjLat),"GIS WGS84-to-GCJ02 Beijing fixture");
    ok &= CheckNear(gcjLon,116.41024449916938,1e-8,"GIS GCJ02 Beijing longitude reference");
    ok &= CheckNear(gcjLat,39.91640428150164,1e-8,"GIS GCJ02 Beijing latitude reference");
    std::atomic<bool> gisBatchOk(true);
    std::vector<std::thread> gisWorkers;
    for(int worker=0;worker<5;++worker)
        gisWorkers.push_back(std::thread([&,worker]() {
            Math::CVector input(60),output(60);
            for(int i=0;i<20;++i) { input(i*3)=0; input(i*3+1)=i%2 ? halfPi : 0; input(i*3+2)=0; }
            for(int iteration=0;iteration<100;++iteration)
            {
                GisMath::InitGis(types[(worker+iteration)%5]);
                if(!GisMath::LBH2XYZ(input,output)) { gisBatchOk.store(false); continue; }
                bool matchesOneEllipsoid=false;
                for(int ellipsoid=0;ellipsoid<5;++ellipsoid)
                {
                    bool allMatch=true;
                    for(int point=0;point<20;++point)
                        allMatch &= std::fabs(output(point*3)-(point%2 ? 0 : equatorAxes[ellipsoid]))<1e-6 &&
                                    std::fabs(output(point*3+1))<1e-6 &&
                                    std::fabs(output(point*3+2)-(point%2 ? polarAxes[ellipsoid] : 0))<1e-6;
                    matchesOneEllipsoid |= allMatch;
                }
                if(!matchesOneEllipsoid) gisBatchOk.store(false);
            }
        }));
    for(size_t worker=0;worker<gisWorkers.size();++worker) gisWorkers[worker].join();
    ok &= Check(gisBatchOk.load(),"GIS concurrent ellipsoid switches keep each batch on one ellipsoid");
    GisMath::InitGis(GisMath::WGS_84);
    ok &= Check(GisMath::LBH2XYZ(0,0,0,x,y,z),"GIS restores WGS84 after ellipsoid loop");
    ok &= CheckNear(x,6378137.0,1e-6,"GIS restored WGS84 semi-major axis");
    ok &= Check(GisMath::LBH2XYZ(0,halfPi,0,x,y,z),"GIS restored WGS84 polar conversion");
    ok &= CheckNear(z,6356752.314245179,1e-6,"GIS restored WGS84 semi-minor axis");
    const Math::CVector geo(0.7,-0.4,123.0,-1.2,0.6,456.0);
    Math::CVector cart(3),roundTrip(8),inPlaceGeo(geo);
    cart=0; roundTrip=0;
    roundTrip(6)=71; roundTrip(7)=72;
    ok &= Check(GisMath::LBH2XYZ(geo,cart) && cart.Size()==6 &&
                GisMath::XYZ2LBH(cart,roundTrip) && roundTrip.Size()==8 &&
                GisMath::LBH2XYZ(inPlaceGeo,inPlaceGeo),"GIS batch conversion growth and aliasing");
    if(cart.Size()==6 && roundTrip.Size()==8 && inPlaceGeo.Size()==6) for(int j=0;j<6;++j)
    {
        ok &= CheckNear(inPlaceGeo(j),cart(j),1e-7,"GIS in-place forward batch conversion");
        ok &= CheckNear(roundTrip(j),geo(j),j%3==2?1e-4:1e-11,"GIS two-point geodetic round trip");
    }
    ok &= Check(roundTrip.Size()==8 && roundTrip(6)==71 && roundTrip(7)==72,"GIS conversion preserves output tail");
    ok &= Check(GisMath::XYZ2LBH(inPlaceGeo,inPlaceGeo),"GIS in-place inverse batch conversion");
    if(inPlaceGeo.Size()==6) for(int j=0;j<6;++j) ok &= CheckNear(inPlaceGeo(j),geo(j),j%3==2?1e-4:1e-11,"GIS in-place geodetic round trip");
    const Math::CVector global(1,2,3,-4,5,-6);
    Math::CVector local(3),restored(8),alias(global);
    local=0; restored=0;
    restored(6)=81; restored(7)=82;
    ok &= Check(GisMath::GLOBAL2LOCAL(0.7,-0.4,global,local) && local.Size()==6 &&
                GisMath::LOCAL2GLOBAL(0.7,-0.4,local,restored) &&
                GisMath::GLOBAL2LOCAL(0.7,-0.4,alias,alias),"GIS frame batch growth and aliasing");
    if(local.Size()==6 && restored.Size()==8 && alias.Size()==6) for(int point=0;point<2;++point)
    {
        const Math::CVector expected=GisMath::GLOBAL2LOCAL(0.7,-0.4)*global.slice(point*3,point*3+2);
        for(int axis=0;axis<3;++axis)
        {
            const int j=point*3+axis;
            ok &= CheckNear(local(j),expected(axis),1e-12,"GIS frame batch matches matrix");
            ok &= CheckNear(alias(j),local(j),1e-12,"GIS in-place global-to-local batch");
            ok &= CheckNear(restored(j),global(j),1e-12,"GIS frame batch round trip");
        }
    }
    ok &= Check(restored.Size()==8 && restored(6)==81 && restored(7)==82,"GIS frame preserves output tail");
    ok &= Check(GisMath::LOCAL2GLOBAL(0.7,-0.4,alias,alias),"GIS in-place local-to-global batch");
    if(alias.Size()==6) for(int j=0;j<6;++j) ok &= CheckNear(alias(j),global(j),1e-12,"GIS in-place frame round trip");
    Math::CVector invalid(4),untouched(3); untouched=99;
    ok &= Check(!GisMath::LBH2XYZ(invalid,untouched) && !GisMath::XYZ2LBH(invalid,untouched) &&
                !GisMath::GLOBAL2LOCAL(0,0,invalid,untouched) && !GisMath::LOCAL2GLOBAL(0,0,invalid,untouched) &&
                untouched.Size()==3 && untouched(0)==99 && untouched(1)==99 && untouched(2)==99,
                "GIS rejects incomplete triples without changing output");
    double endLon=0,endLat=0,endHeight=0,endX=0,endY=0,endZ=0;
    ok &= Check(GisMath::GeoCalEndGeo(0,0,0,halfPi,0,1000,endLon,endLat,endHeight)==0 &&
                GisMath::XYZCalEndXYZ(6378137,0,0,halfPi,0,1000,endX,endY,endZ)==0,
                "GIS eastward straight-line endpoints");
    ok &= CheckNear(endLon,std::atan2(1000.0,6378137.0),1e-12,"GIS eastward endpoint longitude");
    ok &= CheckNear(endLat,0,1e-12,"GIS eastward endpoint latitude");
    ok &= CheckNear(endHeight,std::hypot(6378137.0,1000.0)-6378137.0,1e-6,"GIS eastward endpoint height");
    ok &= CheckNear(endX,6378137,1e-7,"GIS eastward Cartesian endpoint X");
    ok &= CheckNear(endY,1000,1e-7,"GIS eastward Cartesian endpoint Y");
    ok &= CheckNear(endZ,0,1e-7,"GIS eastward Cartesian endpoint Z");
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
        Math::CVector origin,target;
        const bool converted=GisMath::LBH2XYZ(Math::CVector(c[0],c[1],c[2]),origin) &&
                             GisMath::LBH2XYZ(Math::CVector(lon2,lat2,height2),target);
        ok &= Check(converted && origin.Size()==3 && target.Size()==3,"GIS public path Cartesian fixture dimensions");
        if(!converted || origin.Size()!=3 || target.Size()!=3) continue;
        double az=0,el=0,dist=0,expectedAz=0,expectedEl=0,expectedDist=0;
        ok &= Check(GisMath::CalAzElGeo(c[0],c[1],c[2],lon2,lat2,height2,az,el,dist)==0 &&
                    GisMath::CalAzElXYZ(origin(0),origin(1),origin(2),target(0),target(1),target(2),
                                       expectedAz,expectedEl,expectedDist)==0,"GIS geographic and Cartesian angle paths");
        ok &= CheckNear(az,expectedAz,1e-12,"GIS azimuth public path equivalence");
        ok &= CheckNear(el,expectedEl,1e-12,"GIS elevation public path equivalence");
        ok &= CheckNear(dist,expectedDist,1e-7,"GIS distance public path equivalence");
        const Math::CMatrix frame=GisMath::GLOBAL2LOCAL(c[0],c[1]);
        const Math::CMatrix attitude=Math::CVecMat::R_z(c[3])*Math::CVecMat::R_x(-c[4])*Math::CVecMat::R_y(-c[5]);
        ok &= Check(frame.Row()==3 && frame.Col()==3 && attitude.Row()==3 && attitude.Col()==3,
                    "GIS public path rotation matrix dimensions");
        if(frame.Row()!=3 || frame.Col()!=3 || attitude.Row()!=3 || attitude.Col()!=3) continue;
        const Math::CVector local=frame*(target-origin);
        const Math::CVector expected=local*attitude;
        ok &= Check(expected.Size()==3,"GIS public path local vector dimensions");
        if(expected.Size()!=3) continue;
        ok &= CheckNear(dx,expected(0),1e-7,"GIS attitude X public matrix path equivalence");
        ok &= CheckNear(dy,expected(1),1e-7,"GIS attitude Y public matrix path equivalence");
        ok &= CheckNear(dz,expected(2),1e-7,"GIS attitude Z public matrix path equivalence");
    }
    return ok;
}

bool J2KeplerRegression()
{
    const Math::CVector unitOrbit(1,0,0,0,0,0);
    const Math::CVector quarter=Satellite::CKepler::State(1.0,unitOrbit,DPI/2);
    bool ok=Check(quarter.Size()==6,"Satellite custom-GM quarter-period state dimensions");
    const double quarterExpected[]={0,1,0,-1,0,0};
    if(quarter.Size()==6) for(int axis=0;axis<6;++axis)
        ok &= CheckNear(quarter(axis),quarterExpected[axis],1e-12,"Satellite custom-GM analytic quarter-period state");
    const Math::CVector hyperbolic=Satellite::CKepler::ClassicalElements(1.0,Math::CVector(1,0,0,0,1,std::sqrt(2.0)));
    ok &= Check(hyperbolic.Size()==6,"Satellite hyperbolic element dimensions");
    if(hyperbolic.Size()==6)
    {
        ok &= CheckNear(hyperbolic(0),-1,1e-12,"Satellite hyperbolic semi-major axis");
        ok &= CheckNear(hyperbolic(1),2,1e-12,"Satellite hyperbolic eccentricity");
    }
    const double a=7000000,e=0.001,i=0.4,raan=0.7,peri=0.3,mean=1.1;
    const Math::CVector elements(a,e,i,raan,peri,mean);
    Satellite::CJ2 j2(a,e,i,raan,mean,peri);
    Satellite::CKepler kepler(a,e,i,raan,mean,peri);
    const Math::CVector atEpochJ2=j2.CalPV(0);
    const Math::CVector atEpochKepler=kepler.CalPV(0);
    const Math::CVector stateAtEpoch=Satellite::CKepler::State(GM_Earth,elements);
    ok &= Check(atEpochJ2.Size()==6 && atEpochKepler.Size()==6 && stateAtEpoch.Size()==6,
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
    const Math::CVector earlier=kepler.CalPV(-1234.5);
    const Math::CVector expectedEarlier=Satellite::CKepler::State(GM_Earth,elements,-1234.5);
    const Math::CVector rebuilt=Satellite::CKepler::State(GM_Earth,Satellite::CKepler::ClassicalElements(GM_Earth,earlier));
    ok &= Check(earlier.Size()==6 && expectedEarlier.Size()==6 && rebuilt.Size()==6,"Satellite negative-time Kepler state dimensions");
    if(earlier.Size()==6 && expectedEarlier.Size()==6 && rebuilt.Size()==6) for(int axis=0;axis<6;++axis)
    {
        ok &= CheckNear(earlier(axis),expectedEarlier(axis),1e-6,"Satellite negative-time Kepler propagation agrees with State");
        ok &= CheckNear(rebuilt(axis),earlier(axis),axis<3?1e-2:1e-5,"Satellite propagated state valid reverse conversion");
    }
    const Math::CVector* j2Reference=&j2.CalPV(0);
    const Math::CVector* keplerReference=&kepler.CalPV(0);
    const Math::CVector j2Earlier=j2.CalPV(-1234.5);
    for(double dt : {3600.0,0.0,-1234.5,0.0})
    {
        const Math::CVector& currentJ2=j2.CalPV(dt);
        const Math::CVector& currentKepler=kepler.CalPV(dt);
        ok &= Check(&currentJ2==j2Reference && &currentKepler==keplerReference,
                    "Satellite J2 and Kepler reuse returned state references");
        ok &= Check(currentJ2.Size()==6 && currentKepler.Size()==6,"Satellite non-monotonic propagation state dimensions");
        if(currentJ2.Size()!=6 || currentKepler.Size()!=6) continue;
        const Math::CVector& expectedKepler=dt==0 ? atEpochKepler : dt==3600 ? keplerLater : earlier;
        const Math::CVector& expectedJ2=dt==0 ? atEpochJ2 : dt==3600 ? j2Later : j2Earlier;
        ok &= Check(expectedKepler.Size()==6 && expectedJ2.Size()==6,"Satellite saved propagation state dimensions");
        for(int axis=0;axis<6;++axis)
        {
            if(expectedKepler.Size()==6)
                ok &= CheckNear(currentKepler(axis),expectedKepler(axis),1e-6,"Satellite Kepler repeated time and epoch restoration");
            if(expectedJ2.Size()==6)
                ok &= CheckNear(currentJ2(axis),expectedJ2(axis),1e-6,"Satellite J2 repeated time and epoch restoration");
        }
        const double radius=currentJ2.slice(0,2).Length(),speed=currentJ2.slice(3,5).Length();
        ok &= Check(radius>=a*(1-e)-1e-6 && radius<=a*(1+e)+1e-6,
                    "Satellite secular J2 radius remains between apsides");
        ok &= CheckNear(speed*speed/2-GM_Earth/radius,-GM_Earth/(2*a),1e-5,
                        "Satellite secular J2 preserves orbital specific energy");
    }
    const Math::CVector shortPv(5);
    ok &= Check(Satellite::CKepler::Elements(GM_Earth,shortPv).IsEmpty() &&
                Satellite::CKepler::ClassicalElements(GM_Earth,shortPv).IsEmpty(),"Satellite short PV rejected by element conversions");
    return ok;
}

bool KeplerRegression()
{
    bool ok=true;
    const Math::CVector shortPeriodInput(7000000,0.05,0.5,0.7,0.4,1.1);
    for(const Math::CVector& shortResult:{Satellite::CKepler::Instant2Mean(Math::CVector(5)),
                                       Satellite::CKepler::Mean2Instant(Math::CVector(5))})
    {
        ok &= Check(shortResult.Size()==6,"Satellite short-period short input returns six components");
        if(shortResult.Size()==6) for(int axis=0;axis<6;++axis)
            ok &= CheckNear(shortResult(axis),0,0,"Satellite short-period short input returns explicit zeros");
    }
    const Math::CVector minusShort=Satellite::CKepler::Instant2Mean(shortPeriodInput);
    const Math::CVector plusShort=Satellite::CKepler::Mean2Instant(shortPeriodInput);
    ok &= Check(minusShort.Size()==6 && plusShort.Size()==6,"Satellite signed short-period correction dimensions");
    if(minusShort.Size()==6 && plusShort.Size()==6)
    {
        for(int axis:{0,2,3})
            ok &= CheckNear((minusShort(axis)+plusShort(axis))/2,shortPeriodInput(axis),axis==0?1e-8:1e-12,
                            "Satellite opposite short-period scalar corrections average to input");
        ok &= CheckNear((minusShort(1)*std::cos(minusShort(4))+plusShort(1)*std::cos(plusShort(4)))/2,
                        shortPeriodInput(1)*std::cos(shortPeriodInput(4)),1e-12,
                        "Satellite opposite short-period eccentricity cosine corrections average to input");
        ok &= CheckNear((minusShort(1)*std::sin(minusShort(4))+plusShort(1)*std::sin(plusShort(4)))/2,
                        shortPeriodInput(1)*std::sin(shortPeriodInput(4)),1e-12,
                        "Satellite opposite short-period eccentricity sine corrections average to input");
        ok &= CheckNear((iauAnp(minusShort(4)+minusShort(5))+iauAnp(plusShort(4)+plusShort(5)))/2,
                        shortPeriodInput(4)+shortPeriodInput(5),1e-12,
                        "Satellite opposite short-period mean-longitude corrections average to input");
    }
    const double eccentric=0.2,eccentricAnomaly=0.7,hyperbolicEccentric=1.5,hyperbolicAnomaly=0.4;
    const double ellipseTrue=std::atan2(std::sqrt(1-eccentric*eccentric)*std::sin(eccentricAnomaly),std::cos(eccentricAnomaly)-eccentric);
    const double hyperbolaTrue=std::atan2(std::sqrt(hyperbolicEccentric*hyperbolicEccentric-1)*std::sinh(hyperbolicAnomaly),
                                        hyperbolicEccentric-std::cosh(hyperbolicAnomaly));
    ok &= CheckNear(Satellite::CKepler::MeanAnom(7000000,eccentric,ellipseTrue),eccentricAnomaly-eccentric*std::sin(eccentricAnomaly),
                    1e-12,"Satellite elliptical mean anomaly from independent eccentric anomaly");
    ok &= CheckNear(Satellite::CKepler::MeanAnom(-7000000,hyperbolicEccentric,hyperbolaTrue),
                    hyperbolicEccentric*std::sinh(hyperbolicAnomaly)-hyperbolicAnomaly,1e-12,
                    "Satellite hyperbolic mean anomaly from independent hyperbolic anomaly");
    ok &= CheckNear(Satellite::CKepler::MeanAnom(7000000,0,0.7),0.7,1e-12,"Satellite circular mean anomaly identity");
    const Math::CVector target(7200000,0.2,0.5,0.7,0.4,1.2),relative(120,-230,80,0.3,-0.7,0.2);
    const Math::CVector chaser=Satellite::CKepler::CIR(target,relative,GM_Earth);
    const Math::CVector recovered=Satellite::CKepler::RIC(chaser,target,GM_Earth);
    ok &= Check(chaser.Size()==6 && recovered.Size()==6,"Satellite eccentric relative-state conversion dimensions");
    if(recovered.Size()==6) for(int axis=0;axis<6;++axis)
        ok &= CheckNear(recovered(axis),relative(axis),axis<3?0.02:1e-5,"Satellite CIR/RIC nonzero relative-state round trip");
    const Math::CVector rebuilt=Satellite::CKepler::CIR(target,recovered,GM_Earth);
    const Math::CVector firstPv=Satellite::CKepler::State(GM_Earth,chaser),rebuiltPv=Satellite::CKepler::State(GM_Earth,rebuilt);
    ok &= Check(firstPv.Size()==6 && rebuiltPv.Size()==6,"Satellite relative-state PV round-trip dimensions");
    if(firstPv.Size()==6 && rebuiltPv.Size()==6) for(int axis=0;axis<6;++axis)
        ok &= CheckNear(rebuiltPv(axis),firstPv(axis),axis<3?0.02:1e-5,"Satellite relative-state round trip preserves physical PV");
    const Math::CVector shortOrbit(5);
    for(const Math::CVector& invalidRic:{Satellite::CKepler::RIC(shortOrbit,target,GM_Earth),Satellite::CKepler::RIC(target,shortOrbit,GM_Earth)})
    {
        ok &= Check(invalidRic.Size()==6,"Satellite short RIC returns historical six-component result");
        if(invalidRic.Size()==6) for(int axis=0;axis<6;++axis)
            ok &= CheckNear(invalidRic(axis),0,0,"Satellite short RIC returns zero components");
    }
    ok &= Check(Satellite::CKepler::CIR(shortOrbit,relative,GM_Earth).IsEmpty() &&
                Satellite::CKepler::CIR(target,shortOrbit,GM_Earth).IsEmpty(),"Satellite short CIR returns historical empty result");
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

bool CheckPdopGeometry(const std::vector<Satellite_Element>& satellites,const BJTime& epoch,const Pos& station,size_t minimumVisible=4,const double* sampled=nullptr,const std::vector<PV>* states=nullptr)
{
    bool ok=true;
    double stationX=0,stationY=0,stationZ=0;
    const bool stationConverted=GisMath::LBH2XYZ(station.dX*DD2R,station.dY*DD2R,
                                                  station.dZ,stationX,stationY,stationZ);
    ok &= Check(stationConverted,"Satellite PDOP independent station conversion");
    bool hasTle=false,visibleTle=false;
    std::vector<Math::CVector> visibleRows;
    for(size_t satellite=0;satellite<satellites.size();++satellite)
    {
        hasTle |= satellites[satellite].elemType==SAT_TLE;
        SatellitePos track;
        const bool propagated=states ? satellite<states->size() : satellites[satellite].elemType==SAT_TLE ?
            SGP4(epoch,epoch,1000,satellites[satellite].stTLE.sLine1,satellites[satellite].stTLE.sLine2,track) :
            TwoBody(epoch,epoch,60,satellites[satellite].stKepler,track);
        const bool stateReady=propagated && (states || track.vECF.size()==1);
        ok &= Check(stateReady,"Satellite PDOP independent propagation point fixture");
        if(stateReady && stationConverted)
        {
            const Pos& target=states ? (*states)[satellite].stP : track.vECF[0].stP;
            const Pos ground={stationX,stationY,stationZ};
            if(IsVisible(target,ground,5*DD2R))
            {
                visibleTle |= satellites[satellite].elemType==SAT_TLE;
                Math::CVector los(target.dX-stationX,target.dY-stationY,target.dZ-stationZ);
                los.Normalize();
                Math::CVector row(4);
                row(0)=los(0); row(1)=los(1); row(2)=los(2); row(3)=-1;
                visibleRows.push_back(row);
            }
        }
    }
    ok &= Check(visibleRows.size()>=minimumVisible,"Satellite PDOP independent fixture has required visible satellites");
    if(!visibleRows.empty())
    {
        Math::CMatrix geometry(static_cast<unsigned int>(visibleRows.size()),4);
        for(size_t i=0;i<visibleRows.size();++i) geometry.SetRow(static_cast<unsigned int>(i),visibleRows[i]);
        const Math::CMatrix inverse=Math::CVecMat::Inv(Math::CVecMat::Transp(geometry)*geometry);
        ok &= Check(bool(inverse),"Satellite PDOP independent geometry matrix is invertible");
        if(inverse)
        {
            std::vector<double> independentPdop;
            if(!sampled) independentPdop=CalPDOP(satellites,epoch,epoch,60,station);
            ok &= Check(sampled || independentPdop.size()==1,"Satellite CalPDOP single epoch output");
            if(sampled || independentPdop.size()==1)
            {
                const double expected=std::sqrt(inverse(0,0)+inverse(1,1)+inverse(2,2)),actual=sampled ? *sampled : independentPdop[0];
                if(std::isfinite(expected))
                    ok &= CheckNear(actual,expected,minimumVisible>=4 ? 1e-10 : std::max(1e-10,std::fabs(expected)*1e-12),
                                    "Satellite CalPDOP equals independently propagated visible geometry");
                else ok &= Check((std::isnan(expected) && std::isnan(actual)) ||
                                 (std::isinf(expected) && actual==expected),"Satellite sparse PDOP preserves nonfinite classification");
            }
        }
    }
    ok &= Check(!hasTle || visibleTle,"Satellite independent mixed PDOP includes visible TLE" );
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
    double sofaMod[3][3];
    iauPmat76(DJM0,j2000Time.GetTT(),sofaMod);
    ok &= CheckMatrix(Aerospace::CCoorSys::J20002MOD(mjd),Math::CMatrix(sofaMod,3,3),"Satellite J2000-to-MOD SOFA PMAT76");
    for(double invalidMjd:{0.0,-1.0,0.5})
    {
        ok &= CheckMatrix(Aerospace::CCoorSys::J20002MOD(invalidMjd),Math::CVecMat::Id(3),"Satellite MOD invalid epoch identity");
        ok &= CheckMatrix(Aerospace::CCoorSys::J20002TOD(invalidMjd),Math::CVecMat::Id(3),"Satellite TOD invalid epoch identity");
        ok &= CheckMatrix(Aerospace::CCoorSys::J20002TEME(invalidMjd),Math::CVecMat::Id(3),"Satellite TEME invalid epoch identity");
    }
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

    const std::string& near1=nearLine1;
    const std::string& near2=nearLine2;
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
    const double deepTimes[]={deep.GetTLEEpoch()-200000.0/86400.0,deep.GetTLEEpoch()+311040.0/86400.0,
                              deep.GetTLEEpoch()+777600.0/86400.0,deep.GetTLEEpoch()-1036800.0/86400.0};
    Math::CVector deepExpected[4],deepConcurrent[4];
    for(int i=0;i<4;++i) deepExpected[i]=deep.CalPV(deepTimes[i]);
    std::vector<std::thread> deepWorkers;
    std::atomic<bool> deepGo(false);
    for(int i=0;i<4;++i)
        deepWorkers.push_back(std::thread([&,i]() {
            while(!deepGo.load()) std::this_thread::yield();
            deepConcurrent[i]=deep.CalPV(deepTimes[i]);
        }));
    deepGo.store(true);
    for(size_t i=0;i<deepWorkers.size();++i) deepWorkers[i].join();
    for(int i=0;i<4;++i)
    {
        ok &= Check(deepConcurrent[i].Size()==6,"Satellite shared deep-space SGP4 concurrent result shape");
        if(deepConcurrent[i].Size()==6 && deepExpected[i].Size()==6)
            for(int j=0;j<6;++j) ok &= CheckNear(deepConcurrent[i](j),deepExpected[i](j),1e-8,
                                                "Satellite shared deep-space SGP4 concurrent time isolation");
    }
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
    const BJTime fractionalStart(2000,6,28,2,50,0,125),fractionalEnd(2000,6,28,2,52,30,875);
    for(int model=0;model<2;++model)
    {
        SatellitePos fractional;
        fractional.stStart=fractionalStart; fractional.stEnd=fractionalEnd;
        const bool sampled=model==0 ? TwoBody(fractional.stStart,fractional.stEnd,60,orbit,fractional) :
            SGP4(fractional.stStart,fractional.stEnd,60000,near1,near2,fractional);
        ok &= Check(sampled && fractional.vTimes.size()==4 && fractional.vJ2000.size()==4 &&
                    fractional.vECF.size()==4 && fractional.vLLA.size()==4,
                    "Satellite millisecond offsets track with aliased input calendars");
        if(sampled && fractional.vTimes.size()==4)
        {
            const double offsets[]={0,60,120,150.75};
            for(int sample=0;sample<4;++sample)
                ok &= CheckNear((fractional.vTimes[sample]-BeijingMjd(fractionalStart))*86400.0,
                                offsets[sample],0.001,"Satellite fractional sampling grid and clipped endpoint");
            ok &= CheckNear(BeijingMjd(fractional.stStart),BeijingMjd(fractionalStart),1e-10,"Satellite preserves fractional start calendar");
            ok &= CheckNear(BeijingMjd(fractional.stEnd),BeijingMjd(fractionalEnd),1e-10,"Satellite preserves fractional end calendar");
        }
    }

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
    const Math::CVector pvState=KeplerState(orbit);
    origins[2].stSatPV.stPV.stP={pvState(0),pvState(1),pvState(2)};
    origins[2].stSatPV.stPV.stV={pvState(3),pvState(4),pvState(5)};
    const std::vector<Satellite_Element> keplerPlanes=CreateConstellatoryBase(origins[1],2,1,0.2,0.6);
    const std::vector<Satellite_Element> pvPlanes=CreateConstellatoryBase(origins[2],2,1,0.2,0.6);
    ok &= Check(keplerPlanes.size()==2 && pvPlanes.size()==2,"Satellite Kepler and PV constellation plane counts");
    if(keplerPlanes.size()==2 && pvPlanes.size()==2)
    {
        const Satellite_Element& secondKepler=keplerPlanes[1];
        const Satellite_Element& secondPv=pvPlanes[1];
        ok &= Check(secondKepler.elemType==SAT_TWOBODY && secondPv.elemType==SAT_PV,
                    "Satellite constellation preserves Kepler and PV template types");
        ok &= CheckNear(secondKepler.stKepler.dRAAN,orbit.dRAAN+0.6,1e-12,"Satellite second plane RAAN increment");
        ok &= CheckNear(secondKepler.stKepler.dMA,orbit.dMA+0.2,1e-12,"Satellite second plane phase increment");
        Kepler expectedPlane=orbit;
        expectedPlane.dRAAN+=0.6; expectedPlane.dMA+=0.2;
        const Math::CVector expected=KeplerState(expectedPlane),actual=KeplerState(secondKepler.stKepler);
        const PV& pv=secondPv.stSatPV.stPV;
        const Math::CVector actualPv(pv.stP.dX,pv.stP.dY,pv.stP.dZ,pv.stV.dX,pv.stV.dY,pv.stV.dZ);
        ok &= Check(actual.Size()==6 && expected.Size()==6,"Satellite second constellation plane state dimensions");
        if(actual.Size()==6 && expected.Size()==6) for(int axis=0;axis<6;++axis)
        {
            ok &= CheckNear(actual(axis),expected(axis),axis<3?0.02:1e-5,"Satellite second Kepler plane physical state");
            ok &= CheckNear(actualPv(axis),actual(axis),axis<3?0.02:1e-5,"Satellite second PV and Kepler planes equivalent physical states");
        }
    }
    for(const Satellite_Element& origin:origins)
    {
        const Kepler inserted=InsertOribit(origin,0.2,start);
        const std::vector<Kepler> derivatives=CallDeribs(1,start,origin,1000);
        ok &= Check(std::isfinite(inserted.dA) && inserted.dA>0 && derivatives.size()==1 &&
                    std::isfinite(derivatives[0].dA) && derivatives[0].dA>0,
                    "Satellite insert orbit and derived orbit for TLE/Kepler/PV");
    }
    const std::vector<Kepler> zeroDistance=CallDeribs(4,start,origins[1],0);
    ok &= Check(zeroDistance.size()==4,"Satellite zero-distance derived orbit count");
    const double sourceSpeed=pvState.slice(3,5).Length();
    for(const Kepler& derivative:zeroDistance)
    {
        const Math::CVector rebuilt=KeplerState(derivative);
        ok &= Check(rebuilt.Size()==6,"Satellite derived orbit rebuild dimensions");
        if(rebuilt.Size()!=6) continue;
        for(int axis=0;axis<3;++axis)
            ok &= CheckNear(rebuilt(axis),pvState(axis),0.02,"Satellite zero-distance derivation preserves every position");
        ok &= CheckNear(rebuilt.slice(3,5).Length(),
                        sourceSpeed,1e-5,"Satellite derived orbit preserves speed across random directions");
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

    const Pos equatorialStation={0,0,0};
    PV angleSatA{},angleSatB{},belowHorizon{};
    angleSatA.stP={7000000,0,0}; angleSatA.stV={0,7500,0};
    angleSatB.stP={7000000,100000,0}; angleSatB.stV={0,7500,0};
    belowHorizon.stP={-7000000,0,0}; belowHorizon.stV={0,7500,0};
    const std::vector<double> satAngles=Cal2SatGroundAngle(std::vector<PV>{angleSatA,angleSatA},
        std::vector<PV>{angleSatB,belowHorizon},equatorialStation);
    const double expectedSatAngle=std::atan2(100000.0,7000000.0-6378137.0);
    ok &= Check(satAngles.size()==2 && satAngles[1]==-1,
                "Satellite ground-angle pair distinguishes visible off-axis and below-horizon geometry");
    if(satAngles.size()==2)
        ok &= CheckNear(satAngles[0],expectedSatAngle,1e-10,"Satellite ground angle matches independent radial geometry");
    const Pos nearbyGround={10*DD2R,0,0};
    const std::vector<double> groundAngles=CalSat2GroundAngle(std::vector<PV>{angleSatA,belowHorizon},
                                                               equatorialStation,nearbyGround);
    const double expectedGroundAngle=std::atan2(6378137.0*std::sin(10*DD2R),
                                                 7000000.0-6378137.0*std::cos(10*DD2R));
    ok &= Check(groundAngles.size()==2 && groundAngles[1]==-1,
                "Satellite-to-ground angle distinguishes two visible stations and horizon failure");
    if(groundAngles.size()==2)
        ok &= CheckNear(groundAngles[0],expectedGroundAngle,1e-10,
                        "Satellite-to-ground angle matches independent radial geometry");
    double groundX=0,groundY=0,groundZ=0;
    GisMath::LBH2XYZ(3*DD2R,2*DD2R,0,groundX,groundY,groundZ);
    const Pos offAxisGround={groundX,groundY,groundZ};
    const Pos noAttitude={0,0,0};
    const Pos boundaryTarget={6999999,std::tan(0.1),0};
    const Math::CVector boundaryLocal=CalSatMatrix(angleSatA)*Math::CVector(-1,std::tan(0.1),0);
    const double boundaryAngle=std::acos(boundaryLocal(2)/boundaryLocal.Length());
    ok &= Check(EllipseVisible(angleSatA,boundaryTarget,noAttitude,boundaryAngle,boundaryAngle,Rota_PRY),
                "Satellite ellipse includes exact angular boundary");
    // z=1 and x=tan(horizontal) give an exact rectangle edge. A smaller
    // vertical angle exercises the edge test instead of the inner cone.
    ok &= Check(!RectangleVisible(angleSatA,boundaryTarget,noAttitude,0.1,0.01,Rota_PRY),
                "Satellite rectangle excludes exact angular boundary");
    const RotateType rotationTypes[]={Rota_PRY,Rota_PYR,Rota_RYP,Rota_RPY,Rota_YPR,Rota_YRP};
    const RotateType rotationAliases[]={Rota_YXZ,Rota_YZX,Rota_XZY,Rota_XYZ,Rota_ZYX,Rota_ZXY};
    for(int i=0;i<6;++i)
    {
        Pos primary{},alias{};
        const bool primaryOk=CalPRY(angleSatA,offAxisGround,rotationTypes[i],primary);
        const bool aliasOk=CalPRY(angleSatA,offAxisGround,rotationAliases[i],alias);
        ok &= Check(primaryOk && aliasOk,"Satellite CalPRY valid off-axis fixture");
        if(primaryOk && aliasOk)
            ok &= CheckNear(std::sqrt((primary.dX-alias.dX)*(primary.dX-alias.dX)+
                                      (primary.dY-alias.dY)*(primary.dY-alias.dY)+
                                      (primary.dZ-alias.dZ)*(primary.dZ-alias.dZ)),0,1e-12,
                            "Satellite CalPRY rotation order alias pair");
    }

    std::vector<Satellite_Element> mixed={tleSeed,origins[1]};
    const Pos southPole={0,-90,0};
    ok &= Check(CalPDOP({},start,oneMinute,60,southPole).empty(),"Satellite CalPDOP empty input");
    ok &= Check(CalPDOP(mixed,start,oneMinute,0,southPole).empty(),"Satellite CalPDOP zero step");
    ok &= Check(CalPDOP(mixed,oneMinute,start,60,southPole).empty(),"Satellite CalPDOP reversed time range");
    ok &= Check(CalPDOP(mixed,start,oneMinute,60,Pos{std::numeric_limits<double>::quiet_NaN(),0,0}).empty(),
                "Satellite CalPDOP rejects invalid station");
    ok &= Check(CalPDOP(mixed,start,oneMinute,(std::numeric_limits<double>::max)(),southPole).empty(),
                "Satellite CalPDOP rejects step overflow");
    const std::vector<double> pdop=CalPDOP(mixed,start,oneMinute,60,southPole);
    ok &= Check(pdop.size()==2,"Satellite CalPDOP mixed TLE and TwoBody samples");
    for(double value:pdop) ok &= CheckNear(value,0,1e-12,"Satellite CalPDOP below-horizon mixed constellation");
    const BJTime halfMinute(2000,6,28,2,50,30,0);
    const std::vector<double> shortPdop=CalPDOP(mixed,start,halfMinute,60,southPole);
    ok &= Check(shortPdop.size()==2,"Satellite CalPDOP shorter-than-step interval includes both endpoints");

    const BJTime meoStart(2024,1,1,12,0,0,0);
    const std::vector<Satellite_Element> meo=CreatePdopMEOConstellation(meoStart);
    const BJTime meoEnd(2024,1,1,16,0,0,0);
    const Pos benchmarkStation={-70.0,40.0,0.0};
    ok &= CheckPdopGeometry(meo,meoStart,benchmarkStation);
    Math::CVector stationXyz;
    const bool sparseStationReady=GisMath::LBH2XYZ(Math::CVector(benchmarkStation.dX*DD2R,benchmarkStation.dY*DD2R,0),stationXyz);
    std::vector<Satellite_Element> sparse;
    if(sparseStationReady && stationXyz.Size()==3) for(const Satellite_Element& satellite:meo)
    {
        SatellitePos point;
        if(TwoBody(meoStart,meoStart,60,satellite.stKepler,point) && point.vECF.size()==1 &&
           IsVisible(point.vECF[0].stP,Pos{stationXyz(0),stationXyz(1),stationXyz(2)},5*DD2R)) sparse.push_back(satellite);
        if(sparse.size()==3) break;
    }
    ok &= Check(sparse.size()==3,"Satellite sparse PDOP fixture selects three visible satellites");
    if(sparse.size()==3) for(size_t count:{size_t(1),size_t(3)})
    {
        const std::vector<Satellite_Element> subset(sparse.begin(),sparse.begin()+count);
        const BJTime finish(2024,1,1,12,2,0,0);
        const std::vector<double> continuous=CalPDOP(subset,meoStart,finish,60,benchmarkStation);
        ok &= Check(continuous.size()==3,"Satellite sparse PDOP retains consecutive timestamps");
        std::vector<SatellitePos> referenceTracks(count);
        bool tracksReady=true;
        for(size_t satellite=0;satellite<count;++satellite)
            tracksReady &= TwoBody(meoStart,finish,60,subset[satellite].stKepler,referenceTracks[satellite]) &&
                           referenceTracks[satellite].vECF.size()==3;
        ok &= Check(tracksReady,"Satellite sparse PDOP independent full-track fixtures");
        for(int minute=0;minute<3;++minute)
        {
            const BJTime epoch(2024,1,1,12,minute,0,0);
            if(continuous.size()==3 && tracksReady)
            {
                std::vector<PV> states;
                for(const SatellitePos& track:referenceTracks) states.push_back(track.vECF[minute]);
                ok &= CheckPdopGeometry(subset,epoch,benchmarkStation,count,&continuous[minute],&states);
            }
        }
    }
    std::string savedThreads;
    bool hadThreads=false;
#ifdef _WIN32
    char *oldThreads=NULL;
    size_t oldThreadsLength=0;
    if(_dupenv_s(&oldThreads,&oldThreadsLength,"VERSIONMATH_THREADS")==0 && oldThreads)
    {
        savedThreads=oldThreads;
        hadThreads=true;
        free(oldThreads);
    }
#else
    const char *oldThreads=std::getenv("VERSIONMATH_THREADS");
    hadThreads=oldThreads!=NULL;
    if(hadThreads) savedThreads=oldThreads;
#endif
    const auto setThreadCount=[](const char *value)->bool
    {
#ifdef _WIN32
        return _putenv_s("VERSIONMATH_THREADS",value?value:"")==0;
#else
        return value ? setenv("VERSIONMATH_THREADS",value,1)==0 : unsetenv("VERSIONMATH_THREADS")==0;
#endif
    };
    ok &= Check(setThreadCount("1"),"Satellite sets serial PDOP worker count");
    const std::vector<double> serialPdop=CalPDOP(meo,meoStart,meoEnd,60,benchmarkStation);
    const std::vector<Satellite_Element> mixedMEO=CreatePdopMixedConstellation(meoStart);
    ok &= Check(mixedMEO.size()==25,"Satellite visible MEO TLE fixture generation" );
    const std::vector<double> mixedSerial=CalPDOP(mixedMEO,meoStart,meoEnd,60,benchmarkStation);
    ok &= Check(setThreadCount("4"),"Satellite sets parallel PDOP worker count");
    const std::vector<double> parallelPdop=CalPDOP(meo,meoStart,meoEnd,60,benchmarkStation);
    std::vector<Satellite_Element> invalidParallel=meo;
    invalidParallel[0].stKepler.stEpoch=BJTime();
    const std::vector<double> failedParallel=CalPDOP(invalidParallel,meoStart,meoEnd,60,benchmarkStation);
    ok &= Check(failedParallel.empty(),"Satellite parallel CalPDOP rejects invalid worker satellite epoch");
    const std::vector<double> recoveredParallel=CalPDOP(meo,meoStart,meoEnd,60,benchmarkStation);
    ok &= Check(recoveredParallel.size()==serialPdop.size(),
                "Satellite parallel CalPDOP recovers after worker failure");
    if(recoveredParallel.size()==serialPdop.size())
        for(size_t i=0;i<serialPdop.size();++i)
            ok &= CheckNear(recoveredParallel[i],serialPdop[i],1e-10,
                            "Satellite CalPDOP post-failure result matches serial");
    const std::vector<double> mixedParallel=CalPDOP(mixedMEO,meoStart,meoEnd,60,benchmarkStation);
    ok &= Check(mixedSerial.size()==241 && mixedParallel.size()==mixedSerial.size(),
                "Satellite mixed TLE and two-body PDOP sample counts");
    ok &= Check(serialPdop.size()==mixedSerial.size(),"Satellite pure and mixed PDOP sample counts agree");
    if(mixedSerial.size()==mixedParallel.size())
    {
        bool tleChangesGeometry=false;
        for(size_t i=0;i<mixedSerial.size();++i)
        {
            ok &= CheckNear(mixedParallel[i],mixedSerial[i],1e-10,
                            "Satellite mixed TLE and two-body serial/parallel PDOP match");
            if(serialPdop.size()==mixedSerial.size())
                tleChangesGeometry |= std::isfinite(mixedSerial[i]) && std::isfinite(serialPdop[i]) &&
                                      std::fabs(mixedSerial[i]-serialPdop[i])>1e-12;
        }
        if(serialPdop.size()==mixedSerial.size())
            ok &= Check(tleChangesGeometry,"Satellite mixed TLE contributes to visible MEO PDOP geometry");
    }
    ok &= Check(setThreadCount(hadThreads?savedThreads.c_str():NULL),"Satellite restores PDOP worker environment");
    ok &= Check(serialPdop.size()==241 && parallelPdop.size()==serialPdop.size(),
                "Satellite CalPDOP MEO samples include endpoint");
    if(serialPdop.size()==parallelPdop.size())
        for(size_t i=0;i<serialPdop.size();++i)
            ok &= Check(std::isfinite(serialPdop[i]) && serialPdop[i]>0.0 &&
                        CheckNear(parallelPdop[i],serialPdop[i],1e-10,
                                  "Satellite CalPDOP serial and parallel point match"),
                        "Satellite CalPDOP MEO finite positive geometry");
    std::vector<std::vector<double> > concurrentPdop(4);
    std::vector<std::thread> pdopWorkers;
    std::atomic<bool> pdopStarted(false);
    for(size_t worker=0;worker<concurrentPdop.size();++worker)
        pdopWorkers.push_back(std::thread([&,worker]() {
            while(!pdopStarted.load()) std::this_thread::yield();
            concurrentPdop[worker]=CalPDOP(meo,meoStart,meoEnd,60,benchmarkStation);
        }));
    pdopStarted.store(true);
    for(size_t worker=0;worker<pdopWorkers.size();++worker) pdopWorkers[worker].join();
    for(size_t worker=0;worker<concurrentPdop.size();++worker)
    {
        ok &= Check(concurrentPdop[worker].size()==serialPdop.size(),"Satellite concurrent CalPDOP sample count");
        if(concurrentPdop[worker].size()==serialPdop.size())
            for(size_t i=0;i<serialPdop.size();++i)
                ok &= CheckNear(concurrentPdop[worker][i],serialPdop[i],1e-10,
                                "Satellite concurrent CalPDOP deterministic order");
    }

    Satellite_Element visibleTle=tleSeed;
    const Pos& station=passStation;
    const Pos zeroAttitude={0,0,0};
    const double expectedDuration[][2]={{39.99085,40.02063},{134.50875,134.61436},{3.94547,3.94817}};
    const double angles[]={10*DD2R,30*DD2R,1*DD2R};
    const double durationTolerance=0.01;
    const ShapeType shapes[]={eEllipse,eRectangle};
    std::vector<Period> narrowPeriods[2];
    for(int angleIndex=0;angleIndex<3;++angleIndex)
        for(int shapeIndex=0;shapeIndex<2;++shapeIndex)
        {
            const ShapeType shape=shapes[shapeIndex];
            const std::vector<Period> periods=SampleTleVisibility(shape,angles[angleIndex]);
            if(angleIndex==2) narrowPeriods[shapeIndex]=periods;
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
    if(narrowPeriods[0].size()==1 && narrowPeriods[1].size()==1)
    {
        const double first=std::min(UtcMjd(narrowPeriods[0][0].stStart),UtcMjd(narrowPeriods[1][0].stStart));
        const double last=std::max(UtcMjd(narrowPeriods[0][0].stEnd),UtcMjd(narrowPeriods[1][0].stEnd));
        SatellitePos sampledPass;
        ok &= Check(SGP4(BeijingCalendar(first-2/86400.0),BeijingCalendar(last+2/86400.0),1000,
                        visibleTle.stTLE.sLine1,visibleTle.stTLE.sLine2,sampledPass),
                    "Satellite SGP4 produces one-second ECF samples for short ground passage");
        const Pos radianStation={station.dX*DD2R,station.dY*DD2R,station.dZ};
        const float halfAngle=static_cast<float>(angles[2]);
        for(int shapeIndex=0;shapeIndex<2;++shapeIndex)
        {
            const std::vector<Period> sampled=shapeIndex==0 ? IntersectCircle(sampledPass,radianStation,halfAngle) :
                IntersectRectangle(sampledPass,radianStation,halfAngle,halfAngle);
            ok &= Check(sampled.size()==1,"Satellite SGP4-to-ground passage integration retains narrow interval");
            if(sampled.size()==1)
            {
                // Linear interpolation of one-second ECF samples permits 20 ms
                // against the propagated TLE baseline; new calendars are Beijing.
                ok &= CheckNear(sampled[0].dDurationTime,expectedDuration[2][shapeIndex],0.02,
                                "Satellite sampled ground passage matches one-degree TLE duration");
                ok &= CheckNear((BeijingMjd(sampled[0].stStart)-UtcMjd(narrowPeriods[shapeIndex][0].stStart))*86400.0,0,0.02,
                                "Satellite sampled Beijing entry and TLE UTC entry denote same instant");
                ok &= CheckNear((BeijingMjd(sampled[0].stEnd)-UtcMjd(narrowPeriods[shapeIndex][0].stEnd))*86400.0,0,0.02,
                                "Satellite sampled Beijing exit and TLE UTC exit denote same instant");
            }
        }
    }
    const BJTime clipStart(2000,6,28,2,49,59,0),clipEnd(2000,6,28,2,50,1,0);
    const Pos fixedAttitude={0.03,0.07,-0.02};
    const double fixedHalfAngle=10*DD2R;
    const std::vector<Period> pointed=VisiblePeriod(passStart,passEnd,visibleTle,station,Rota_PRY,
                                                   fixedAttitude,fixedHalfAngle,fixedHalfAngle,eRectangle);
    const std::vector<Period> unpointed=SampleTleVisibility(eRectangle,fixedHalfAngle);
    ok &= Check(pointed.size()==1 && unpointed.size()==1,"Satellite fixed-attitude ground passage fixture");
    if(pointed.size()==1 && unpointed.size()==1)
    {
        const double entry=UtcMjd(pointed[0].stStart),exit=UtcMjd(pointed[0].stEnd);
        ok &= Check(std::fabs(entry-UtcMjd(unpointed[0].stStart))*86400>0.1 ||
                    std::fabs(exit-UtcMjd(unpointed[0].stEnd))*86400>0.1,
                    "Satellite fixed attitude changes ground passage boundaries");
        Math::CVector stationXyz;
        const bool stationReady=GisMath::LBH2XYZ(Math::CVector(station.dX*DD2R,station.dY*DD2R,station.dZ),stationXyz);
        ok &= Check(stationReady && stationXyz.Size()==3,"Satellite fixed-attitude station Cartesian fixture");
        const auto stateAt=[&](double instant,PV& state) {
            SatellitePos point;
            const BJTime calendar=BeijingCalendar(instant);
            const bool propagated=SGP4(calendar,calendar,1000,near1,near2,point);
            if(!propagated || point.vECF.size()!=1) return false;
            state=point.vECF[0];
            return true;
        };
        for(double instant:{entry-1/86400.0,(entry+exit)/2,exit+1/86400.0})
        {
            PV state{};
            const bool propagated=stateAt(instant,state);
            ok &= Check(propagated,"Satellite fixed-attitude instantaneous state fixture");
            if(propagated && stationReady && stationXyz.Size()==3)
            {
                ok &= Check(RectangleVisible(state,Pos{stationXyz(0),stationXyz(1),stationXyz(2)},
                                            fixedAttitude,fixedHalfAngle,fixedHalfAngle,Rota_PRY)==(instant>entry && instant<exit),
                            "Satellite ground period agrees with instantaneous fixed-attitude visibility");
                if(instant>entry && instant<exit)
                {
                    const Pos ground={stationXyz(0),stationXyz(1),stationXyz(2)};
                    PV invalidState=state;
                    invalidState.stV.dX=std::numeric_limits<double>::quiet_NaN();
                    ok &= Check(!RectangleVisible(invalidState,ground,fixedAttitude,fixedHalfAngle,fixedHalfAngle,Rota_PRY),
                                "Satellite ground field of view rejects nonfinite velocity");
                }
            }
        }
        ok &= Check(pointed[0].vLLa.size()==4,"Satellite fixed-attitude entry and exit footprints populated");
        for(int endpoint=0;endpoint<2;++endpoint)
        {
            PV state{};
            const bool propagated=stateAt(endpoint==0 ? entry : exit,state);
            ok &= Check(propagated,"Satellite fixed-attitude footprint state fixture");
            if(!propagated || pointed[0].vLLa.size()!=4) continue;
            const Math::CMatrix attitude=Math::CYPRAngle::CreateMatrix(fixedAttitude.dX,fixedAttitude.dY,fixedAttitude.dZ,Math::PRY);
            const std::vector<Pos> hits=Intersect(state,attitude,
                std::vector<Pos>{{0,std::tan(fixedHalfAngle),1},{0,-std::tan(fixedHalfAngle),1}});
            ok &= Check(hits.size()==2,"Satellite public fixed-attitude footprint rays hit Earth");
            if(hits.size()==2) for(int side=0;side<2;++side)
            {
                const Pos& actual=pointed[0].vLLa[endpoint==0 ? (side==0 ? 0 : 3) : (side==0 ? 1 : 2)];
                ok &= CheckNear(actual.dX,hits[side].dX,1e-4,"Satellite fixed-attitude endpoint footprint longitude direction");
                ok &= CheckNear(actual.dY,hits[side].dY,1e-4,"Satellite fixed-attitude endpoint footprint latitude direction");
                ok &= CheckNear(actual.dZ,hits[side].dZ,0.05,"Satellite fixed-attitude endpoint footprint surface height");
            }
        }
    }
    const std::vector<Period> clipped=VisiblePeriod(clipStart,clipEnd,visibleTle,station,Rota_PRY,
                                                     zeroAttitude,10*DD2R,10*DD2R,eEllipse);
    ok &= Check(clipped.size()==1,"Satellite clipped visibility interval retained");
    if(clipped.size()==1)
    {
        ok &= CheckNear(clipped[0].dDurationTime,2.0,0.01,"Satellite visibility clipped to requested endpoints");
        ok &= CheckNear((UtcMjd(clipped[0].stStart)-BeijingMjd(clipStart))*86400,0,0.002,
                        "Satellite TLE clipped start endpoint remains UTC");
        ok &= CheckNear((UtcMjd(clipped[0].stEnd)-BeijingMjd(clipEnd))*86400,0,0.002,
                        "Satellite TLE clipped end endpoint remains UTC");
    }
    return ok;
}

bool ToolkitRegression()
{
    bool ok=true;
    GisMath::InitGis(GisMath::WGS_84);
    const double base=60000.0;
    const Pos zero={0,0,0},ground={0,0,0};
    const PV eye={{7000000,0,0},{0,7500,0}};
    ok &= Check(EllipseVisible(eye,Pos{6378137,0,0},zero,10*DD2R,DPI/2,Rota_PRY),
                "Toolkit legacy single-point ellipse accepts right-angle vertical half angle on center line");
    ok &= Check(IntersectCircle(eye,zero,Rota_PRY,0,10*DD2R).empty() &&
                IntersectRectangle(eye,zero,Rota_PRY,10*DD2R,DPI/2).empty(),
                "Toolkit footprint interfaces reject zero and right-angle half angles");
    const PV target={{6800000,0,0},{0,7400,0}};
    const PV original={{7000000,0,0},{100,7200,1300}};
    const double turn=0.23,speed=std::sqrt(100.0*100+7200.0*7200+1300.0*1300);
    const double tangentialSpeed=std::sqrt(7200.0*7200+1300.0*1300);
    const Kepler inserted=InsertOribit(original,turn);
    const Math::CVector state=KeplerState(inserted);
    ok &= Check(state.Size()==6,"Toolkit PV insert orbit returns reconstructible elements");
    if(state.Size()==6)
    {
        const double expected[]={7000000,0,0,0,
            speed*(7200*std::cos(turn)+1300*std::sin(turn))/tangentialSpeed,
            speed*(1300*std::cos(turn)-7200*std::sin(turn))/tangentialSpeed};
        for(int i=0;i<6;++i)
            ok &= CheckNear(state(i),expected[i],i<3?1e-4:1e-5,"Toolkit PV insert preserves crossing position and turns tangential velocity");
        ok &= CheckNear(state.slice(3,5).Length(),speed,1e-5,"Toolkit PV insert preserves velocity magnitude");
    }
    ok &= Check(inserted.stEpoch.nYear==0 && inserted.stEpoch.uMonth==0 && inserted.stEpoch.uDay==0 &&
                inserted.stEpoch.uHour==0 && inserted.stEpoch.uMinute==0 && inserted.stEpoch.uSecond==0 && inserted.stEpoch.uMSecond==0,
                "Toolkit epoch-free PV insert leaves epoch empty");
    Satellite_Element sameEpoch{};
    sameEpoch.elemType=SAT_PV;
    sameEpoch.stSatPV.stEpoch=BJTime(2023,2,25,8,0,0,0);
    sameEpoch.stSatPV.stPV=original;
    const Kepler dated=InsertOribit(sameEpoch,turn,sameEpoch.stSatPV.stEpoch);
    const Math::CVector datedState=KeplerState(dated);
    ok &= Check(datedState.Size()==6 && state.Size()==6,"Toolkit PV insert agrees with dated SAT_PV overload");
    if(datedState.Size()==6 && state.Size()==6)
        for(int i=0;i<6;++i) ok &= CheckNear(datedState(i),state(i),i<3?1e-4:1e-5,"Toolkit PV insert same-epoch overload state");
    const double nan=std::numeric_limits<double>::quiet_NaN();
    const PV invalidStates[]={PV{},{{7000000,0,0},{0,0,0}},{{7000000,0,0},{7500,0,0}},{{nan,0,0},{0,7500,0}}};
    for(const PV& invalid:invalidStates)
    {
        const Kepler rejected=InsertOribit(invalid,turn);
        ok &= Check(rejected.dA==0 && rejected.dE==0 && rejected.dI==0 && rejected.dRAAN==0 && rejected.dW==0 && rejected.dMA==0,
                    "Toolkit PV insert rejects zero collinear and nonfinite states");
    }
    ok &= Check(InsertOribit(original,nan).dA==0,"Toolkit PV insert rejects nonfinite turn angle");
    // Only populate the frame consumed by each API; vTimes, rather than uStepMs,
    // describes these deliberately asynchronous and nonuniform UTC grids.
    const auto track=[base](const std::vector<double>& seconds,const std::vector<PV>& states,bool inertial)
    {
        SatellitePos result{};
        for(double second:seconds) result.vTimes.push_back(base+second/86400.0);
        if(!seconds.empty())
        {
            result.stStart=BeijingCalendar(result.vTimes.front());
            result.stEnd=BeijingCalendar(result.vTimes.back());
        }
        if(inertial) result.vJ2000=states;
        else result.vECF=states;
        return result;
    };
    const SatellitePos eyes=track({0.125,4.125,8.125,12.125},{eye,eye,eye,eye},true);
    SatellitePos targets=track({2.125,6.125,10.125},{target,target,target},true);
    const float cone=static_cast<float>(30*DD2R);
    ok &= CheckSinglePeriod(VisiblePeriod(eyes,targets,cone),base,2.125,10.125,
                            "Toolkit intersatellite asynchronous overlap uses J2000 and Beijing periods");
    targets.vJ2000.front().stP.dY=-200000;
    targets.vJ2000.back().stP.dY=200000;
    const double coneCrossing=200000*std::tan(cone)/50000;
    ok &= CheckSinglePeriod(VisiblePeriod(eyes,targets,cone),base,6.125-coneCrossing,6.125+coneCrossing,
                            "Toolkit intersatellite interpolated entry and exit");
    SatellitePos blocked=track({2.125,10.125},{{{-7000000,0,0},{0,7400,0}},{{-7000000,0,0},{0,7400,0}}},true);
    ok &= Check(VisiblePeriod(eyes,blocked,cone).empty(),"Toolkit intersatellite Earth occultation");
    const SatellitePos separate=track({20.125,21.125},{target,target},true);
    ok &= Check(VisiblePeriod(eyes,separate,cone).empty(),"Toolkit intersatellite disjoint grids");
    SatellitePos bad=eyes;
    bad.vTimes[1]=bad.vTimes[0];
    ok &= Check(VisiblePeriod(bad,targets,cone).empty(),"Toolkit intersatellite duplicate timestamps rejected");
    bad=targets; std::reverse(bad.vTimes.begin(),bad.vTimes.end());
    ok &= Check(VisiblePeriod(eyes,bad,cone).empty(),"Toolkit intersatellite decreasing timestamps rejected");
    bad=targets; bad.vTimes[1]=std::numeric_limits<double>::quiet_NaN();
    ok &= Check(VisiblePeriod(eyes,bad,cone).empty(),"Toolkit intersatellite nonfinite timestamp rejected");
    bad=targets; bad.vJ2000.pop_back();
    ok &= Check(VisiblePeriod(eyes,bad,cone).empty() && VisiblePeriod(eyes,targets,0).empty(),
                "Toolkit intersatellite invalid samples and cone rejected");

    const double radius=6378137.0,height=500000.0,r=radius+height;
    const PV nadir={{r,0,0},{0,7500,0}};
    PV before=nadir,after=nadir;
    before.stP.dY=-300000; after.stP.dY=300000;
    const SatellitePos passage=track({0.125,10.125,20.125},{before,nadir,after},false);
    const SatellitePos shortPassage=track({0.125,20.125},{before,after},false);
    const float halfAngle=static_cast<float>(10*DD2R);
    const double tangent=std::tan(halfAngle);
    // For P=(r,y,0), ground=(a,0,0), tan(off-axis)=a*abs(y)/(r*h+y*y).
    const double edgeY=2*tangent*r*height/(radius+std::sqrt(radius*radius-4*tangent*tangent*r*height));
    const double enter=10.125-edgeY/30000,leave=10.125+edgeY/30000;
    PV clippedFirst=nadir,clippedLast=nadir;
    clippedFirst.stP.dY=30000*(8.375-10.125);
    clippedLast.stP.dY=30000*(15.875-10.125);
    const SatellitePos clipped=track({8.375,10.125,15.875},{clippedFirst,nadir,clippedLast},false);
    const SatellitePos full=track({0.125,20.125},{nadir,nadir},false);
    const Pos corner={0.012,0.012,0};
    Math::CVector cornerXYZ;
    ok &= Check(GisMath::LBH2XYZ(Math::CVector(corner.dX,corner.dY,corner.dZ),cornerXYZ),
                "Toolkit ground corner setup");
    if(cornerXYZ.Size()==3)
    {
        const Pos point={cornerXYZ(0),cornerXYZ(1),cornerXYZ(2)};
        ok &= Check(RectangleVisible(nadir,point,zero,halfAngle,halfAngle,Rota_PRY) &&
                    !EllipseVisible(nadir,point,zero,halfAngle,halfAngle,Rota_PRY),
                    "Toolkit ground corner lies only in rectangular field");
    }
    for(int rectangle=0;rectangle<2;++rectangle)
    {
        const auto periods=[&](const SatellitePos& samples,const Pos& point,float angle)
        {
            return rectangle ? IntersectRectangle(samples,point,angle,angle) : IntersectCircle(samples,point,angle);
        };
        ok &= CheckSinglePeriod(periods(passage,ground,halfAngle),base,enter,leave,
                                "Toolkit ground passage interpolates millisecond boundaries");
        ok &= CheckSinglePeriod(periods(shortPassage,ground,halfAngle),base,enter,leave,
                                "Toolkit ground passage finds short interval between two invisible endpoints");
        ok &= CheckSinglePeriod(periods(full,ground,halfAngle),base,0.125,20.125,
                                "Toolkit ground passage keeps complete interval");
        ok &= CheckSinglePeriod(periods(clipped,ground,halfAngle),base,8.375,leave,
                                "Toolkit ground passage clips at first sample");
        const std::vector<Period> cornerPeriods=periods(full,corner,halfAngle);
        if(rectangle) ok &= CheckSinglePeriod(cornerPeriods,base,0.125,20.125,"Toolkit rectangular corner passage");
        else ok &= Check(cornerPeriods.empty(),"Toolkit circular field excludes rectangle corner");
        bad=passage; bad.vECF.pop_back();
        ok &= Check(periods(bad,ground,halfAngle).empty(),"Toolkit ground passage mismatched arrays rejected");
        bad=passage; bad.vTimes[1]=bad.vTimes[0];
        ok &= Check(periods(bad,ground,halfAngle).empty(),"Toolkit ground passage invalid time axis rejected");
        bad=passage; bad.vECF[1].stP.dX=std::numeric_limits<double>::quiet_NaN();
        ok &= Check(periods(bad,ground,halfAngle).empty() && periods(SatellitePos{},ground,halfAngle).empty() &&
                    periods(full,ground,0).empty(),"Toolkit ground passage invalid data rejected");
        ok &= Check(periods(full,Pos{DPI,0,0},halfAngle).empty(),"Toolkit ground passage rejects occulted point");
    }

    // Check the returned surface and projected boundary through public geometry,
    // accepting either winding and any starting corner.
    const auto footprint=[&](const std::vector<Pos>& points,const Pos& attitude,double horizontal,double vertical)
    {
        bool valid=points.size()>=3;
        const Math::CMatrix rotation=Math::CYPRAngle::CreateMatrix(attitude.dX,attitude.dY,attitude.dZ,Math::PRY)*CalSatMatrix(nadir);
        std::vector<Math::CVector> projected;
        for(const Pos& point:points)
        {
            Math::CVector xyz;
            if(!std::isfinite(point.dX) || !std::isfinite(point.dY) || !Near(point.dZ,0,0.05) ||
               std::fabs(point.dX)>180 || std::fabs(point.dY)>90 ||
               !GisMath::LBH2XYZ(Math::CVector(point.dX*DD2R,point.dY*DD2R,point.dZ),xyz))
                return false;
            const Math::CVector ray=xyz-Math::CVector(r,0,0),local=rotation*ray;
            if(local(2)<=0) return false;
            const double x=local(0)/local(2),y=local(1)/local(2);
            valid &= std::fabs(x)<=std::tan(horizontal)+1e-6 && std::fabs(y)<=std::tan(vertical)+1e-6;
            const Math::CVector normal(std::cos(point.dY*DD2R)*std::cos(point.dX*DD2R),
                                       std::cos(point.dY*DD2R)*std::sin(point.dX*DD2R),std::sin(point.dY*DD2R));
            valid &= Math::CVecMat::Dot(-ray,normal)>=-2; // visible surface, including tangent points
            projected.push_back(Math::CVector(x,y,0));
        }
        double winding=0;
        for(size_t i=0;i<projected.size();++i)
        {
            const Math::CVector a=projected[(i+1)%projected.size()]-projected[i];
            const Math::CVector b=projected[(i+2)%projected.size()]-projected[(i+1)%projected.size()];
            const double turn=a(0)*b(1)-a(1)*b(0);
            if(std::fabs(turn)>1e-10)
            {
                if(winding==0) winding=turn;
                valid &= turn*winding>0;
            }
        }
        return valid && winding!=0;
    };
    const double horizontal=10*DD2R,vertical=6*DD2R;
    const std::vector<Pos> rays={{-std::tan(horizontal),-std::tan(vertical),1},
        {std::tan(horizontal),-std::tan(vertical),1},{std::tan(horizontal),std::tan(vertical),1},
        {-std::tan(horizontal),std::tan(vertical),1}};
    const Pos attitudes[]={zero,{0,15*DD2R,0}};
    for(GisMath::ELLIPSOID ellipsoid:{GisMath::WGS_84,GisMath::BJ_54,GisMath::WGS_72})
    {
        GisMath::InitGis(ellipsoid);
        for(const Pos& attitude:attitudes)
        {
            const std::vector<Pos> actual=IntersectRectangle(nadir,attitude,Rota_PRY,horizontal,vertical);
            const std::vector<Pos> expected=Intersect(nadir,Math::CYPRAngle::CreateMatrix(attitude.dX,attitude.dY,attitude.dZ,Math::PRY),rays);
            bool corners=actual.size()>=4 && expected.size()==4;
            for(const Pos& point:expected)
            {
                int matches=0;
                for(const Pos& found:actual)
                    if(Near(found.dX,point.dX,1e-7) && Near(found.dY,point.dY,1e-7) && Near(found.dZ,point.dZ,0.05)) ++matches;
                corners &= matches==1;
            }
            const Math::CMatrix rotation=Math::CYPRAngle::CreateMatrix(attitude.dX,attitude.dY,attitude.dZ,Math::PRY)*CalSatMatrix(nadir);
            for(const Pos& point:actual)
            {
                Math::CVector xyz;
                if(!GisMath::LBH2XYZ(Math::CVector(point.dX*DD2R,point.dY*DD2R,point.dZ),xyz))
                {
                    corners=false;
                    continue;
                }
                const Math::CVector local=rotation*(xyz-Math::CVector(r,0,0));
                corners &= local(2)>0 && (Near(std::fabs(local(0)/local(2)),std::tan(horizontal),1e-6) ||
                                         Near(std::fabs(local(1)/local(2)),std::tan(vertical),1e-6));
            }
            ok &= Check(corners && footprint(actual,attitude,horizontal,vertical),
                        "Toolkit rectangular footprint includes four corners once and ordered edge points with attitude");
        }
        }
    GisMath::InitGis(GisMath::WGS_84);
    const std::vector<Pos> ellipse=IntersectCircle(nadir,zero,Rota_PRY,horizontal,vertical);
    ok &= Check(footprint(ellipse,zero,horizontal,vertical),
                "Toolkit elliptical footprint spans two dimensions rather than a cos-cos line");
    const Pos ellipseAttitude={0.03,0.07,-0.02};
    std::vector<Pos> ellipseRays;
    // Preserve the public interface's historical accumulated one-degree steps.
    for(double angle=0;angle<D2PI;angle+=DD2R)
        ellipseRays.push_back(Pos{std::tan(horizontal)*std::cos(angle),std::tan(vertical)*std::sin(angle),1});
    const std::vector<Pos> pointedEllipse=IntersectCircle(nadir,ellipseAttitude,Rota_PRY,horizontal,vertical);
    const std::vector<Pos> independentEllipse=Intersect(nadir,
        Math::CYPRAngle::CreateMatrix(ellipseAttitude.dX,ellipseAttitude.dY,ellipseAttitude.dZ,Math::PRY),ellipseRays);
    ok &= Check(pointedEllipse.size()==ellipseRays.size() && independentEllipse.size()==ellipseRays.size(),
                "Toolkit nonzero-attitude ellipse retains all historical boundary samples");
    if(pointedEllipse.size()==independentEllipse.size()) for(size_t point=0;point<pointedEllipse.size();++point)
    {
        ok &= CheckNear(pointedEllipse[point].dX,independentEllipse[point].dX,1e-10,"Toolkit ellipse boundary longitude ordered ray comparison");
        ok &= CheckNear(pointedEllipse[point].dY,independentEllipse[point].dY,1e-10,"Toolkit ellipse boundary latitude ordered ray comparison");
        ok &= CheckNear(pointedEllipse[point].dZ,independentEllipse[point].dZ,1e-6,"Toolkit ellipse boundary height ordered ray comparison");
    }
    ok &= Check(IntersectRectangle(nadir,Pos{0,DPI,0},Rota_PRY,horizontal,vertical).empty(),
                "Toolkit rectangular footprint pointing away from Earth");
    const Pos limbAttitude={0,70*DD2R,0};
    const std::vector<Pos> partial=IntersectRectangle(nadir,limbAttitude,Rota_PRY,8*DD2R,8*DD2R);
    bool tangentPoint=false;
    for(const Pos& point:partial)
    {
        Math::CVector xyz;
        if(GisMath::LBH2XYZ(Math::CVector(point.dX*DD2R,point.dY*DD2R,point.dZ),xyz))
        {
            const Math::CVector normal(std::cos(point.dY*DD2R)*std::cos(point.dX*DD2R),
                                      std::cos(point.dY*DD2R)*std::sin(point.dX*DD2R),std::sin(point.dY*DD2R));
            tangentPoint |= std::fabs(Math::CVecMat::Dot(Math::CVector(r,0,0)-xyz,normal))<2;
        }
    }
    ok &= Check(footprint(partial,limbAttitude,8*DD2R,8*DD2R) && tangentPoint,
                "Toolkit rectangular footprint clips partially at ellipsoid horizon");
    const std::vector<Pos> wholeLimb=IntersectRectangle(nadir,zero,Rota_PRY,80*DD2R,80*DD2R);
    double minLon=180,maxLon=-180,minLat=90,maxLat=-90;
    for(const Pos& point:wholeLimb)
    {
        minLon=std::min(minLon,point.dX); maxLon=std::max(maxLon,point.dX);
        minLat=std::min(minLat,point.dY); maxLat=std::max(maxLat,point.dY);
    }
    ok &= Check(footprint(wholeLimb,zero,80*DD2R,80*DD2R) && minLon<-20 && maxLon>20 && minLat<-20 && maxLat>20,
                "Toolkit rectangular footprint retains entire horizon when all four corner rays miss");
    const BJTime solarStart(2023,2,25,0,0,0,0),solarEnd(2023,2,26,0,0,0,0);
    ok &= Check(SolarAltitude(solarStart,solarEnd,static_cast<float>(10*DD2R),static_cast<float>(30*DD2R),Pos{120*DD2R,0,0}).empty(),
                "Toolkit SolarAltitude without initialized JPL returns empty");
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
    Aerospace::BulletinB interpolated;
    ok &= Check(Aerospace::CIRESInfo::GetInstance()->GetBulletinB(51544.5,interpolated),"Satellite IERS half-day interpolation available");
    ok &= CheckNear(interpolated.dPX,0.0433575,1e-10,"Satellite IERS interpolated polar X");
    ok &= CheckNear(interpolated.dPY,0.37761125,1e-10,"Satellite IERS interpolated polar Y");
    ok &= CheckNear(interpolated.dUT1_UTC,0.355053875,1e-10,"Satellite IERS interpolated UT1");
    interpolated.dPX=1; interpolated.dPY=2; interpolated.dUT1_UTC=3;
    ok &= Check(!Aerospace::CIRESInfo::GetInstance()->GetBulletinB(-1,interpolated) &&
                interpolated.dPX==0 && interpolated.dPY==0 && interpolated.dUT1_UTC==0,
                "Satellite failed IERS lookup clears all output fields");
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
    const Math::CVector sameBody=Aerospace::CJPLEphemeris::GetInstance()->GetPos(time.GetTT(),Aerospace::Earth,Aerospace::Earth);
    ok &= Check(sameBody.Size()==3 && sameBody(0)==0 && sameBody(1)==0 && sameBody(2)==0,
                "Satellite JPL initialized same-body position is a three-component zero vector");
    if(sun.Size()==3) ok &= Check(Math::CVecMat::Norm(sun)>1.4e11 && Math::CVecMat::Norm(sun)<1.6e11,"Satellite Sun distance magnitude");
    if(moon.Size()==3) ok &= Check(Math::CVecMat::Norm(moon)>3.0e8 && Math::CVecMat::Norm(moon)<4.5e8,"Satellite Moon distance magnitude");
    ok &= Check(Aerospace::CJPLEphemeris::GetInstance()->GetSunPos(1e8).IsEmpty(),
                "Satellite JPL rejects epoch outside ephemeris coverage");
    ok &= Check(Aerospace::CJPLEphemeris::GetInstance()->GetSunPos(time.GetTT()).Size()==3,
                "Satellite JPL normal query recovers after out-of-range epoch");
    const double queryMjd[]={51544.0,53000.0,54000.0,55000.0};
    Math::CVector expectedSun[4],expectedMoon[4],parallelSun[4],parallelMoon[4];
    Aerospace::BulletinB expectedIers[4],parallelIers[4];
    bool parallelIersFound[4]={false,false,false,false};
    double expectedDensity[4]={0,0,0,0},parallelDensity[4]={0,0,0,0};
    std::atomic<bool> dataConcurrentOk(true);
    bool densityCompared[4]={false,false,false,false};
    const auto validJplPosition=[](const Math::CVector& value,const Math::CVector& expected)
    {
        if(value.IsEmpty()) return true;
        if(value.Size()!=3 || expected.Size()!=3) return false;
        for(int axis=0;axis<3;++axis)
            if(!std::isfinite(value(axis)) || !std::isfinite(expected(axis)) ||
               std::fabs(value(axis)-expected(axis))>1e-3) return false;
        return true;
    };
    for(int i=0;i<4;++i)
    {
        const Aerospace::CTimeSys queryTime(Aerospace::CDate(queryMjd[i],Aerospace::UTC));
        expectedSun[i]=Aerospace::CJPLEphemeris::GetInstance()->GetSunPos(queryTime.GetTT());
        expectedMoon[i]=Aerospace::CJPLEphemeris::GetInstance()->GetMoonPos(queryTime.GetTT());
        ok &= Check(Aerospace::CIRESInfo::GetInstance()->GetBulletinB(queryMjd[i],expectedIers[i]),
                    "Satellite IERS concurrent query reference setup");
        Math::CVector position(6778137.0+i*100000.0,1000.0*i,-500.0*i);
        expectedDensity[i]=Physical::CAtmosphere::GetDensity(queryMjd[i],position,expectedSun[i],NRLMSISE2000);
    }
    std::vector<std::thread> dataWorkers;
    std::atomic<bool> dataGo(false);
    for(int worker=0;worker<4;++worker)
        dataWorkers.push_back(std::thread([&,worker]() {
            while(!dataGo.load()) std::this_thread::yield();
            const int i=3-worker;
            for(int pass=0;pass<64;++pass)
            {
                const Aerospace::CTimeSys queryTime(Aerospace::CDate(queryMjd[i],Aerospace::UTC));
                parallelSun[i]=Aerospace::CJPLEphemeris::GetInstance()->GetSunPos(queryTime.GetTT());
                parallelMoon[i]=Aerospace::CJPLEphemeris::GetInstance()->GetMoonPos(queryTime.GetTT());
                parallelIersFound[i]=Aerospace::CIRESInfo::GetInstance()->GetBulletinB(queryMjd[i],parallelIers[i]);
                bool valid=parallelSun[i].Size()==3 && parallelMoon[i].Size()==3 &&
                           validJplPosition(parallelSun[i],expectedSun[i]) &&
                           validJplPosition(parallelMoon[i],expectedMoon[i]) && parallelIersFound[i] &&
                           std::fabs(parallelIers[i].dUT1_UTC-expectedIers[i].dUT1_UTC)<=1e-12;
                Math::CVector position(6778137.0+i*100000.0,1000.0*i,-500.0*i);
                parallelDensity[i]=Physical::CAtmosphere::GetDensity(queryMjd[i],position,parallelSun[i],NRLMSISE2000);
                densityCompared[i]=true;
                valid &= std::isfinite(parallelDensity[i]) && parallelDensity[i]>0.0 &&
                         std::fabs(parallelDensity[i]-expectedDensity[i])<=std::fabs(expectedDensity[i])*1e-10;
                if(!valid)
                    dataConcurrentOk.store(false);
            }
        }));
    std::atomic<bool> iersReloadOk(false);
    dataWorkers.push_back(std::thread([&]() {
        while(!dataGo.load()) std::this_thread::yield();
        iersReloadOk.store(Aerospace::CIRESInfo::GetInstance()->Init(root+"/Data/STKData/finals2000A.data"));
    }));
    dataGo.store(true);
    for(size_t worker=0;worker<dataWorkers.size();++worker) dataWorkers[worker].join();
    ok &= Check(iersReloadOk.load(),"Satellite IERS reload overlaps concurrent readers successfully");
    ok &= Check(dataConcurrentOk.load(),"Satellite concurrent JPL/IERS/NRLMSISE repeated queries agree with serial");
    for(int i=0;i<4;++i)
    {
        ok &= Check(densityCompared[i],"Satellite concurrent NRLMSISE covers each input");
        ok &= Check(parallelSun[i].Size()==3 && parallelMoon[i].Size()==3,
                    "Satellite concurrent JPL cross-cache positions");
        if(expectedSun[i].Size()==3 && parallelSun[i].Size()==3)
            for(int axis=0;axis<3;++axis)
                ok &= CheckNear(parallelSun[i](axis),expectedSun[i](axis),1e-3,"Satellite concurrent JPL Sun agrees with serial");
        if(expectedMoon[i].Size()==3 && parallelMoon[i].Size()==3)
            for(int axis=0;axis<3;++axis)
                ok &= CheckNear(parallelMoon[i](axis),expectedMoon[i](axis),1e-3,"Satellite concurrent JPL Moon agrees with serial");
        ok &= Check(parallelIersFound[i],"Satellite concurrent IERS query succeeds");
        if(parallelIersFound[i])
            ok &= CheckNear(parallelIers[i].dUT1_UTC,expectedIers[i].dUT1_UTC,1e-12,
                            "Satellite concurrent IERS query agrees with serial");
        if(densityCompared[i])
            ok &= Check(std::isfinite(parallelDensity[i]) && parallelDensity[i]>0.0 &&
                        std::fabs(parallelDensity[i]-expectedDensity[i])<=std::fabs(expectedDensity[i])*1e-10,
                        "Satellite concurrent NRLMSISE inputs agree with serial");
    }
    Aerospace::CJPLEphemeris *retainedJpl=Aerospace::CJPLEphemeris::GetInstance();
    std::atomic<bool> raceGo(false),raceReady(false),closeReopenOk(false),raceResultsValid(true);
    std::atomic<unsigned int> completeRaceResults(0);
    std::vector<std::thread> jplRaceWorkers;
    for(int worker=0;worker<4;++worker)
        jplRaceWorkers.push_back(std::thread([&,worker]() {
            while(!raceGo.load()) std::this_thread::yield();
            for(int pass=0;pass<64;++pass)
            {
                const Math::CVector concurrentSun=retainedJpl->GetSunPos(time.GetTT());
                const Math::CVector concurrentMoon=retainedJpl->GetMoonPos(time.GetTT());
                if(!validJplPosition(concurrentSun,sun) || !validJplPosition(concurrentMoon,moon))
                    raceResultsValid.store(false);
                if(concurrentSun.Size()==3 && concurrentMoon.Size()==3) completeRaceResults.fetch_add(1);
                if(worker==0 && pass==0) raceReady.store(true);
            }
        }));
    jplRaceWorkers.push_back(std::thread([&]() {
        while(!raceGo.load()) std::this_thread::yield();
        while(!raceReady.load()) std::this_thread::yield();
        CloseSatelliteToolKit();
        std::string reopenError;
        closeReopenOk.store(InitSatelliteToolKit(root,reopenError));
    }));
    raceGo.store(true);
    for(size_t worker=0;worker<jplRaceWorkers.size();++worker) jplRaceWorkers[worker].join();
    ok &= Check(raceResultsValid.load(),"Satellite JPL query/close race returns only empty or complete correct positions");
    ok &= Check(completeRaceResults.load()>0,"Satellite JPL query/close race includes complete positions");
    ok &= Check(closeReopenOk.load(),"Satellite JPL close and reopen races with queries successfully");
    ok &= Check(retainedJpl->GetSunPos(time.GetTT()).Size()==3,
                "Satellite retained JPL instance recovers after concurrent reopen");

    const BJTime solarStart(2023,2,25,0,0,0,0),solarEnd(2023,2,26,0,0,0,0);
    const Pos solarGround={120*DD2R,0,0};
    const float minimum=static_cast<float>(10*DD2R),maximum=static_cast<float>(30*DD2R);
    const double solarBase=BeijingMjd(solarStart);
    const std::vector<Period> solar=SolarAltitude(solarStart,solarEnd,minimum,maximum,solarGround);
    ok &= Check(solar.size()==2,"Toolkit SolarAltitude nonzero lower and upper limits produce morning and evening intervals");
    if(solar.size()==2)
    {
        double starts[2],ends[2];
        for(int i=0;i<2;++i)
        {
            starts[i]=(BeijingMjd(solar[i].stStart)-solarBase)*86400.0;
            ends[i]=(BeijingMjd(solar[i].stEnd)-solarBase)*86400.0;
            ok &= Check(starts[i]>=0 && ends[i]<=86400 && starts[i]<ends[i],
                        "Toolkit SolarAltitude intervals ordered within requested Beijing day");
            ok &= CheckNear(solar[i].dDurationTime,ends[i]-starts[i],0.003,
                            "Toolkit SolarAltitude duration agrees with millisecond calendars");
            ok &= CheckNear(CalSolarAltitude(solar[i].stStart,solarGround),i==0?minimum:maximum,2e-6,
                            "Toolkit SolarAltitude entry boundary matches scalar altitude");
            ok &= CheckNear(CalSolarAltitude(solar[i].stEnd,solarGround),i==0?maximum:minimum,2e-6,
                            "Toolkit SolarAltitude exit boundary matches scalar altitude");
            const double middle=CalSolarAltitude(BeijingCalendar(solarBase+(starts[i]+ends[i])/2/86400.0),solarGround);
            ok &= Check(middle>minimum && middle<maximum,"Toolkit SolarAltitude interior satisfies both limits");
        }
        ok &= Check(ends[0]<starts[1] &&
                    CalSolarAltitude(BeijingCalendar(solarBase+(ends[0]+starts[1])/2/86400.0),solarGround)>maximum,
                    "Toolkit SolarAltitude midday gap exceeds upper limit");
        const BJTime clipStart=BeijingCalendar(solarBase+(starts[0]+ends[0])/2/86400.0);
        const BJTime clipEnd=BeijingCalendar(solarBase+(starts[1]+ends[1])/2/86400.0);
        const std::vector<Period> clip=SolarAltitude(clipStart,clipEnd,minimum,maximum,solarGround);
        ok &= Check(clip.size()==2,"Toolkit SolarAltitude preserves both clipped intervals");
        if(clip.size()==2)
        {
            ok &= CheckPeriod(clip[0],solarBase,(BeijingMjd(clipStart)-solarBase)*86400.0,ends[0],
                              "Toolkit SolarAltitude clips morning start");
            ok &= CheckPeriod(clip[1],solarBase,starts[1],(BeijingMjd(clipEnd)-solarBase)*86400.0,
                              "Toolkit SolarAltitude clips evening end");
        }
    }
    ok &= Check(SolarAltitude(solarEnd,solarStart,minimum,maximum,solarGround).empty() &&
                SolarAltitude(BJTime(2023,13,25,0,0,0,0),solarEnd,minimum,maximum,solarGround).empty(),
                "Toolkit SolarAltitude rejects reversed and invalid calendars");
    ok &= Check(SolarAltitude(solarStart,solarEnd,maximum,minimum,solarGround).empty() &&
                SolarAltitude(solarStart,solarEnd,-minimum,maximum,solarGround).empty() &&
                SolarAltitude(solarStart,solarEnd,minimum,static_cast<float>(DPI),solarGround).empty(),
                "Toolkit SolarAltitude rejects invalid altitude limits");
    ok &= Check(SolarAltitude(solarStart,solarEnd,minimum,maximum,
                             Pos{std::numeric_limits<double>::quiet_NaN(),0,0}).empty(),
                "Toolkit SolarAltitude rejects invalid geographic input");
    ok &= Check(SolarAltitude(BJTime(30000,1,1,0,0,0,0),BJTime(30000,1,1,0,1,0,0),
                             minimum,maximum,solarGround).empty(),
                "Toolkit SolarAltitude outside ephemeris coverage returns no periods");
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
    const BJTime mixedEpoch=BeijingCalendar(51544.5);
    Aerospace::BulletinB mixedBulletin;
    ok &= Check(Aerospace::CIRESInfo::GetInstance()->GetBulletinB(BeijingMjd(mixedEpoch),mixedBulletin),
                "Satellite mixed PDOP epoch covered by loaded IERS");
    const std::vector<Satellite_Element> mixedSats=CreatePdopMixedConstellation(mixedEpoch);
    ok &= Check(mixedSats.size()==25,"Satellite IERS mixed PDOP fixture");
    ok &= CheckPdopGeometry(mixedSats,mixedEpoch,Pos{-70,40,0});
    if(mixedSats.size()==25)
    {
        std::vector<Satellite_Element> interleaved=mixedSats;
        std::rotate(interleaved.begin()+12,interleaved.end()-1,interleaved.end());
        ok &= Check(interleaved[12].elemType==SAT_TLE,"Satellite mixed PDOP interleaved TLE fixture");
        ok &= CheckPdopGeometry(interleaved,mixedEpoch,Pos{-70,40,0});
    }
    CloseSatelliteToolKit();
    ok &= Check(retainedJpl->GetSunPos(time.GetTT()).IsEmpty(),
                "Satellite retained JPL instance rejects query after close");
    error.clear();
    const bool reopened=InitSatelliteToolKit(root,error);
    ok &= Check(reopened,"Satellite data reopen");
    if(reopened)
        ok &= Check(retainedJpl->GetSunPos(time.GetTT()).Size()==3,
                    "Satellite retained JPL instance recovers after reopen");
    CloseSatelliteToolKit();
    return ok;
}
}

std::vector<Period> SampleTleVisibility(ShapeType shape,double halfAngle)
{
    Satellite_Element tle{}; tle.elemType=SAT_TLE;
    tle.stTLE.sLine1=nearLine1;
    tle.stTLE.sLine2=nearLine2;
    return VisiblePeriod(passStart,passEnd,tle,passStation,Rota_PRY,Pos{0,0,0},halfAngle,halfAngle,shape);
}

std::vector<Satellite_Element> CreatePdopMEOConstellation(const BJTime& epoch)
{
    std::vector<Satellite_Element> satellites;
    Satellite_Element base{};
    base.elemType=SAT_TWOBODY;
    base.stKepler.stEpoch=epoch;
    base.stKepler.dA=26560000.0;
    base.stKepler.dE=0.001;
    base.stKepler.dI=55.0*DD2R;
    for(int i=0;i<24;++i)
    {
        Satellite_Element item=base;
        item.stKepler.dRAAN=D2PI*(i%6)/6.0;
        item.stKepler.dMA=D2PI*(i/6)/4.0+(i%6)*0.11;
        satellites.push_back(item);
    }
    return satellites;
}

std::vector<Satellite_Element> CreatePdopMixedConstellation(const BJTime& epoch)
{
    std::vector<Satellite_Element> satellites=CreatePdopMEOConstellation(epoch);
    double x=0,y=0,z=0;
    GisMath::LBH2XYZ(-70*DD2R,40*DD2R,0,x,y,z);
    for(const Satellite_Element& item:satellites)
    {
        SatellitePos track;
        if(!TwoBody(epoch,epoch,60,item.stKepler,track) || track.vECF.size()!=1 ||
           !IsVisible(track.vECF[0].stP,Pos{x,y,z},5*DD2R)) continue;
        const Kepler& k=item.stKepler;
        const Math::CVector elements(k.dA,k.dE,k.dI,k.dRAAN,k.dW,k.dMA);
        const Aerospace::CDate date(epoch.nYear,epoch.uMonth,epoch.uDay,epoch.uHour,epoch.uMinute,
                                    epoch.uSecond+epoch.uMSecond/1000.0,Aerospace::BJ);
        char lines[2][73]{};
        if(!Satellite::CKepler::Classical2TLE(elements,date.GetJD(),50001,lines)) return {};
        Satellite_Element tle{}; tle.elemType=SAT_TLE;
        tle.stTLE.sLine1=lines[0]; tle.stTLE.sLine2=lines[1];
        satellites.push_back(tle);
        return satellites;
    }
    return {};
}

int RunRegressionTests(const std::string& dataRoot)
{
    bool ok=MathRegression();
    ok=GisRegression() && ok;
    ok=GisOffsetRegression() && ok;
    ok=KeplerRegression() && ok;
    ok=J2KeplerRegression() && ok;
    ok=SatelliteRegression() && ok;
    ok=ToolkitRegression() && ok;
    ok=DataRegression(dataRoot) && ok;
    if(ok) std::cout << "PASS: TestSTK regression\n";
    return ok ? 0 : 1;
}
