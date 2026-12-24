#include <cmath>
#include <Math/MathCommonAlgorithm.h>
#include <Math/VecMat.h>
#include <Satellite/CoorSys.h>
#include <Satellite/TimeSys.h>
#include <Satellite/Kepler.h>
#include "sofa.h"
#include <VersionMathCommon.h>
#include "CommonAlgorithm.h"
#include "EarthRotation.h"
using namespace SatelliteDetail;

using namespace Math;
using namespace Aerospace;
using namespace Satellite;

namespace {
// Resolve the rotation only after checking the vector/output contract.
template<typename Parameter>
bool TransformVectors(const Parameter& parameter, const CVector& input,
                      CVector& output, CMatrix (*rotation)(const Parameter&))
{
    if(!CVecMat::IsValid(input,output))
        return false;
    return CVecMat::CalReault(rotation(parameter),input,output);
}


}

/// 将TEME的矢量旋转到J2000坐标系下
bool CCoorSys::TEME2J2000(const double &dMJD, const CVector &vTeme, CVector &vJ2000)
{
    return TransformVectors(dMJD,vTeme,vJ2000,TEME2J2000);
}

/// 将J2000的矢量旋转到TEME坐标系下
bool CCoorSys::J20002TEME(const double &dMJD, const CVector &vJ2000, CVector &vTeme)
{
    return TransformVectors(dMJD,vJ2000,vTeme,J20002TEME);
}

/// TEME到J2000的旋转矩阵
CMatrix CCoorSys::TEME2J2000(const double &dMJD)
{
    /// 正交矩阵的转置与矩阵的逆相同
    return(CVecMat::Transp(J20002TEME(dMJD)));
}

CMatrix CCoorSys::J20002GCRF()
{
    static const CMatrix tmpMatrix = [] {
        CMatrix tmpMatrix(3,3);
        tmpMatrix(0,0) = tmpMatrix(1,1) = tmpMatrix(2,2) = 1.0;

        tmpMatrix(0,1) = tmpMatrix(1,0) = -0.000274e-8;
        tmpMatrix(0,2) = tmpMatrix(2,0) = -9.790527e-8;
        tmpMatrix(1,2) = tmpMatrix(2,1) = -1.147780e-8;

        tmpMatrix(0,1) *= -1;
        tmpMatrix(2,0) *= -1;
        tmpMatrix(2,1) *= -1;
        return tmpMatrix;
    }();
    return(tmpMatrix);
}

CMatrix CCoorSys::GCRF2J2000()
{
    static const CMatrix tmpMatrix = CVecMat::Transp(J20002GCRF());

    return(tmpMatrix);
}

bool CCoorSys::TEME2ECF(const double &dMJD, const CVector &vTeme, CVector &vEcf)
{
    return TransformVectors(dMJD,vTeme,vEcf,TEME2ECF);
}

bool CCoorSys::ECF2TEME(const double &dMJD, const CVector &vEcf, CVector &vTeme)
{
    return TransformVectors(dMJD,vEcf,vTeme,ECF2TEME);
}

/// TEME2ECF 的旋转矩阵
CMatrix CCoorSys::TEME2ECF(const double &dMJD)
{
    double matrix[3][3];
    EarthRotations(dMJD,matrix,nullptr);
    return CMatrix(matrix[0],3,3);
}

CMatrix CCoorSys::ECF2TEME(const double &dMJD)
{
    return(CVecMat::Transp(TEME2ECF(dMJD)));
}

/// 将J2000的矢量旋转到ECF坐标系下
bool CCoorSys::J20002ECF(const double &dMJD, const CVector &vJ2000, CVector &vEcf)
{
    return TransformVectors(dMJD,vJ2000,vEcf,J20002ECF);
}

/// 将ECF的矢量旋转到J2000坐标系下
bool CCoorSys::ECF2J2000(const double &dMJD, const CVector &vEcf, CVector &vJ2000)
{
    return TransformVectors(dMJD,vEcf,vJ2000,ECF2J2000);
}

/// J2000到ECF的旋转矩阵
CMatrix CCoorSys::J20002ECF(const double &dMJD)
{
    double matrix[3][3];
    EarthRotations(dMJD,nullptr,matrix);
    return CMatrix(matrix[0],3,3);
}

/// ECF到J2000的旋转矩阵
CMatrix CCoorSys::ECF2J2000(const double &dMJD)
{
    return(CVecMat::Transp(J20002ECF(dMJD)));
}

CMatrix CCoorSys::J20002MOD(const double &dMJD)
{
    if(dMJD < 1)
    {
        return (CMatrix::IDENTITY_MAT);
    }

    /// 进行时间转换
    CTimeSys timeSys(dMJD);
    double dTT = timeSys.GetTT();

    double dTemp[3][3];
    iauPmat76(DJM0,dTT,dTemp);
    return(CMatrix(dTemp,3,3));
}

CMatrix CCoorSys::MOD2J2000(const double &dMJD)
{
    return(CVecMat::Transp(J20002MOD(dMJD)));
}

CMatrix CCoorSys::J20002TOD(const double &dMJD)
{
    if(dMJD < 1)
    {
        return (CMatrix::IDENTITY_MAT);
    }

    /// 进行时间转换
    CTimeSys timeSys(dMJD);
    double dTT = timeSys.GetTT();

    double dTemp[3][3];
    iauPnm80(DJM0,dTT,dTemp);
    return(CMatrix(dTemp,3,3));
}

CMatrix CCoorSys::TOD2J2000(const double &dMJD)
{
    return(CVecMat::Transp(J20002TOD(dMJD)));
}

CMatrix CCoorSys::J20002TEME(const double &dMJD)
{
    if(dMJD < 1)
    {
        return (CMatrix::IDENTITY_MAT);
    }

    /// 进行时间转换
    CTimeSys timeSys(dMJD);
    double dTT = timeSys.GetTT();

    double dTemp[3][3];
    const double equinoxCorrection = ProjectPrecessionNutation(dTT,dTemp);
    iauRz(equinoxCorrection,dTemp);

    return(CMatrix(dTemp,3,3));
}

/// 将VVLH的矢量旋转到ECI坐标系下
bool CCoorSys::VVLH2J2000(const CVector &vKep, const CVector &vVVLH, CVector &vECI)
{
    return TransformVectors(vKep,vVVLH,vECI,VVLH2J2000);
}

/// 将ECI的矢量旋转到VVLH坐标系下
bool CCoorSys::J20002VVLH(const CVector &vKep, const CVector &vECI, CVector &vVVLH)
{
    return TransformVectors(vKep,vECI,vVVLH,J20002VVLH);
}

/// 轨道坐标系到ECI的旋转矩阵
CMatrix CCoorSys::VVLH2J2000(const CVector &vKep)
{
    return(CVecMat::Transp(J20002VVLH(vKep)));
}

/// ECI到轨道坐标系的旋转矩阵
CMatrix CCoorSys::J20002VVLH(const CVector &vKep)
{
    /// 判断数据是否有效
    if(vKep.Size() < 6)
    {
        return(CMatrix::IDENTITY_MAT);
    }

    double dTemp[3][3];
    iauIr(dTemp);
    iauRz(vKep(3),dTemp);
    iauRx(vKep(2),dTemp);
    iauRz(Modulo(CKepler::TrueAnom(vKep(1),vKep(5))+vKep(4),D2PI)+DPI/2.0,dTemp);
    iauRz(-DPI/2.0,dTemp);
    return(CMatrix(dTemp,3,3));
}
