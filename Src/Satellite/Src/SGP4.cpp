#include <iomanip>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <Math/VecMat.h>
#include <Satellite/Date.h>
#include <Satellite/SGP4.h>
#include <VersionMathCommon.h>

#include "SGP4/SGP4.h"
using namespace std;
using namespace Satellite;
using namespace Math;
using namespace SGP4Funcs;

CSGP4::CSGP4(const string &strLine1, const string &strLine2):
    m_bValid(false),m_dEpochMJD(-1.)
{
    m_pTle = new elsetrec{};
    SetTLE(strLine1,strLine2);
}

CSGP4::CSGP4(const char strLine1[], const char strLine2[]):
    CSGP4(strLine1 ? string(strLine1) : string(),
          strLine2 ? string(strLine2) : string())
{
}

CSGP4::~CSGP4()
{
    delete m_pTle;
    m_pTle = nullptr;
}

/// 设置TLE数据
///
bool CSGP4::SetTLE(const string &strLine1, const string &strLine2)
{
    m_bValid = false;
    m_dEpochMJD = -1.;
    m_Oribit.Resize(0);
    memset(m_strTLE, 0, sizeof(m_strTLE));
    *m_pTle = elsetrec{};

    if(strLine1.size()<FIRSTVALUELENGTH || strLine2.size()<SECONDVALUELENGTH)
    {
        return false;
    }

    // Vallado rewrites fixed columns through column 69. Preserve the historical
    // minimum lengths by padding optional fields, and keep the stored TLE intact.
    char lines[2][130] = {};
    const string* input[] = {&strLine1, &strLine2};
    for(int i = 0; i < 2; ++i)
    {
        memset(lines[i], ' ', 69);
        memcpy(lines[i], input[i]->data(), min(input[i]->size(), size_t(69)));
        for(int j = 0; j < 69; ++j)
        {
            if(lines[i][j] < ' ' || lines[i][j] > '~')
                return false;
        }
    }
    if(lines[0][0] != '1' || lines[1][0] != '2')
        return false;
    // Catalog mode never prompts for propagation dates; 'i' is improved mode.
    elsetrec parsed{};
    double start, stop, step;
    twoline2rv(lines[0], lines[1], 'c', 'm', 'i', wgs72, start, stop, step, parsed);
    if(parsed.error != 0 || !isfinite(parsed.a) || parsed.a <= 0. ||
       !isfinite(parsed.no_unkozai) || parsed.no_unkozai <= 0.)
        return false;

    *m_pTle = parsed;
    for(int i = 0; i < 2; ++i)
        memcpy(m_strTLE[i], input[i]->data(), min(input[i]->size(), size_t(TLELENGTH - 1)));
    m_Oribit.Resize(6);

    /// 计算相关系数
    m_Oribit(0) = m_pTle->a*m_pTle->radiusearthkm*1e3;
    m_Oribit(1) = m_pTle->ecco;
    m_Oribit(2) = m_pTle->inclo;
    m_Oribit(3) = m_pTle->nodeo;
    m_Oribit(4) = m_pTle->argpo;
    m_Oribit(5) = m_pTle->mo;

    /// 设置约简儒略日时间
    m_dEpochMJD = (m_pTle->jdsatepoch - DJM0) + m_pTle->jdsatepochF;
    m_bValid = true;

    return(m_bValid);
}

/// 计算位置、速度
CVector CSGP4::CalPV(const double &dMJD)
{
    CVector tempVector;

    if(!m_bValid || !isfinite(dMJD))
    {
        return(tempVector);
    }

    double dMinutes = ((dMJD - (m_pTle->jdsatepoch - DJM0)) - m_pTle->jdsatepochF)*1440.;
    if(!isfinite(dMinutes))
        return tempVector;

    double dR[3],dV[3];
    // Propagation mutates the deep-space integrator and error fields.
    // Keep the parsed TLE immutable between exclusive SetTLE calls.
    elsetrec propagation = *m_pTle;
    if(!sgp4(propagation,dMinutes,dR,dV))
    {
        return(tempVector);
    }
    for(int i = 0; i < 3; ++i)
    {
        if(!isfinite(dR[i]) || !isfinite(dV[i]))
            return tempVector;
    }

    tempVector.Resize(6);
    const static double dKM = 1.0e3;
    tempVector(0) = dR[0]*dKM;
    tempVector(1) = dR[1]*dKM;
    tempVector(2) = dR[2]*dKM;
    tempVector(3) = dV[0]*dKM;
    tempVector(4) = dV[1]*dKM;
    tempVector(5) = dV[2]*dKM;

    return(tempVector);
}

/// 通过位置速度计算经典根数(开普勒六根数)
CVector CSGP4::ClassicalElements(const CVector &vRV)
{
    CVector tmpVector;
    if(vRV.Size() < 6)
    {
        return tmpVector;
    }
    double rv[6];

    const double dRad = 1e-3;
    for(int i=0; i<6; ++i)
    {
        rv[i] = vRV(i)*dRad;
    }

    double mu, radiusearthkm, tumin, xke, j2, j3, j4, j3oj2;

    getgravconst( wgs72, tumin, mu, radiusearthkm, xke, j2, j3, j4, j3oj2 );

    tmpVector.Resize(6);

    double p,nu,d1,d2,d3;
    rv2coe_SGP4(rv,rv+3,mu,p,tmpVector(0),tmpVector(1),tmpVector(2),tmpVector(3),
           tmpVector(4),nu,tmpVector(5),d1,d2,d3);

    tmpVector(0) *= 1e3;
    return (tmpVector);
}
