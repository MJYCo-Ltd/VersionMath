// YTY_IRESInfo.cpp: implementation of the CVVP_IRESInfo class.
//
//////////////////////////////////////////////////////////////////////
#include <fstream>
#include <cstdio>
#include <cmath>
#include <mutex>
#include <shared_mutex>
using namespace std;
#include <Satellite/IRESInfo.h>
#include <Math/Intpol.h>
#include "sofa.h"
#include <VersionMathCommon.h>

//////////////////////////////////////////////////////////////////////
// Construction/Destruction
//////////////////////////////////////////////////////////////////////
using namespace Aerospace;
using namespace Numerical;

namespace {
std::shared_timed_mutex iersMutex;
}

bool CIRESInfo::IsInit()
{
    std::shared_lock<std::shared_timed_mutex> lock(iersMutex);
    return m_bInit;
}

CIRESInfo* CIRESInfo::GetInstance()
{
    static CIRESInfo s_IresInfo;

    return(&s_IresInfo);
}

CIRESInfo::CIRESInfo()
{
}

CIRESInfo::~CIRESInfo()
{
}

bool CIRESInfo::Init(const string& strFileName)
{
    std::unique_lock<std::shared_timed_mutex> lock(iersMutex);
    if(strFileName.empty())
        return false;
    ifstream fileIn(strFileName.c_str());
    if(!fileIn.is_open())
        return false;

    ClearData();
    m_bInit = false;
    string line;
    while(std::getline(fileIn,line))
    {
        if(line.size() < 187)
            continue;
        const char* strBuffer = line.c_str();
        double dMjd,dPx,dPy,dUt1_Utc;
        if(sscanf(strBuffer+7,"%lf",&dMjd) != 1)
            continue;

        // Bulletin B takes precedence; fall back to Bulletin A as a whole.
        if(sscanf(strBuffer+134,"%10lf%10lf%11lf",&dPx,&dPy,&dUt1_Utc) != 3)
        {
            int nReadSize = sscanf(strBuffer+18,"%9lf",&dPx);
            nReadSize += sscanf(strBuffer+37,"%9lf",&dPy);
            nReadSize += sscanf(strBuffer+58,"%9lf",&dUt1_Utc);
            if(nReadSize != 3)
                continue;
        }
        m_vMJD.push_back(dMjd);
        m_vPx.push_back(dPx);
        m_vPy.push_back(dPy);
        m_vUt1_Utc.push_back(dUt1_Utc);
        ++m_unCount;
    }
    m_bInit = m_unCount != 0;
    return m_bInit;
}

bool CIRESInfo::GetBulletinB(double dMJD,BulletinB& bulletinB) const
{
    std::shared_lock<std::shared_timed_mutex> lock(iersMutex);
    bulletinB = BulletinB{};
    /// 如果数据为空 则返回 空值
    if(!std::isfinite(dMJD) || 0 == m_unCount || dMJD < m_vMJD[0] || dMJD > m_vMJD[m_unCount-1])
    {
        return false;
    }


    if (m_unCount == 1)
    {
        bulletinB.dPX = m_vPx[0];
        bulletinB.dPY = m_vPy[0];
        bulletinB.dUT1_UTC = m_vUt1_Utc[0];
    }
    else if (m_unCount == 2)
    {
        bulletinB.dPX = Intpol::ItLagrange(2,&m_vMJD[0],
                &m_vPx[0],dMJD);
        bulletinB.dPY = Intpol::ItLagrange(2,&m_vMJD[0],
                &m_vPy[0],dMJD);
        bulletinB.dUT1_UTC = Intpol::ItLagrange(2,&m_vMJD[0],
                &m_vUt1_Utc[0],dMJD);
    }
    else if(m_unCount >= 3)
    {
        int nPos = (int)(dMJD-m_vMJD[0]);

        /// 防止向上访问越界
        if (nPos > int(m_unCount - 3))
        {
            nPos=int(m_unCount-3);
        }

        /// 防止向下访问越界
        if (nPos < 0)
        {
            nPos = 0;
        }

        bulletinB.dPX = Intpol::ItNewton(3,&m_vMJD[nPos],
                                        &m_vPx[nPos],dMJD);
        bulletinB.dPY = Intpol::ItNewton(3,&m_vMJD[nPos],
                                        &m_vPy[nPos],dMJD);
        bulletinB.dUT1_UTC = Intpol::ItNewton(3,&m_vMJD[nPos],
                                              &m_vUt1_Utc[nPos],dMJD);
    }

    return(true);
}


double CIRESInfo::GetUT2_UT1(double dMJD) const
{
    double dTemp = iauEpb(DJM0,dMJD);
    double dUt2_Ut1 = 0.022*sin(2*DPI*dTemp) - 0.012*cos(2*DPI*dTemp) - 0.006*sin(4*DPI*dTemp) + 0.007*cos(4*DPI*dTemp);
    return(dUt2_Ut1);
}

void CIRESInfo::ClearData()
{
    m_vMJD.clear();
    m_vPx.clear();
    m_vPy.clear();
    m_vUt1_Utc.clear();
    m_unCount = 0;
}
