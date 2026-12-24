#include <string>
#include <cmath>
#include <mutex>
using namespace std;
#include <Math/VecMat.h>
#include <Satellite/JPLEphemeris.h>
#include "jpl_eph/jpleph.h"
#include <VersionMathCommon.h>
using namespace Aerospace;
using namespace Math;

namespace {
std::mutex jplMutex;
}

// Retained for ABI compatibility; GetInstance owns the actual singleton.
CJPLEphemeris* CJPLEphemeris::m_pInstance = 0;

CJPLEphemeris* CJPLEphemeris::GetInstance()
{
    static CJPLEphemeris instance;
    return &instance;
}

void CJPLEphemeris::Realse()
{
    std::lock_guard<std::mutex> lock(jplMutex);
    CJPLEphemeris* instance = GetInstance();
    if(instance->m_pJplDate)
        jpl_close_ephemeris(instance->m_pJplDate);
    instance->m_pJplDate = nullptr;
    instance->m_bInit = false;
    instance->m_dAu = 0.;
}

bool CJPLEphemeris::IsInit() const
{
    std::lock_guard<std::mutex> lock(jplMutex);
    return m_bInit;
}

double CJPLEphemeris::GetAu()
{
    std::lock_guard<std::mutex> lock(jplMutex);
    return m_dAu;
}

CJPLEphemeris::CJPLEphemeris():m_pJplDate(0),m_bInit(false),m_dAu(0)
{
}

CJPLEphemeris::~CJPLEphemeris()
{
    /// 关闭数据
    if(0 != m_pJplDate)
    {
        jpl_close_ephemeris(m_pJplDate);
    }

    m_pJplDate = 0;
    m_dAu = 0;
}

bool CJPLEphemeris::Init(const string &sFileName)
{
    std::lock_guard<std::mutex> lock(jplMutex);
    m_dAu = 0.;
    /// 如果数据不为空，则关闭星历表
    if(0 != m_pJplDate)
    {
        jpl_close_ephemeris(m_pJplDate);
    }

    /// 将数据置空
    m_pJplDate = 0;

    /// 初始化星历表
    m_pJplDate = jpl_init_ephemeris(sFileName.c_str(),0,0);

    if(0 == m_pJplDate)
    {
        m_bInit = false;
    }
    else
    {
        m_dAu = jpl_get_double(m_pJplDate,JPL_EPHEM_AU_IN_KM) * 1000.;
        m_bInit = true;
    }

    return(m_bInit);
}

CVector CJPLEphemeris::GetSunPos(const double &dMjdTT) const
{
    return(GetPos(dMjdTT,Sun,Earth));
}

CVector CJPLEphemeris::GetMoonPos(const double &dMjdTT) const
{
    return(GetPos(dMjdTT,Moon,Earth));
}

CVector CJPLEphemeris::GetPos(const double &dMjdTT, const PLANET_TYPE& planet1
                                                          , const PLANET_TYPE &centerPlanet) const
{
    std::lock_guard<std::mutex> lock(jplMutex);
    CVector tmpVet;

    if(!m_bInit)
    {
        return tmpVet;
    }

    const double jd = dMjdTT + DJM0;
    if(!std::isfinite(jd)
        || jd < jpl_get_double(m_pJplDate,JPL_EPHEM_START_JD)
        || jd > jpl_get_double(m_pJplDate,JPL_EPHEM_END_JD))
    {
        return tmpVet;
    }

    if(planet1 == centerPlanet)
    {
        return CVector(0.,0.,0.);
    }

    double tmpRRD[6];
    /// 最后一个 如果为 0 则只计算位置； 非0 则计算速度
    int nError = jpl_pleph(m_pJplDate,jd,planet1,centerPlanet,tmpRRD,0);
    if(0 != nError)
    {
        return (tmpVet);
    }

    /// 转换成标准单位
    tmpVet.Resize(3);
    tmpVet(0) = tmpRRD[0]*m_dAu;
    tmpVet(1) = tmpRRD[1]*m_dAu;
    tmpVet(2) = tmpRRD[2]*m_dAu;
    return (tmpVet);
}
