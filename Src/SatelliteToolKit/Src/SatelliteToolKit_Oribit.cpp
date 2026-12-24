#include <VersionMathCommon.h>
#include <cmath>
#include <limits>
#include <utility>
#include <random>
#include <Math/VecMat.h>
#include <GisMath/GisMath.h>
#include <Satellite/Date.h>
#include <Satellite/CoorSys.h>
#include <Satellite/Kepler.h>
#include <Satellite/SGP4.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include <sofa.h>
#include "../Inc/SatelliteToolKitCommon.h"
#include "../Inc/OrbitSampling.h"

using namespace Math;
using namespace Satellite;
using namespace Aerospace;

namespace {
// Both propagators use one integer millisecond grid, including the end once.
// Publish only complete results so a failed call never exposes stale samples.
template<class Propagate>
bool SampleOrbit(BJTime start, BJTime end, unsigned int stepMs,
                 SatellitePos& output, Propagate propagate)
{
    output = SatellitePos{};
    SatelliteToolKitDetail::MillisecondGrid grid;
    if (!SatelliteToolKitDetail::PrepareGrid(start,end,stepMs,grid))
        return false;
    const size_t size = grid.count;
    SatellitePos result{};
    if (size > result.vTimes.max_size() || size > result.vJ2000.max_size() ||
        size > result.vECF.max_size() || size > result.vLLA.max_size())
        return false;
    result.stStart = start;
    result.stEnd = end;
    result.uStepMs = stepMs;
    result.vTimes.resize(size);
    result.vJ2000.resize(size);
    result.vECF.resize(size);
    result.vLLA.resize(size);
    for (size_t i=0; i<size; ++i)
    {
        const double mjd = grid.Mjd(i);
        CVector j2000, ecf;
        if (!propagate(mjd,grid.Elapsed(i),j2000,ecf) ||
            j2000.Size() != 6 || ecf.Size() != 6)
            return false;
        for (int j=0; j<6; ++j)
            if (!std::isfinite(j2000(j)) || !std::isfinite(ecf(j)))
                return false;
        Pos& lla = result.vLLA[i];
        if (!GisMath::XYZ2LBH(ecf(0),ecf(1),ecf(2),lla.dX,lla.dY,lla.dZ))
            return false;
        lla.dX *= DR2D;
        lla.dY *= DR2D;
        result.vTimes[i] = mjd;
        result.vJ2000[i] = SatelliteToolKitDetail::VectorToPV(j2000);
        result.vECF[i] = SatelliteToolKitDetail::VectorToPV(ecf);
    }
    output = std::move(result);
    return true;
}
}

double SatelliteToolKitDetail::MillisecondGrid::Mjd(size_t index) const
{
    return index == count-1 ? endMjd : startMjd + Elapsed(index)*SECDAY;
}

bool SatelliteToolKitDetail::PrepareGrid(const BJTime& start, const BJTime& end,
                                         unsigned int stepMs, MillisecondGrid& grid)
{
    double startMjd, endMjd;
    if (stepMs == 0 || !JudgeTimeValid(start,end,startMjd,endMjd))
        return false;
    const double duration = (endMjd-startMjd)*DAYSEC*1000.0;
    if (!std::isfinite(duration) || duration < 0.0 ||
        duration >= static_cast<double>((std::numeric_limits<long long>::max)()))
        return false;
    const long long durationMs = std::llround(duration);
    const unsigned long long count = durationMs/stepMs + (durationMs%stepMs != 0) + 1ULL;
    if (count > (std::numeric_limits<size_t>::max)())
        return false;
    grid = {startMjd,endMjd,durationMs,stepMs,static_cast<size_t>(count)};
    return true;
}

bool SatelliteToolKitDetail::PrepareTwoBody(const Kepler& elements, double startMjd,
                                            double& beginSeconds,
                                            std::unique_ptr<CKepler>& orbit)
{
    CDate epoch = ToDate(elements.stEpoch);
    const double values[] = {elements.dA,elements.dE,elements.dI,
                             elements.dRAAN,elements.dMA,elements.dW};
    if (!epoch || !std::isfinite(startMjd))
        return false;
    for (double value : values)
        if (!std::isfinite(value))
            return false;
    beginSeconds = (startMjd-epoch.GetMJD())*DAYSEC;
    orbit.reset(new CKepler(elements.dA,elements.dE,elements.dI,
                            elements.dRAAN,elements.dMA,elements.dW));
    return true;
}

bool SatelliteToolKitDetail::TwoBodyMilliseconds(const BJTime& start, const BJTime& end,
                                                unsigned int stepMs, const Kepler& elements,
                                                SatellitePos& output)
{
    CDate begin = ToDate(start);
    double beginSeconds;
    std::unique_ptr<CKepler> orbit;
    if (!begin || !PrepareTwoBody(elements,begin.GetMJD(),beginSeconds,orbit))
    {
        output = SatellitePos{};
        return false;
    }
    return SampleOrbit(start,end,stepMs,output,
        [&](double mjd, double elapsed, CVector& j2000, CVector& ecf) {
            j2000 = orbit->CalPV(beginSeconds+elapsed);
            return j2000.Size() == 6 && CCoorSys::J20002ECF(mjd,j2000,ecf);
        });
}

/// Public TwoBody takes seconds; the result and internal grid use milliseconds.
bool TwoBody(const BJTime& start, const BJTime& end, unsigned int step,
             const Kepler& elements, SatellitePos& output)
{
    if (step > (std::numeric_limits<unsigned int>::max)()/1000)
    {
        output = SatellitePos{};
        return false;
    }
    return SatelliteToolKitDetail::TwoBodyMilliseconds(start,end,step*1000,elements,output);
}

/// SGP4 keeps its TEME-to-J2000 and TEME-to-ECF conversion paths.
bool SGP4(const BJTime& start, const BJTime& end, unsigned int stepMs,
          const string& line1, const string& line2, SatellitePos& output)
{
    CSGP4 orbit(line1,line2);
    if (!orbit)
    {
        output = SatellitePos{};
        return false;
    }
    return SampleOrbit(start,end,stepMs,output,
        [&](double mjd, double, CVector& j2000, CVector& ecf) {
            const CVector teme = orbit.CalPV(mjd);
            return teme.Size() == 6 && CCoorSys::TEME2J2000(mjd,teme,j2000) &&
                   CCoorSys::TEME2ECF(mjd,teme,ecf);
        });
}
/// 生成卫星星座
vector<Satellite_Element> CreateConstellatory(Satellite_Element satTemplet,
                                              int nPlanes,
                                              int nNumSats,
                                              int nFactor,
                                              double dRAANDelt)
{
    if(nFactor<0 || (nFactor+1 > nPlanes))
    {
        return {};
    }
    double dDelt = nFactor * D2PI/(nPlanes*nNumSats);

    return(CreateConstellatoryBase(satTemplet,nPlanes,nNumSats,dDelt,dRAANDelt/nPlanes));
}

/// 生成卫星星座
vector<Satellite_Element> CreateConstellatoryBase(Satellite_Element satTemplet,
                                              int nPlanes,
                                              int nNumSats,
                                              double dDelt,
                                              double dRAANDelt)
{
    vector<Satellite_Element> vSatElement;

    double dMSpace = D2PI / nNumSats;

    Math::CVector kepler(6);
    Satellite::CSGP4 tmpSGP4(nullptr,nullptr);
    switch(satTemplet.elemType)
    {
    case SAT_TLE:
        tmpSGP4.SetTLE(satTemplet.stTLE.sLine1,satTemplet.stTLE.sLine2);
        if(!tmpSGP4) return(vSatElement);
        kepler = tmpSGP4.ClassicalElements();
        break;
    case SAT_PV:
    {
        Math::CVector vPV = SatelliteToolKitDetail::PVToVector(satTemplet.stSatPV.stPV);
        kepler = Satellite::CKepler::ClassicalElements(GM_Earth,vPV);
    }
        break;
    case SAT_TWOBODY:
        kepler = SatelliteToolKitDetail::KeplerToVector(satTemplet.stKepler);
        break;
    default:
        return {};
    }

    if (kepler.Size() != 6)
        return {};

    vSatElement.reserve(nPlanes*nNumSats);
    Math::CVector tempKepler(kepler);

    Satellite_Element tmpSatellite = satTemplet;
    char tleOut[2][73]{};
    for(int i=0;i<nPlanes;++i)
    {
        for(int j=0; j<nNumSats; ++j)
        {
            tempKepler(3) = kepler(3) + i*dRAANDelt;
            tempKepler(5) = kepler(5) + j*dMSpace + i*dDelt;

            tempKepler(3) = iauAnp(tempKepler(3));
            tempKepler(5) = iauAnp(tempKepler(5));

            switch (tmpSatellite.elemType)
            {
            case SAT_TLE:
                if (!Satellite::CKepler::Classical2TLE(tempKepler,tmpSGP4.GetTLEEpoch()+DJM0,99,tleOut))
                    return {};
                tmpSatellite.stTLE.sLine1=std::string(tleOut[0]);
                tmpSatellite.stTLE.sLine2=std::string(tleOut[1]);
                break;
            case SAT_PV:
            {
                Math::CVector vPV = Satellite::CKepler::State(GM_Earth,tempKepler);
                if (vPV.Size() != 6)
                    return {};
                tmpSatellite.stSatPV.stPV = SatelliteToolKitDetail::VectorToPV(vPV);
            }
                break;
            case SAT_TWOBODY:
            {
                tmpSatellite.stKepler = SatelliteToolKitDetail::VectorToKepler(tempKepler,satTemplet.stKepler.stEpoch);
            }
                break;
            }
            vSatElement.push_back(tmpSatellite);
        }
    }

    return(vSatElement);
}

/// Shared instantaneous J2000 state, preserving each model and its epoch.
bool SatelliteToolKitDetail::J2000State(const Satellite_Element& elements,
                                       const BJTime& time, CVector& state)
{
    state.Resize(0);
    CDate date = ToDate(time);
    if (!date)
        return false;
    CVector result;
    switch (elements.elemType)
    {
    case SAT_TLE:
    {
        CSGP4 orbit(elements.stTLE.sLine1,elements.stTLE.sLine2);
        if (!orbit)
            return false;
        const CVector teme = orbit.CalPV(date.GetMJD());
        if (teme.Size() != 6 || !CCoorSys::TEME2J2000(date.GetMJD(),teme,result))
            return false;
        break;
    }
    case SAT_TWOBODY:
    case SAT_PV:
    {
        const bool fromPV = elements.elemType == SAT_PV;
        CDate epoch = ToDate(fromPV ? elements.stSatPV.stEpoch : elements.stKepler.stEpoch);
        if (!epoch)
            return false;
        CVector kepler = fromPV ? CKepler::ClassicalElements(GM_Earth,PVToVector(elements.stSatPV.stPV))
                               : KeplerToVector(elements.stKepler);
        if (kepler.Size() != 6)
            return false;
        result = CKepler::State(GM_Earth,kepler,(date.GetMJD()-epoch.GetMJD())*DAYSEC);
        break;
    }
    default:
        return false;
    }
    if (result.Size() != 6)
        return false;
    for (int i=0; i<6; ++i)
        if (!std::isfinite(result(i)))
            return false;
    state = std::move(result);
    return true;
}

/// 根据距离计算碎片
vector<Kepler> CallDeribs(int nNum,const BJTime& stInsertTime,const Satellite_Element& originOribit,double dDistance)
{
    vector<Kepler> vTempKepler;
    Math::CVector vECI;
    if (!SatelliteToolKitDetail::J2000State(originOribit,stInsertTime,vECI))
        return vTempKepler;
    const CMatrix satMatrix = CalSatMatrix(vECI);
    Math::CVector vLocal(3),vNewV(3),vGlobal(3),vKepler(6);

    std::mt19937 random(std::random_device{}());
    std::uniform_int_distribution<int> sample(0,99);
    /// 构建轨道
    for(int i=0;i<nNum;++i)
    {
        vLocal = Math::CVector(1,0,0) * Math::CVecMat::R_z(D2PI*(sample(random)/99.));
        /// 计算位置
        vGlobal = vLocal * satMatrix;
        vGlobal.Normalize();

        vNewV = vGlobal * dDistance * (sample(random)/99.);
        vECI(0) += vNewV(0);
        vECI(1) += vNewV(1);
        vECI(2) += vNewV(2);

        vNewV = vECI.slice(3,5).Length() * vGlobal;
        vECI(3) = vNewV(0);
        vECI(4) = vNewV(1);
        vECI(5) = vNewV(2);

        vKepler = Satellite::CKepler::ClassicalElements(GM_Earth, vECI);
        if (vKepler.Size() != 6)
            return {};
        vTempKepler.push_back(SatelliteToolKitDetail::VectorToKepler(vKepler,stInsertTime));
    }
    return(vTempKepler);
}
