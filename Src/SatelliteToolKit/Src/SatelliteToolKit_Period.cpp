#include <cmath>
#include <iomanip>
#include <float.h>
#include <algorithm>
#include <limits>
#include <utility>

#include <VersionMathCommon.h>
#include <Math/VecMat.h>
#include <GisMath/GisMath.h>
#include <Satellite/TimeSys.h>
#include <Satellite/CoorSys.h>
#include <Satellite/SGP4.h>
#include <Satellite/Kepler.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include "../Inc/SatelliteToolKitCommon.h"
#include "../Inc/OrbitSampling.h"

using namespace Aerospace;
using namespace Math;
using namespace Satellite;

double CalSolarAltitude(const BJTime& BJTime,const Pos&  stPos)
{
    CDate bjTime = SatelliteToolKitDetail::ToDate(BJTime);

    return(CalSolarAltitude(bjTime.GetMJD(),stPos));
}

/// 计算满足要求的太阳高度角的时间段
vector<Period> SolarAltitude(const BJTime& stStartTime, const BJTime& stEndTime,
                             float fIncidentMinAngle, float fIncidentMaxAngle, const Pos& stPos)
{
    vector<Period> vResult;

    double dMJDStart,dMJDEnd;

    /// 时间不对直接返回
    if(!JudgeTimeValid(stStartTime,stEndTime,dMJDStart,dMJDEnd))
    {
        return(vResult);
    }

    /// 时间步长
    double dStep = 60. * SECDAY;

    CVector vECISun,vECFSun,vLocal,vStation(stPos.dX,stPos.dY,stPos.dZ);
    CVector vGlobal;

    vector<TimeElev> vElev;
    TimeElev tmpTimeElev;

    /// 遍历所有时间
    for(double dMJDTime = dMJDStart; dMJDTime < dMJDEnd; dMJDTime += dStep)
    {
        tmpTimeElev.dElev = CalSolarAltitude(dMJDTime,stPos);
        tmpTimeElev.dMJDTime = dMJDTime;

        /// 将角度保存到数组中
        vElev.push_back(tmpTimeElev);
    }

    /// 判断数据是否有效
    JudgeDataTrend(vElev,fIncidentMinAngle);

    return(vResult);
}

/// Historical contract: ground longitude/latitude are degrees; output calendars are UTC.
vector<Period> VisiblePeriod(const BJTime& stStartTime,
                             const BJTime& stEndTime,
                             const Satellite_Element& stSatElement,
                             const Pos& stPos, RotateType emRotate,
                             const Pos& satPRY, double dHAngle, double dVAngle,
                             ShapeType emType)
{
    typedef bool (*Judge)(const double&,const double&,const double&,const CVector&);
    Judge judge;
    switch (emType)
    {
    case eEllipse: judge = EllipseVisible; break;
    case eRectangle: judge = RectangleVisible; break;
    default: return {};
    }
    double start, end;
    if (!JudgeTimeValid(stStartTime,stEndTime,start,end))
        return {};
    CSGP4 orbit(stSatElement.stTLE.sLine1,stSatElement.stTLE.sLine2);
    if (!orbit)
        return {};
    const CVector elements = orbit.ClassicalElements();
    if (elements.Size() != 6)
        return {};
    const double step = CKepler::T(elements(0),GM_Earth)*SECDAY/360.0;
    if (!std::isfinite(step) || step <= 0.0)
        return {};
    CVector ground(3);
    if (!GisMath::LBH2XYZ(stPos.dX*DD2R,stPos.dY*DD2R,0,ground(0),ground(1),ground(2)))
        return {};
    const Pos groundPV = {ground(0),ground(1),ground(2)};
    const double tolerance = SECDAY*1e-3;

    auto ecfAt = [&](double time, PV& state) {
        const CVector teme = orbit.CalPV(time);
        CVector ecf;
        if (teme.Size() != 6 || !CCoorSys::TEME2ECF(time,teme,ecf) || ecf.Size() != 6)
            return false;
        state = SatelliteToolKitDetail::VectorToPV(ecf);
        return true;
    };
    // One ECF predicate owns occultation, body attitude, and the off-axis angle
    // for coarse samples, closest-point refinement, and boundary bisection.
    auto sampleAt = [&](double time, CVector& direction, double& angle, bool& inView) {
        PV state;
        if (!ecfAt(time,state))
            return false;
        inView = false;
        angle = DBL_MAX;
        if (JudgeIsInsert(state,groundPV,satPRY,emRotate,direction,angle))
            inView = judge(dHAngle,dVAngle,angle,direction);
        else
            angle = DBL_MAX;
        return true;
    };
    auto visibleAt = [&](double time, bool& inView) {
        CVector direction;
        double angle;
        return sampleAt(time,direction,angle,inView);
    };
    typedef std::pair<double,double> Range;
    vector<Range> candidates;
    vector<Range> minima; // sample time and off-axis angle
    bool entered = false;
    bool previousVisible = false;
    double enter = start, previousTime = start;
    double beforeAngle = DBL_MAX, previousAngle = DBL_MAX;
    const double countValue = ceil((end-start)/step);
    if (countValue >= static_cast<double>((std::numeric_limits<long long>::max)()))
        return {};
    const long long count = static_cast<long long>(countValue);
    for (long long i=0; i<=count; ++i)
    {
        const double time = i == count ? end : start + i*step;
        CVector direction;
        double angle;
        bool inView;
        if (!sampleAt(time,direction,angle,inView))
            return {};
        if (i > 0 && !previousVisible && previousAngle < DBL_MAX &&
            previousAngle <= beforeAngle && previousAngle <= angle)
            minima.emplace_back(previousTime,previousAngle);
        if (inView && !entered)
        {
            enter = time;
            entered = true;
        }
        else if (!inView && entered)
        {
            candidates.emplace_back(enter,previousTime);
            entered = false;
        }
        beforeAngle = previousAngle;
        previousAngle = angle;
        previousTime = time;
        previousVisible = inView;
    }
    if (entered)
        candidates.emplace_back(enter,end);
    if (!previousVisible && previousAngle < DBL_MAX && previousAngle <= beforeAngle)
        minima.emplace_back(end,previousAngle);

    // Refine both sides of a closest-angle sample with the same search. This
    // supplies seeds for real passes shorter than the coarse orbital step.
    for (const Range& minimum : minima)
    {
        double bestTime = minimum.first, bestAngle = minimum.second;
        for (int sign : {-1,1})
        {
            double time = minimum.first + sign*step*0.5;
            for (double delta=step*0.25; delta>tolerance; delta*=0.5)
            {
                time = (std::max)(start,(std::min)(end,time));
                CVector direction;
                double angle;
                bool inView;
                if (!sampleAt(time,direction,angle,inView))
                    return {};
                if (angle <= bestAngle)
                {
                    bestTime = time;
                    bestAngle = angle;
                    time += sign*delta;
                }
                else
                    time -= sign*delta;
            }
        }
        CVector direction;
        double angle;
        bool inView;
        if (!sampleAt(bestTime,direction,angle,inView))
            return {};
        if (inView)
            candidates.emplace_back(bestTime,bestTime);
    }

    // Expand every inside seed to an outside bracket, then bisect. A closest
    // point seed can be deep within an already-discovered pass.
    auto boundary = [&](double seed, int sign, double& result) {
        const double limit = sign < 0 ? start : end;
        double inside = seed;
        while (inside != limit)
        {
            double outside = inside + sign*step;
            outside = sign < 0 ? (std::max)(limit,outside) : (std::min)(limit,outside);
            bool inView;
            if (!visibleAt(outside,inView))
                return false;
            if (inView)
            {
                inside = outside;
                continue;
            }
            while (fabs(outside-inside) > tolerance)
            {
                const double middle = (inside+outside)*0.5;
                if (!visibleAt(middle,inView))
                    return false;
                if (inView) inside = middle;
                else outside = middle;
            }
            result = inside;
            return true;
        }
        result = limit;
        return true;
    };
    vector<Range> ranges;
    for (Range candidate : candidates)
    {
        bool firstVisible, lastVisible;
        if (!visibleAt(candidate.first,firstVisible) || !visibleAt(candidate.second,lastVisible))
            return {};
        if (!firstVisible && !lastVisible)
            continue;
        if (!firstVisible) candidate.first = candidate.second;
        if (!lastVisible) candidate.second = candidate.first;
        Range refined;
        if (!boundary(candidate.first,-1,refined.first) ||
            !boundary(candidate.second,1,refined.second))
            return {};
        ranges.push_back(refined);
    }
    std::sort(ranges.begin(),ranges.end());
    vector<Range> merged;
    for (const Range& range : ranges)
    {
        if (!merged.empty() && range.first <= merged.back().second)
            merged.back().second = (std::max)(merged.back().second,range.second);
        else
            merged.push_back(range);
    }

    auto utcCalendar = [](double time) {
        CDate date(time,UTC);
        int year, month, day, hour, minute;
        double seconds;
        date.GetDate(year,month,day,hour,minute,seconds);
        const long long milliseconds = std::llround(seconds*1000.0);
        return BJTime(year,month,day,hour,minute,
                      static_cast<unsigned char>(milliseconds/1000),
                      static_cast<unsigned short>(milliseconds%1000));
    };
    auto footprint = [&](double time, vector<Pos>& points, int positiveIndex, int negativeIndex) {
        PV state;
        if (!ecfAt(time,state))
            return false;
        const CVector position(state.stP.dX,state.stP.dY,state.stP.dZ);
        const CMatrix rotation = CalSatRoteMatrix(state,satPRY,emRotate);
        for (int sign : {1,-1})
        {
            const CVector ray = CVector(0,sign*tan(dVAngle),1) * rotation;
            CVector hit, geo;
            if (GisMath::CalLineInterEarth(position,ray,hit) && GisMath::XYZ2LBH(hit,geo))
                points[sign > 0 ? positiveIndex : negativeIndex] = {geo(0)*DR2D,geo(1)*DR2D,geo(2)};
        }
        return true;
    };
    vector<Period> result;
    for (const Range& range : merged)
    {
        Period period{};
        period.stStart = utcCalendar(range.first);
        period.stEnd = utcCalendar(range.second);
        period.dDurationTime = (range.second-range.first)*DAYSEC;
        period.vLLa.resize(4);
        if (!footprint(range.first,period.vLLa,0,3) || !footprint(range.second,period.vLLa,1,2))
            return {};
        result.push_back(std::move(period));
    }
    return result;
}
vector<Period> VisiblePeriod(const SatellitePos& stSatPosEye,
                             const SatellitePos& stSatPosTarget,
                             float fVisibleAngle)
{
    vector<Period> vResult;

    return(vResult);
}
