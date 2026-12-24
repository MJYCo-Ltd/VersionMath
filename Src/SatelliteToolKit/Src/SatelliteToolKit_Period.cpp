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
#include <Satellite/JPLEphemeris.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include "../Inc/SatelliteToolKitCommon.h"
#include "../Inc/OrbitSampling.h"

using namespace Aerospace;
using namespace Math;
using namespace Satellite;

namespace {
const double periodTolerance = SECDAY*1e-3;
typedef std::pair<double,double> TimeRange;

void MergeRange(vector<TimeRange>& ranges, double start, double end, double tolerance)
{
    if (!ranges.empty() && start <= ranges.back().second+tolerance)
        ranges.back().second = (std::max)(ranges.back().second,end);
    else ranges.emplace_back(start,end);
}

// The caller selects its boundary contract: midpoint or the known-inside endpoint.
template<class Sample, class Evaluate, class Side>
bool BisectBoundary(Sample& left, Sample& right, double tolerance,
                    Evaluate evaluate, Side side)
{
    while (fabs(right.time-left.time) > tolerance)
    {
        Sample middle;
        if (!evaluate((left.time+right.time)*0.5,middle)) return false;
        if (side(middle) == side(left)) left = middle;
        else right = middle;
    }
    return true;
}

BJTime PeriodCalendar(double time, bool beijing)
{
    CDate date(time,beijing ? BJ : UTC);
    int year, month, day, hour, minute;
    double seconds;
    if (!date.GetDate(year,month,day,hour,minute,seconds))
        return {};
    const long long milliseconds = std::llround(seconds*1000.0);
    return BJTime(year,month,day,hour,minute,
                  static_cast<unsigned char>(milliseconds/1000),
                  static_cast<unsigned short>(milliseconds%1000));
}

struct PeriodSample
{
    double time;
    double value;
    bool visible;
};

bool FinitePosition(const Pos& value)
{
    return std::isfinite(value.dX) && std::isfinite(value.dY) && std::isfinite(value.dZ);
}

bool ValidGround(const Pos& ground)
{
    return FinitePosition(ground) && fabs(ground.dX) <= DPI && fabs(ground.dY) <= DPI/2;
}

bool ValidTrack(const vector<double>& times, const vector<PV>& states)
{
    static const double lastCalendarTime = CDate(32767,12,31,15,59,59.999,UTC).GetMJD();
    if (times.empty() || times.size() != states.size())
        return false;
    for (size_t i=0; i<times.size(); ++i)
    {
        if (!std::isfinite(times[i]) || times[i] <= 0.0 || times[i] > lastCalendarTime ||
            (i && times[i] <= times[i-1]) ||
            !FinitePosition(states[i].stP) || !FinitePosition(states[i].stV))
            return false;
    }
    return true;
}

PV InterpolateState(const vector<double>& times, const vector<PV>& states, double time)
{
    const auto right = std::lower_bound(times.begin(),times.end(),time);
    const size_t index = static_cast<size_t>(right-times.begin());
    if (right != times.end() && *right == time)
        return states[index];
    // All callers restrict time to the validated track's closed range.
    const PV& a = states[index-1];
    const PV& b = states[index];
    const double weight = (time-times[index-1])/(times[index]-times[index-1]);
    return {{(1-weight)*a.stP.dX+weight*b.stP.dX,
             (1-weight)*a.stP.dY+weight*b.stP.dY,
             (1-weight)*a.stP.dZ+weight*b.stP.dZ},
            {(1-weight)*a.stV.dX+weight*b.stV.dX,
             (1-weight)*a.stV.dY+weight*b.stV.dY,
             (1-weight)*a.stV.dZ+weight*b.stV.dZ}};
}

// Every entry point shares clipping, interior seeds, boundary refinement and
// merging. The evaluator owns geometry and returns false on a calculation failure.
// Solar altitude also supplies its two levels, so an entire narrow band can be
// discovered between two outside samples on a monotonic branch.
template<class Evaluate>
vector<Period> SamplePeriods(const vector<double>& knots, double maxStep,
                             const vector<double>& levels, Evaluate evaluate)
{
    vector<TimeRange> ranges;
    auto saveRange = [&](double start, double end) {
        MergeRange(ranges,start,end,periodTolerance);
    };
    auto sample = [&](double time, PeriodSample& result) {
        result.time = time;
        return evaluate(time,result.value,result.visible) && std::isfinite(result.value);
    };
    auto append = [&](const PeriodSample& a, const PeriodSample& b) {
        if (a.visible == b.visible)
        {
            if (a.visible)
                saveRange(a.time,b.time);
            return true;
        }
        PeriodSample left = a, right = b;
        if (!BisectBoundary(left,right,periodTolerance,sample,
                            [](const PeriodSample& value) { return value.visible; })) return false;
        const double boundary = (left.time+right.time)*0.5;
        saveRange(a.visible ? a.time : boundary,a.visible ? boundary : b.time);
        return true;
    };

    PeriodSample initial;
    if (!sample(knots.front(),initial))
        return {};
    if (initial.visible)
        saveRange(initial.time,initial.time);
    PeriodSample previous = initial;
    for (size_t i=1; i<knots.size(); ++i)
    {
        double start = knots[i-1];
        while (start < knots[i])
        {
            const double end = (std::min)(knots[i],start+maxStep);
            if (end <= start)
                return {};
            vector<PeriodSample> nodes(3);
            nodes[0] = previous;
            if (!sample((start+end)*0.5,nodes[1]) ||
                !sample(end,nodes[2]))
                return {};
            previous = nodes[2];
            // Search only for a missing interior pass/gap. Solar altitude is
            // smooth: its three-point curvature identifies extrema, while
            // monotonic branches need only their two threshold crossings.
            int sign = 0;
            if (nodes[0].value != nodes[1].value || nodes[1].value != nodes[2].value)
            {
                if (levels.empty())
                {
                    if (nodes[0].visible == nodes[1].visible &&
                        nodes[1].visible == nodes[2].visible)
                        sign = nodes[0].visible ? -1 : 1;
                }
                else
                {
                    const double curvature = nodes[0].value-2*nodes[1].value+nodes[2].value;
                    if (fabs(curvature) > 1e-14)
                    {
                        const double vertex = 0.5+(nodes[0].value-nodes[2].value)/(4*curvature);
                        if (vertex > 0.0 && vertex < 1.0)
                            sign = curvature < 0.0 ? 1 : -1;
                    }
                }
            }
            if (sign && end-start > periodTolerance)
            {
                double left = start, right = end;
                const double ratio = 0.6180339887498948482;
                PeriodSample a, b;
                if (!sample(right-ratio*(right-left),a) ||
                    !sample(left+ratio*(right-left),b))
                    return {};
                while (right-left > periodTolerance)
                {
                    if (sign*a.value < sign*b.value)
                    {
                        left = a.time;
                        a = b;
                        if (!sample(left+ratio*(right-left),b))
                            return {};
                    }
                    else
                    {
                        right = b.time;
                        b = a;
                        if (!sample(right-ratio*(right-left),a))
                            return {};
                    }
                }
                nodes.push_back(sign*a.value > sign*b.value ? a : b);
            }
            std::sort(nodes.begin(),nodes.end(),[](const PeriodSample& a, const PeriodSample& b) {
                return a.time < b.time;
            });
            vector<PeriodSample> cuts = nodes;
            for (size_t j=1; j<nodes.size(); ++j)
            {
                for (double level : levels)
                {
                    PeriodSample a = nodes[j-1], b = nodes[j];
                    if ((a.value < level) == (b.value < level))
                        continue;
                    if (!BisectBoundary(a,b,periodTolerance,sample,
                                        [level](const PeriodSample& value) { return value.value < level; })) return {};
                    PeriodSample crossing;
                    if (!sample((a.time+b.time)*0.5,crossing))
                        return {};
                    cuts.push_back(crossing);
                }
            }
            std::sort(cuts.begin(),cuts.end(),[](const PeriodSample& a, const PeriodSample& b) {
                return a.time < b.time;
            });
            for (size_t j=1; j<cuts.size(); ++j)
            {
                if (cuts[j-1].visible)
                    saveRange(cuts[j-1].time,cuts[j-1].time);
                PeriodSample middle;
                if (!sample((cuts[j-1].time+cuts[j].time)*0.5,middle) ||
                    !append(cuts[j-1],middle) || !append(middle,cuts[j]))
                    return {};
            }
            if (cuts.back().visible)
                saveRange(cuts.back().time,cuts.back().time);
            start = end;
        }
    }
    vector<Period> result;
    for (const TimeRange& range : ranges)
    {
        Period period{};
        period.stStart = PeriodCalendar(range.first,true);
        period.stEnd = PeriodCalendar(range.second,true);
        period.dDurationTime = (range.second-range.first)*DAYSEC;
        result.push_back(std::move(period));
    }
    return result;
}

vector<Period> GroundPeriods(const SatellitePos& satellite, const Pos& ground,
                             double horizontal, double vertical, ShapeType shape)
{
    if (!ValidGround(ground) || !ValidTrack(satellite.vTimes,satellite.vECF) ||
        !std::isfinite(horizontal) || !std::isfinite(vertical) ||
        horizontal <= 0.0 || horizontal >= DPI/2 || vertical <= 0.0 || vertical >= DPI/2)
        return {};
    Pos target;
    if (!GisMath::LBH2XYZ(ground.dX,ground.dY,ground.dZ,target.dX,target.dY,target.dZ) ||
        !FinitePosition(target))
        return {};
    auto evaluate = [&](double time, double& value, bool& visible) {
        return EvaluateGroundVisibility(InterpolateState(satellite.vTimes,satellite.vECF,time),
                                        target,Pos{0,0,0},horizontal,vertical,Rota_PRY,
                                        shape,visible,value);
    };
    return SamplePeriods(satellite.vTimes,60.0*SECDAY,{},evaluate);
}
}

double CalSolarAltitude(const BJTime& time, const Pos& position)
{
    double start, end;
    if (!ValidGround(position) || !JudgeTimeValid(time,time,start,end))
        return -1;
    return CalSolarAltitude(start,position);
}

vector<Period> SolarAltitude(const BJTime& startTime, const BJTime& endTime,
                             float minimum, float maximum, const Pos& ground)
{
    double start, end;
    if (!JudgeTimeValid(startTime,endTime,start,end) || !ValidGround(ground) ||
        !std::isfinite(minimum) || !std::isfinite(maximum) ||
        minimum < 0.0f || minimum >= maximum || maximum > static_cast<float>(DPI/2))
        return {};
    CJPLEphemeris* ephemeris = CJPLEphemeris::GetInstance();
    if (!ephemeris || !ephemeris->IsInit())
        return {};
    SatelliteToolKitDetail::StationFrame station;
    if (!SatelliteToolKitDetail::PrepareStation(ground,station)) return {};
    const double upper = (std::min)(static_cast<double>(maximum),DPI/2);
    auto evaluate = [&](double time, double& altitude, bool& visible) {
        altitude = SatelliteToolKitDetail::SolarElevation(time,station);
        visible = altitude >= minimum && altitude <= upper;
        return std::isfinite(altitude);
    };
    return SamplePeriods(vector<double>{start,end},600.0*SECDAY,
                         vector<double>{minimum,upper},evaluate);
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
            for (double delta=step*0.25; delta>periodTolerance; delta*=0.5)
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
            struct BoundarySample { double time; bool visible; };
            BoundarySample left{inside,true}, right{outside,false};
            auto sampleBoundary = [&](double time, BoundarySample& value) {
                value.time = time;
                return visibleAt(time,value.visible);
            };
            if (!BisectBoundary(left,right,periodTolerance,sampleBoundary,
                                [](const BoundarySample& value) { return value.visible; })) return false;
            inside = left.time;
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
        MergeRange(merged,range.first,range.second,0.0);
    }

    auto footprint = [&](double time, vector<Pos>& points, int positiveIndex, int negativeIndex) {
        PV state;
        if (!ecfAt(time,state))
            return false;
        const CVector position(state.stP.dX,state.stP.dY,state.stP.dZ);
        const CMatrix rotation = CalSatRoteMatrix(state,satPRY,emRotate);
        for (int sign : {1,-1})
        {
            const CVector ray = CVector(0,sign*tan(dVAngle),1) * rotation;
            Pos hit;
            if (SatelliteToolKitDetail::GroundIntersection(position,ray,hit))
                points[sign > 0 ? positiveIndex : negativeIndex] = hit;
        }
        return true;
    };
    vector<Period> result;
    for (const Range& range : merged)
    {
        Period period{};
        period.stStart = PeriodCalendar(range.first,false);
        period.stEnd = PeriodCalendar(range.second,false);
        period.dDurationTime = (range.second-range.first)*DAYSEC;
        period.vLLa.resize(4);
        if (!footprint(range.first,period.vLLa,0,3) || !footprint(range.second,period.vLLa,1,2))
            return {};
        result.push_back(std::move(period));
    }
    return result;
}
vector<Period> VisiblePeriod(const SatellitePos& eye,
                             const SatellitePos& target, float angle)
{
    if (!std::isfinite(angle) || angle <= 0.0f || angle >= DPI/2 ||
        !ValidTrack(eye.vTimes,eye.vJ2000) || !ValidTrack(target.vTimes,target.vJ2000))
        return {};
    const double start = (std::max)(eye.vTimes.front(),target.vTimes.front());
    const double end = (std::min)(eye.vTimes.back(),target.vTimes.back());
    if (start > end)
        return {};
    vector<double> knots{start};
    for (double time : eye.vTimes)
        if (time > start && time < end)
            knots.push_back(time);
    for (double time : target.vTimes)
        if (time > start && time < end)
            knots.push_back(time);
    if (end != start)
        knots.push_back(end);
    std::sort(knots.begin(),knots.end());
    knots.erase(std::unique(knots.begin(),knots.end()),knots.end());
    auto evaluate = [&](double time, double& margin, bool& visible) {
        return EvaluateSatelliteVisibility(InterpolateState(eye.vTimes,eye.vJ2000,time),
                                            InterpolateState(target.vTimes,target.vJ2000,time),
                                            angle,visible,margin);
    };
    return SamplePeriods(knots,60.0*SECDAY,{},evaluate);
}

vector<Period> IntersectCircle(const SatellitePos& satellite, const Pos& ground, float angle)
{
    return GroundPeriods(satellite,ground,angle,angle,eEllipse);
}

vector<Period> IntersectRectangle(const SatellitePos& satellite, const Pos& ground,
                                 float horizontal, float vertical)
{
    return GroundPeriods(satellite,ground,horizontal,vertical,eRectangle);
}
