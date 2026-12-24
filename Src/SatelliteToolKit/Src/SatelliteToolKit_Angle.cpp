#include <Math/Sofa/sofa.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include "../Inc/SatelliteToolKitCommon.h"

namespace {
double VisibleAngle(const SatelliteToolKitDetail::StationFrame& stationA, const Pos& targetA,
                    const SatelliteToolKitDetail::StationFrame& stationB, const Pos& targetB)
{
    Pos x,y;
    const double first = SatelliteToolKitDetail::StationElevation(stationA,targetA,&x);
    const double second = SatelliteToolKitDetail::StationElevation(stationB,targetB,&y);
    if (!(first > 0 && second > 0)) return -1;
    double left[3] = {x.dX,x.dY,x.dZ}, right[3] = {y.dX,y.dY,y.dZ};
    return iauSepp(left,right);
}
}

std::vector<double> Cal2SatGroundAngle(const std::vector<PV>& a, const std::vector<PV>& b,
                                      const Pos& ground)
{
    if (a.size() != b.size()) return {};
    std::vector<double> result(a.size(),-1);
    SatelliteToolKitDetail::StationFrame station;
    if (!SatelliteToolKitDetail::PrepareStation(ground,station)) return result;
    // A common ENU rotation preserves the angle between these ECF rays.
    for (size_t i=0; i<a.size(); ++i)
        result[i] = VisibleAngle(station,a[i].stP,station,b[i].stP);
    return result;
}

std::vector<double> CalSat2GroundAngle(const std::vector<PV>& states,
                                      const Pos& groundA, const Pos& groundB)
{
    if (states.empty()) return {};
    std::vector<double> result(states.size(),-1);
    SatelliteToolKitDetail::StationFrame a,b;
    if (!SatelliteToolKitDetail::PrepareStation(groundA,a) ||
        !SatelliteToolKitDetail::PrepareStation(groundB,b)) return result;
    // Reversing both rays preserves the satellite-to-ground angle in ECF.
    for (size_t i=0; i<states.size(); ++i)
        result[i] = VisibleAngle(a,states[i].stP,b,states[i].stP);
    return result;
}
