#ifndef SATELLITETOOLKIT_ORBITSAMPLING_H
#define SATELLITETOOLKIT_ORBITSAMPLING_H

#include <Math/Vector.h>
#include <Satellite/Date.h>
#include <Satellite/Kepler.h>
#include <memory>
#include <cstddef>
#include <SatelliteToolKit/SatelliteToolKit_TypeDef.h>

namespace SatelliteToolKitDetail {

struct MillisecondGrid {
    double startMjd, endMjd;
    long long durationMs;
    unsigned int stepMs;
    size_t count;
    double Elapsed(size_t index) const {
        return (index == count-1 ? durationMs : static_cast<long long>(index)*stepMs)/1000.0;
    }
    double Mjd(size_t index) const;
};
bool PrepareGrid(const BJTime& start, const BJTime& end, unsigned int stepMs,
                 MillisecondGrid& grid);
bool PrepareTwoBody(const Kepler& elements, double startMjd, double& beginSeconds,
                    std::unique_ptr<Satellite::CKepler>& orbit);

inline Aerospace::CDate ToDate(const BJTime& value)
{
    return Aerospace::CDate(value.nYear,value.uMonth,value.uDay,
                            value.uHour,value.uMinute,
                            value.uSecond + value.uMSecond*0.001);
}

// The caller has already checked the six-component sample at its boundary.
inline PV VectorToPV(const Math::CVector& value)
{
    return {{value(0),value(1),value(2)}, {value(3),value(4),value(5)}};
}

inline Math::CVector PVToVector(const PV& value)
{
    return Math::CVector(value.stP.dX,value.stP.dY,value.stP.dZ,
                          value.stV.dX,value.stV.dY,value.stV.dZ);
}

inline Math::CVector KeplerToVector(const Kepler& value)
{
    return Math::CVector(value.dA,value.dE,value.dI,value.dRAAN,value.dW,value.dMA);
}

inline Kepler VectorToKepler(const Math::CVector& value, const BJTime& epoch)
{
    return {epoch,value(0),value(1),value(2),value(3),value(4),value(5)};
}

bool J2000State(const Satellite_Element& elements, const BJTime& time,
                Math::CVector& state);

bool TwoBodyMilliseconds(const BJTime& start, const BJTime& end,
                         unsigned int stepMs, const Kepler& elements,
                         SatellitePos& result);

}
#endif
