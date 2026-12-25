#ifndef SATELLITETOOLKIT_ORBITSAMPLING_H
#define SATELLITETOOLKIT_ORBITSAMPLING_H

#include <Math/Vector.h>
#include <Math/VecMat.h>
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
    struct Time { double mjd, elapsed; };
    Time Sample(size_t index) const;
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

inline Math::CVector OrbitDirection(const Math::CMatrix& frame, double angle)
{
    Math::CVector local = Math::CVector(1,0,0) * Math::CVecMat::R_z(angle);
    Math::CVector global = local * frame;
    global.Normalize();
    return global;
}

inline void SetOrbitVelocity(Math::CVector& state, const Math::CVector& direction, double speed)
{
    const Math::CVector velocity = speed * direction;
    state(3) = velocity(0);
    state(4) = velocity(1);
    state(5) = velocity(2);
}

}
#endif
