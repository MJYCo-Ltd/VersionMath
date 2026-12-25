#ifndef GISMATH_COMMON_H
#define GISMATH_COMMON_H
#include "geodesic.h"
#include <VersionMathCommon.h>
#include <GisMath/GisMath.h>
#include <sofa.h>

// Immutable process-wide ellipsoid snapshot, valid for the library lifetime.
const geod_geodesic& CurrentEllipsoid();
bool GisLBH2XYZ(const geod_geodesic& ellipsoid, double lon, double lat, double height,
                double& x, double& y, double& z);
bool GisXYZ2LBH(const geod_geodesic& ellipsoid, double x, double y, double z,
                double& lon, double& lat, double& height);
const double        M2KM(1e-3);    /// 米到千米的转换
const double        M2NMI(1/1852.);/// 米到海里的转换
const double        Msqu2KMsqu(1e-6);  /// 平方米到平方千米的转换


#endif // GISMATH_COMMON_H
