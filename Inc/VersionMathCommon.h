#ifndef _INCLUDE_VERSION_MATH_COMMON_H
#define _INCLUDE_VERSION_MATH_COMMON_H

/* T0 */
#define T0 (-273.20)

#include "Math/Sofa/sofam.h"

/* J2摄动系数 */
#define DJ2 (1.08263e-3)

/* Speed of light  [m/s] IAU 1976 */
#define DLIGHT CMPS
#define SECDAY (1.0/DAYSEC)

// Gravitational coefficient
// [m^3/s^2] JGM3
#define GM_Earth (398600.4415e+9)
//#define GM_Sun      = 1.32712438e+20    // [m^3/s^2] IAU 1976
//#define GM_Moon     = GM_Earth/81.300587// [m^3/s^2] DE200
 // [m^3/s^2] STK
#define GM_Sun   (1.327122e+20)
// [m^3/s^2] STK
#define GM_Moon  (4.902801076e+12)

#define DF_ZERO (1e-12)
/*6378.137e3*/// Radius Earth [m] WGS-84
#define R_Earth  (6378137.0000000000)
#define R_Earth2 (6356752.314245179)

// Radius Sun [m]
#define R_Sun (695990000.)
// Radius Moon [m]
#define R_Moon (1738000.)
// Solar radiation pressure at 1 AU
// [N/m^2]  (~1367 W/m^2) IERS 96
#define P_Sol (4.560E-6)

/* Reference ellipsoids */
#define BJ54 (4)
#define CGCS2000 (5)
#endif
