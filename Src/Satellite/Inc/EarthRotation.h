#ifndef VERSIONMATH_EARTH_ROTATION_H
#define VERSIONMATH_EARTH_ROTATION_H
#include <cmath>
#include <Satellite/IRESInfo.h>
#include <Satellite/TimeSys.h>
#include <VersionMathCommon.h>
#include <sofa.h>

namespace SatelliteDetail {
struct EarthOrientation
{
    double mjdUT1;
    double poleX;
    double poleY;
};

/// 极移矩阵
inline void PoleMatrix (const double& dX, const double& dY, double dTemp[3][3])
{
    iauRy(-dX,dTemp);
    iauRx(-dY,dTemp);
}

inline EarthOrientation GetEarthOrientation(double mjdUTC)
{
    Aerospace::BulletinB bulletin;
    Aerospace::CIRESInfo::GetInstance()->GetBulletinB(mjdUTC,bulletin);
    return {mjdUTC + bulletin.dUT1_UTC/DAYSEC,
            bulletin.dPX*DAS2R, bulletin.dPY*DAS2R};
}

// SOFA-derived project calculation, not official SOFA and not endorsed by SOFA.
// Retains the former nut80.c lunar-node expression, but uses the official
// four-argument iauNut80. The project's equinox correction uses eps+deps and
// -0.000009 (unlike iauEqeq94). Full license: Inc/Math/Sofa/sofa.h.
inline double ProjectPrecessionNutation(double Mjd_TT, double matrix[3][3])
{
    double precession[3][3], nutation[3][3];
    iauPmat76(DJM0, Mjd_TT, precession);
    double dpsi, deps;
    iauNut80(DJM0, Mjd_TT, &dpsi, &deps);
    const double eps = iauObl80(DJM0, Mjd_TT);
    iauNumat(eps, dpsi, deps, nutation);
    iauRxr(nutation, precession, matrix);

    const double t = ((DJM0 - DJ00) + Mjd_TT) / DJC;
    const double om = iauAnpm(
        (450160.280 + (-482890.539 + (7.455 + 0.008 * t) * t) * t)
        * DAS2R + std::fmod(-5.0 * t, 1.0) * D2PI);
    return dpsi*std::cos(eps+deps) + DAS2R*(0.00264*std::sin(om) - 0.000009*std::sin(om+om));
}

inline void EarthRotations(double mjd, double teme[3][3], double j2000[3][3])
{
    if (mjd < 1) {
        if (teme) iauIr(teme);
        if (j2000) iauIr(j2000);
        return;
    }
    const EarthOrientation orientation = GetEarthOrientation(mjd);
    const double gmst = iauGmst82(DJM0,orientation.mjdUT1);
    if (teme) {
        iauIr(teme);
        iauRz(gmst,teme);
        PoleMatrix(orientation.poleX,orientation.poleY,teme);
    }
    if (j2000) {
        const Aerospace::CTimeSys time(mjd);
        const double correction = ProjectPrecessionNutation(time.GetTT(),j2000);
        iauRz(iauAnp(gmst + correction),j2000);
        PoleMatrix(orientation.poleX,orientation.poleY,j2000);
    }
}
}
#endif
