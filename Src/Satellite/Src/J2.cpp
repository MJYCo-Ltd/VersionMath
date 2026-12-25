#include <VersionMathCommon.h>
#include <Satellite/J2.h>
#include "CommonAlgorithm.h"

using namespace Satellite;

CJ2::CJ2(double dA, double dE, double dI, double dRAAN, double dMA, double dAP)
    :m_dA(dA),m_dE(dE),m_dI(dI),m_dRAAN(dRAAN),m_dMA(dMA),m_dAP(dAP)
{
    PrepareEllipticState(m_dA,m_dE,m_dN,m_dFac,m_dV,m_vPV);

    const double cosInclination = cos(m_dI);
    const double denominator = 4*m_dA*m_dA*m_dFac*m_dFac*m_dFac*m_dFac;
    const double drift = 3*DJ2*m_dN*R_Earth*R_Earth/denominator;
    m_dOmega = -2*drift*cosInclination;
    m_dW = drift*(5*cosInclination*cosInclination-1);
    m_domega = m_dN + drift*(3*cosInclination*cosInclination-1)*m_dFac;
}

const Math::CVector &CJ2::CalPV(double dT)
{
    return PropagateEllipticState({m_dA,m_dE,m_dFac,m_dV,m_dMA,m_domega},
                           {nullptr,m_dI,m_dRAAN,m_dAP,m_dOmega,m_dW},dT,m_vPV);
}
