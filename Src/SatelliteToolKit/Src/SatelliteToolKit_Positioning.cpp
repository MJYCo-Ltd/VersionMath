#include <cmath>
#include <limits>
#include <VersionMathCommon.h>
#include <Math/VecMat.h>
#include <GisMath/GisMath.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include "../Inc/OrbitSampling.h"

/// 计算
std::vector<double> CalPDOP(const std::vector<Satellite_Element>& vSatellite,
                      const BJTime& stStartTime,
                      const BJTime& stEndTime,
                      double dDeltaTime,
                      const Pos& rPos)
{
    const double milliseconds = dDeltaTime*1000.0;
    if (vSatellite.empty() || !std::isfinite(milliseconds) || milliseconds <= 0.0 ||
        milliseconds > (std::numeric_limits<unsigned int>::max)())
        return {};
    const unsigned int stepMs = static_cast<unsigned int>(std::llround(milliseconds));
    if (stepMs == 0)
        return {};

    std::vector<SatellitePos> vPos;
    vPos.resize(vSatellite.size());

    /// 计算卫星的位置
    for(size_t i=0; i<vSatellite.size(); ++i)
    {
        const Satellite_Element& one = vSatellite[i];
        switch(one.elemType)
        {
        case SAT_TLE:
            if (!SGP4(stStartTime,stEndTime,stepMs,one.stTLE.sLine1,one.stTLE.sLine2,vPos[i]))
                return {};
            break;
        case SAT_TWOBODY:
            if (!SatelliteToolKitDetail::TwoBodyMilliseconds(stStartTime,stEndTime,stepMs,
                                                            one.stKepler,vPos[i]))
                return {};
            break;
        case SAT_PV:
        default:
            return {};
        }
    }

    Pos v3D;
    if (!GisMath::LBH2XYZ(rPos.dX*DD2R, rPos.dY*DD2R, rPos.dZ, v3D.dX, v3D.dY, v3D.dZ))
        return {};

    std::vector<double> vPDOP;
    const size_t sampleCount = vPos[0].vECF.size();
    vPDOP.resize(sampleCount);

    Pos vSat3D;

    Math::CVector vStation3D(v3D.dX,v3D.dY,v3D.dZ),v4(4),v3(3);
    v4(3) = -1;

    std::vector<Math::CVector> vAllVisibleSat;
    vAllVisibleSat.reserve(vPos.size());

    for(size_t nIndex=0; nIndex<sampleCount; ++nIndex)
    {
        vAllVisibleSat.clear();
        for(size_t j=0; j<vPos.size(); ++j)
        {
            vSat3D = vPos[j].vECF[nIndex].stP;

            /// 只有对地面位置可见的星才参与pdop计算
            if(IsVisible(vSat3D,v3D,5*DD2R))
            {
                Math::CVector vSat(vSat3D.dX,vSat3D.dY,vSat3D.dZ);
                v3 = vSat-vStation3D;
                v3.Normalize();
                v4.Set(v3(0),v3(1),v3(2));
                vAllVisibleSat.push_back(v4);
            }
        }

        /// 如果有超过一个星可见
        if(vAllVisibleSat.size() > 0)
        {
            Math::CMatrix matA(vAllVisibleSat.size(),4);
            for(int j=vAllVisibleSat.size()-1; j>-1; --j)
            {
                matA.SetRow(j,vAllVisibleSat[j]);
            }

            /// 算法参见 https://en.wikipedia.org/wiki/Dilution_of_precision_(navigation)
            Math::CMatrix matResult = Math::CVecMat::Inv(Math::CVecMat::Transp(matA) * matA);
            if (!matResult)
                return {};

            vPDOP[nIndex] = sqrt(matResult(0,0)+matResult(1,1)+matResult(2,2));
        }
        else
        {
            vPDOP[nIndex]=0;
        }
    }
    return(vPDOP);
}
