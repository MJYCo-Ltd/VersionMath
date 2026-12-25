#include <Math/Matrix.h>
#include <Math/Quaternion.h>
#include <Math/EulerAngle.h>
#include <sofa.h>

using namespace Math;

CEulerAngle::CEulerAngle(const CMatrix& rMatrix,EULERROTATE type):
    m_emOriginalType(type),m_matRote(rMatrix)
{
}

CEulerAngle::CEulerAngle(const Euler_Rotate &stRotate, EULERROTATE type):
    m_emOriginalType(type),m_stRotate(stRotate)
{
    m_matRote = CreateMatrix(m_stRotate.dA,m_stRotate.dB,m_stRotate.dC,m_emOriginalType);
}

CEulerAngle::CEulerAngle(double dA, double dB, double dC, EULERROTATE type):
    m_emOriginalType(type)
{
    m_stRotate.dA = dA;
    m_stRotate.dB = dB;
    m_stRotate.dC = dC;

    m_matRote = CreateMatrix(m_stRotate.dA,m_stRotate.dB,m_stRotate.dC,m_emOriginalType);
}

CEulerAngle::~CEulerAngle()
{
}

/// 通过角A、角B、角C角度值，以及旋转类型，计算旋转矩阵
CMatrix CEulerAngle::CreateMatrix(double dA, double dB, double dC, EULERROTATE type)
{
    double dTemp[3][3];
    iauIr(dTemp);
    static const unsigned int axes[][3] = {
        {0,1,0}, {0,1,2}, {0,2,0}, {0,2,1},
        {1,0,1}, {1,0,2}, {1,2,0}, {1,2,1},
        {2,0,1}, {2,0,2}, {2,1,0}, {2,1,2}
    };
    const int sequence = static_cast<int>(type);
    if (sequence >= E121 && sequence <= E323)
    {
        const double angles[3] = {dA,dB,dC};
        for (unsigned int i=0; i<3; ++i)
        {
            switch (axes[sequence][i])
            {
            case 0: iauRx(angles[i],dTemp); break;
            case 1: iauRy(angles[i],dTemp); break;
            case 2: iauRz(angles[i],dTemp); break;
            }
        }
    }

    CMatrix tmpMatrix(dTemp,3,3);
    return(tmpMatrix);
}
