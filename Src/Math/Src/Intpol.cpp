#include <cstring>
#include <cmath>
using namespace std;
#include <Math/Vector.h>
#include <Math/Intpol.h>
#include <Math/MemPool.h>

using namespace Numerical;
using namespace Math;

namespace {
class InterpolationWorkspace
{
public:
    InterpolationWorkspace(int count, const double* nodes, const double* values)
        : m_data(nullptr)
    {
        if (count <= 0 || !nodes || !values)
            return;
        m_data = count <= 3 ? m_local : CMemPool::GetInstance()->Create<double>(count);
        if (m_data)
            memcpy(m_data,values,sizeof(*m_data)*count);
    }

    ~InterpolationWorkspace()
    {
        if (m_data && m_data != m_local)
            CMemPool::GetInstance()->Remove(m_data);
    }

    double* Data() { return m_data; }

private:
    InterpolationWorkspace(const InterpolationWorkspace&) = delete;
    InterpolationWorkspace& operator=(const InterpolationWorkspace&) = delete;
    double m_local[3];
    double* m_data;
};
}

/// 内维尔插值算法
double Intpol::ItNeville(int nNum, const double *pdX, const double *pdY, double dX0)
{
    int     i,k;                    // Loop counters
    InterpolationWorkspace workspace(nNum,pdX,pdY);
    double* p = workspace.Data();
    if (!p)
        return 0.;
    double dY0;

    /// Neville 插值算法
    for (k=1;k<nNum;++k)
    {
        for (i=nNum-1;i>=k;--i)
        {
            p[i] += (dX0-pdX[i])*(p[i]-p[i-1])/(pdX[i]-pdX[i-k]);
        }
    }

    dY0 = p[nNum-1];

    return(dY0);
}

/// 拉格朗日插值算法
double Intpol::ItLagrange(int nNum, const double *pdX, const double *pdY, double dX0)
{
    int i, j;
    double dY0(0);

    /// Lagrange 插值算法
    for (i = 0; i < nNum; ++i)
    {
        if (fabs(dX0 - pdX[i]) < 1e-8)
        {
            return pdY[i];
        }

        double X = 1;
        for (j = 0; j < nNum; ++j)
        {
            if (i != j)
            {
                X = X * (dX0 - pdX[j]) / (pdX[i] - pdX[j]);
            }
        }
        dY0 += X * pdY[i];
    }

    return (dY0);
}

/// 牛顿插值
double Intpol::ItNewton(int nNum, const double *pdX, const double *pdY, double dX0)
{
    int i, j;
    InterpolationWorkspace workspace(nNum,pdX,pdY);
    double* p = workspace.Data();
    if (!p)
        return 0.;
    double dY0;

    /// Newton 插值算法
    for (j = 0; j < nNum - 1; ++j)
    {
        for (i = nNum - 1; i > j; --i)
        {
            p[i] = (p[i] - p[i - 1]) / (pdX[i] - pdX[i - j - 1]);
        }
    }

    dY0 = p[nNum - 1];

    for (i = nNum - 2; i >= 0; --i)
    {
        dY0 = dY0 * (dX0 - pdX[i]) + p[i];
    }

    return (dY0);
}

namespace {
// Both public overloads share the original endpoint equations and nonuniform
// interior weights. Factor the node matrix once, then reuse one RHS per axis.
template<typename Sample, typename Store>
bool CubicSpline(int count, const double* nodes, unsigned int dimensions, double query,
                 Sample sample, Store store)
{
    if(count < 2 || !nodes || !std::isfinite(query))
        return false;
    for(int i = 0; i < count; ++i)
    {
        if(!std::isfinite(nodes[i]) ||
           (i > 0 && (!(nodes[i] > nodes[i-1]) || !std::isfinite(nodes[i]-nodes[i-1]))))
            return false;
    }
    if(!std::isfinite(nodes[count-1]-nodes[0]))
        return false;

    int interval = 0;
    while(interval < count-1 && nodes[interval] < query)
        ++interval;
    if(query <= nodes[0] || query >= nodes[count-1] || query == nodes[interval])
    {
        for(unsigned int axis = 0; axis < dimensions; ++axis)
            store(axis,sample(interval,axis));
        return true;
    }

    vector<double> workspace(size_t(count)*6);
    double* distance = workspace.data();
    double* step = distance + count;
    double* lower = step + count;
    double* upper = lower + count;
    double* pivot = upper + count;
    double* coefficient = pivot + count;
    distance[0] = step[0] = lower[0] = upper[0] = 0.;
    pivot[0] = 2.;
    for(int i = 1; i < count; ++i)
    {
        step[i] = nodes[i]-nodes[i-1];
        distance[i] = distance[i-1] + step[i];
    }
    for(int i = 1; i < count-1; ++i)
    {
        lower[i] = step[i]/(step[i]+step[i+1]);
        pivot[i] = 2.-lower[i]*upper[i-1];
        upper[i] = (1.-lower[i])/pivot[i];
    }
    lower[count-1] = 0.;
    pivot[count-1] = 2.;

    const double offset = query-nodes[0];
    for(unsigned int axis = 0; axis < dimensions; ++axis)
    {
        coefficient[0] = (3.*(sample(1,axis)-sample(0,axis))/step[1])/pivot[0];
        for(int i = 1; i < count; ++i)
        {
            const double rhs = i == count-1
                ? 3.*(sample(i,axis)-sample(i-1,axis))/step[i]
                : 3.*((1.-lower[i])*(sample(i,axis)-sample(i-1,axis))/step[i]
                    + lower[i]*(sample(i+1,axis)-sample(i,axis))/step[i+1]);
            coefficient[i] = (rhs-lower[i]*coefficient[i-1])/pivot[i];
        }
        for(int i = count-2; i >= 0; --i)
            coefficient[i] -= upper[i]*coefficient[i+1];

        const double left = offset-distance[interval-1];
        const double right = distance[interval]-offset;
        const double h = step[interval];
        store(axis,coefficient[interval-1]*right*right*left/(h*h)
            -coefficient[interval]*left*left*right/(h*h)
            +sample(interval-1,axis)*right*right*(2.*left+h)/(h*h*h)
            +sample(interval,axis)*left*left*(2.*right+h)/(h*h*h));
    }
    return true;
}
}

/// 三次样条插值
double Intpol::ItCubicSpline(int nNum, const double* pdX, const double* pdY, double dX0)
{
    double result = 0.;
    if(pdY)
        CubicSpline(nNum,pdX,1,dX0,
            [pdY](int row, unsigned int) { return pdY[row]; },
            [&result](unsigned int, double value) { result = value; });
    return result;
}

CVector Intpol::ItCubicSpline(const vector<double>& vX, const vector<CVector>& vY, double dX)
{
    if(vX.size() != vY.size() || vY.empty() || vY.front().Size() < 1)
        return CVector();
    const unsigned int dimensions = vY.front().Size();
    for(const CVector& value : vY)
    {
        if(value.Size() != dimensions)
            return CVector();
    }
    CVector result(dimensions);
    if(!CubicSpline(int(vX.size()),vX.data(),dimensions,dX,
        [&vY](int row, unsigned int axis) { return vY[row](axis); },
        [&result](unsigned int axis, double value) { result(axis) = value; }))
        return CVector();
    return result;
}
