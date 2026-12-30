#ifndef MATH_COMPENSATED_SUM_H
#define MATH_COMPENSATED_SUM_H

#include <cmath>

namespace Math
{
// Neumaier compensated accumulation. Add rejects non-finite input or an
// unrepresentable intermediate/final total atomically, preserving prior state.
// This value type owns no resources and requires no DLL or external runtime.
class CompensatedSum
{
public:
    bool Add(double value)
    {
        if(!std::isfinite(value)) return false;
        const double next = m_sum + value;
        if(!std::isfinite(next)) return false;
        const double remainder = std::abs(m_sum) >= std::abs(value) ?
            (m_sum - next) + value : (value - next) + m_sum;
        const double correction = m_correction + remainder;
        if(!std::isfinite(correction) || !std::isfinite(next + correction)) return false;
        m_sum = next; m_correction = correction;
        return true;
    }
    double Value() const { return m_sum + m_correction; }
private:
    double m_sum{}, m_correction{};
};
}
#endif
