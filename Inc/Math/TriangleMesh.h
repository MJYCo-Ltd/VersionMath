#ifndef MATH_TRIANGLE_MESH_H
#define MATH_TRIANGLE_MESH_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace Math
{
// Parameters use the supplied direction's scale; normalization is optional.
struct TriangleTolerance
{
    double determinant{1e-14};
    bool relativeDeterminant{true};
    bool inclusiveDeterminantThreshold{true};
    double edge{1e-7};
};
struct RayTriangleTolerance : TriangleTolerance
{
    double minimumDistance{0.0};
    bool includeMinimumDistance{true};
};

namespace TriangleMeshDetail
{
using Point = std::array<double, 3>;
template<class Vertex> inline Point PointOf(const Vertex& v)
{ return {double(v[0]), double(v[1]), double(v[2])}; }
inline bool Finite(const Point& v)
{ return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]); }
inline Point Subtract(const Point& a, const Point& b)
{ return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline Point Cross(const Point& a, const Point& b)
{ return {a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]}; }
inline double Dot(const Point& a, const Point& b)
{ return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
inline double Length(const Point& v)
{ return std::hypot(v[0], v[1], v[2]); }
inline double QueryDirectionLength(const Point& origin, const Point& direction, const TriangleTolerance& tolerance)
{
    if(!Finite(origin) || !Finite(direction) ||
       !std::isfinite(tolerance.determinant) || tolerance.determinant < 0.0 ||
       !std::isfinite(tolerance.edge) || tolerance.edge < 0.0) return 0.0;
    const double length = Length(direction);
    return std::isfinite(length) ? length : 0.0;
}
template<class Vertex>
inline bool IntersectTriangle(const Point& origin, const Point& direction,
    const Vertex& first, const Vertex& second, const Vertex& third,
    double directionLength, double& parameter, const TriangleTolerance& tolerance)
{
    const auto a = PointOf(first), b = PointOf(second), c = PointOf(third);
    if(!Finite(a) || !Finite(b) || !Finite(c)) return false;
    const auto e1 = Subtract(b, a), e2 = Subtract(c, a), p = Cross(direction, e2);
    const double determinant = Dot(e1, p);
    const double threshold = tolerance.relativeDeterminant
        ? tolerance.determinant * Length(e1) * Length(e2) * directionLength : tolerance.determinant;
    if(!std::isfinite(determinant) || determinant == 0.0 || !std::isfinite(threshold) ||
       (tolerance.inclusiveDeterminantThreshold ? std::abs(determinant) <= threshold : std::abs(determinant) < threshold))
        return false;
    const auto offset = Subtract(origin, a), q = Cross(offset, e1);
    const double u = Dot(offset, p) / determinant, v = Dot(direction, q) / determinant;
    const double distance = Dot(e2, q) / determinant;
    if(!std::isfinite(u) || !std::isfinite(v) || !std::isfinite(distance) ||
       u < -tolerance.edge || v < -tolerance.edge || u + v > 1.0 + tolerance.edge) return false;
    parameter = distance;
    return true;
}
template<class Vertex>
inline bool IntersectRay(const Point& origin, const Point& direction,
    const Vertex& first, const Vertex& second, const Vertex& third,
    double directionLength, double& nearest, const RayTriangleTolerance& tolerance)
{
    double distance;
    if(!IntersectTriangle(origin, direction, first, second, third,
        directionLength, distance, tolerance) ||
       (tolerance.includeMinimumDistance ? distance < tolerance.minimumDistance : distance <= tolerance.minimumDistance) ||
       distance >= nearest) return false;
    nearest = distance;
    return true;
}
}

// An infinite line accepts positive, zero and negative parameters. Failure
// leaves parameter unchanged, including outside-face and degenerate inputs.
template<class Vertex>
inline bool IntersectLineTriangle(const std::array<double, 3>& origin,
    const std::array<double, 3>& direction, const Vertex& first, const Vertex& second,
    const Vertex& third, double& parameter, const TriangleTolerance& tolerance = {})
{
    const double directionLength = TriangleMeshDetail::QueryDirectionLength(origin, direction, tolerance);
    return directionLength != 0.0 && TriangleMeshDetail::IntersectTriangle(
        origin, direction, first, second, third, directionLength, parameter, tolerance);
}

template<class Vertex>
inline bool IntersectRayTriangle(const std::array<double, 3>& origin,
    const std::array<double, 3>& direction, const Vertex& first, const Vertex& second,
    const Vertex& third, double& nearest, const RayTriangleTolerance& tolerance = {})
{
    if(std::isnan(nearest) || nearest < 0.0 ||
       !std::isfinite(tolerance.minimumDistance) || tolerance.minimumDistance < 0.0) return false;
    const double directionLength = TriangleMeshDetail::QueryDirectionLength(origin, direction, tolerance);
    if(directionLength == 0.0) return false;
    return TriangleMeshDetail::IntersectRay(origin, direction, first, second, third,
        directionLength, nearest, tolerance);
}

// Owns only topology acceleration, never a duplicate vertex/index buffer.
// Build again after changing either buffer. Invalid builds produce an empty index.
class TriangleMeshIndex
{
public:
    template<class Vertex>
    void Build(const std::vector<Vertex>& vertices, const std::vector<std::uint32_t>& indices)
    {
        m_tree.clear(); m_triangles.clear(); m_vertexCount = 0; m_indexCount = 0;
        if(indices.empty() || indices.size() % 3 != 0) return;
        for(const auto index : indices)
            if(index >= vertices.size() || !TriangleMeshDetail::Finite(TriangleMeshDetail::PointOf(vertices[index]))) return;
        m_triangles.resize(indices.size() / 3);
        std::iota(m_triangles.begin(), m_triangles.end(), std::size_t{0});
        m_vertexCount = vertices.size(); m_indexCount = indices.size();
        BuildBranch(vertices, indices, 0, m_triangles.size());
    }

    template<class Vertex>
    bool Intersect(const std::vector<Vertex>& vertices, const std::vector<std::uint32_t>& indices,
        const std::array<double, 3>& origin, const std::array<double, 3>& direction, double& nearest) const
    {
        using namespace TriangleMeshDetail;
        const RayTriangleTolerance tolerance;
        const double directionLength = QueryDirectionLength(origin, direction, tolerance);
        if(m_tree.empty() || vertices.size() != m_vertexCount || indices.size() != m_indexCount ||
           directionLength == 0.0 ||
           std::isnan(nearest) || nearest < 0.0) return false;
        // Midpoint splits stop at <=8 faces; DFS holds one sibling per level
        // plus the current node, so size_t's value bits bound the stack size.
        std::array<std::size_t, std::numeric_limits<std::size_t>::digits> stack;
        std::size_t stackSize = 1;
        stack[0] = 0;
        bool found = false;
        while(stackSize != 0)
        {
            const auto& branch = m_tree[stack[--stackSize]];
            double low = 0.0, high = nearest;
            for(int axis = 0; axis < 3; ++axis)
            {
                // Barycentric edge slack can extend a face beyond its bounds.
                // Scale that slack with the box, plus coordinate-rounding error;
                // no physical length unit is assumed by this index.
                const double padding = 2.0 * tolerance.edge * (branch.maximum[axis] - branch.minimum[axis]) +
                    16.0 * std::numeric_limits<double>::epsilon() *
                    std::max(std::abs(branch.minimum[axis]), std::abs(branch.maximum[axis]));
                const double minimum = branch.minimum[axis] - padding, maximum = branch.maximum[axis] + padding;
                if(direction[axis] == 0.0)
                {
                    if(origin[axis] < minimum || origin[axis] > maximum) { high = -1.0; break; }
                }
                else
                {
                    double a = (minimum - origin[axis]) / direction[axis], b = (maximum - origin[axis]) / direction[axis];
                    if(a > b) std::swap(a, b);
                    low = std::max(low, a); high = std::min(high, b);
                }
                if(high < low) break;
            }
            if(high < low) continue;
            if(branch.left != 0) { stack[stackSize++] = branch.left; stack[stackSize++] = branch.right; }
            else for(auto i = branch.begin; i < branch.end; ++i)
            {
                const auto offset = m_triangles[i] * 3;
                const auto a = indices[offset], b = indices[offset + 1], c = indices[offset + 2];
                // A caller may have replaced its index buffer since Build.
                // Such input must never dereference an invalid vertex.
                if(a >= vertices.size() || b >= vertices.size() || c >= vertices.size()) continue;
                if(IntersectRay(origin, direction, vertices[a], vertices[b], vertices[c],
                    directionLength, nearest, tolerance)) found = true;
            }
        }
        return found;
    }

private:
    struct Branch
    {
        std::array<double, 3> minimum, maximum;
        std::size_t begin{}, end{}, left{}, right{};
    };
    template<class Vertex>
    std::size_t BuildBranch(const std::vector<Vertex>& vertices, const std::vector<std::uint32_t>& indices,
        std::size_t begin, std::size_t end)
    {
        Branch branch;
        branch.begin = begin; branch.end = end;
        branch.minimum.fill(std::numeric_limits<double>::max());
        branch.maximum.fill(std::numeric_limits<double>::lowest());
        for(auto i = begin; i < end; ++i)
            for(int corner = 0; corner < 3; ++corner)
            {
                const auto& point = vertices[indices[m_triangles[i] * 3 + corner]];
                for(int axis = 0; axis < 3; ++axis)
                {
                    branch.minimum[axis] = std::min(branch.minimum[axis], double(point[axis]));
                    branch.maximum[axis] = std::max(branch.maximum[axis], double(point[axis]));
                }
            }
        const auto index = m_tree.size();
        m_tree.push_back(branch);
        if(end - begin > 8)
        {
            const auto extent = TriangleMeshDetail::Subtract(branch.maximum, branch.minimum);
            const int axis = extent[0] >= extent[1] && extent[0] >= extent[2] ? 0 : (extent[1] >= extent[2] ? 1 : 2);
            const auto middle = begin + (end - begin) / 2;
            std::nth_element(m_triangles.begin() + begin, m_triangles.begin() + middle, m_triangles.begin() + end,
                [&](std::size_t a, std::size_t b)
                {
                    double ca = 0.0, cb = 0.0;
                    for(int k = 0; k < 3; ++k)
                    {
                        ca += double(vertices[indices[a * 3 + k]][axis]);
                        cb += double(vertices[indices[b * 3 + k]][axis]);
                    }
                    return ca < cb;
                });
            const auto left = BuildBranch(vertices, indices, begin, middle);
            const auto right = BuildBranch(vertices, indices, middle, end);
            m_tree[index].left = left; m_tree[index].right = right;
        }
        return index;
    }
    std::size_t m_vertexCount{}, m_indexCount{};
    std::vector<std::size_t> m_triangles;
    std::vector<Branch> m_tree;
};
}
#endif
