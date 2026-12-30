#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace Math
{
struct SimplePolygonPoint
{
    double x = 0.0, y = 0.0, z = 0.0;
    SimplePolygonPoint() = default;
    SimplePolygonPoint(double xValue, double yValue, double zValue) : x(xValue), y(yValue), z(zValue) {}
    double operator[](std::size_t index) const { return index == 0 ? x : (index == 1 ? y : z); }
};

struct SimplePolygonMesh
{
    std::vector<SimplePolygonPoint> vertices;
    std::vector<std::uint32_t> indices;
};

namespace SimplePolygonDetail
{
struct Point2
{
    double x, y;
    Point2(double xValue, double yValue) : x(xValue), y(yValue) {}
};
inline SimplePolygonPoint operator-(const SimplePolygonPoint& a, const SimplePolygonPoint& b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
inline SimplePolygonPoint operator+(const SimplePolygonPoint& a, const SimplePolygonPoint& b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
inline SimplePolygonPoint& operator+=(SimplePolygonPoint& a, const SimplePolygonPoint& b) { a.x+=b.x; a.y+=b.y; a.z+=b.z; return a; }
inline Point2 operator-(const Point2& a, const Point2& b) { return {a.x-b.x,a.y-b.y}; }
inline double Length(const Point2& p) { return std::hypot(p.x,p.y); }
inline double Length(const SimplePolygonPoint& p) { return std::hypot(p.x,p.y,p.z); }
inline double Dot(const Point2& a, const Point2& b) { return a.x*b.x+a.y*b.y; }
inline SimplePolygonPoint Cross(const SimplePolygonPoint& a, const SimplePolygonPoint& b)
{
    return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};
}
}

// Input and retained output use caller-owned local Cartesian double coordinates,
// in metres. This routine does not perform CRS conversion or geodesic measures.
// The topology tolerance is max(0.1 micrometre, extent * 1e-12).
// Ear clipping of one simple ring in a stable dominant-axis local plane. A ring
// may be open/closed and either winding; holes and self intersections are rejected.
// Heights are retained, but triangulation is a display projection, not a surface
// reconstruction for arbitrary folded/non-planar rings.
inline bool TriangulateSimplePolygon(const std::vector<SimplePolygonPoint>& input, SimplePolygonMesh& out)
{
    using namespace SimplePolygonDetail;
    out = {};
    if(input.size() < 3 || input.size() > std::numeric_limits<std::uint32_t>::max()) return false;
    const auto origin = input.front();
    double extent = 0.0;
    for(const auto& p : input)
    {
        if(!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) return false;
        extent = std::max(extent, Length(p - origin));
    }
    if(!std::isfinite(extent) || !std::isfinite(extent * extent)) return false;
    const double distanceEpsilon = std::max(1.0e-7, extent * 1.0e-12);
    const double areaEpsilon = std::max(1.0e-14, extent * extent * 1.0e-12);
    std::vector<SimplePolygonPoint> local;
    local.reserve(input.size());
    for(const auto& p : input)
    {
        const auto q = p - origin;
        if(local.empty() || Length(q - local.back()) > distanceEpsilon) local.push_back(q);
    }
    if(local.size() > 1 && Length(local.front() - local.back()) <= distanceEpsilon) local.pop_back();
    if(local.size() < 3) return false;
    SimplePolygonPoint normal(0.0, 0.0, 0.0);
    for(std::size_t i = 0; i < local.size(); ++i) normal += Cross(local[i], local[(i + 1) % local.size()]);
    const double normalLength = Length(normal);
    if(!std::isfinite(normalLength) || normalLength <= areaEpsilon) return false;
    int drop = 0;
    if(std::abs(normal.y) > std::abs(normal[drop])) drop = 1;
    if(std::abs(normal.z) > std::abs(normal[drop])) drop = 2;
    const int x = (drop + 1) % 3, y = (drop + 2) % 3;
    const auto project = [&](const SimplePolygonPoint& p) { return Point2(p[x], p[y]); };
    const auto cross = [](const Point2& a, const Point2& b, const Point2& c)
    {
        return (b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x);
    };
    std::vector<Point2> plane;
    plane.reserve(local.size());
    for(const auto& p : local) plane.push_back(project(p));
    // Remove only intermediate collinear points, never a reversal/backtrack.
    bool changed = true;
    while(changed && local.size() > 3)
    {
        changed = false;
        for(std::size_t i = 0; i < local.size(); ++i)
        {
            const auto& a = plane[(i + local.size() - 1) % local.size()];
            const auto& b = plane[i];
            const auto& c = plane[(i + 1) % local.size()];
            if(std::abs(cross(a,b,c)) <= areaEpsilon && Dot(b-a,c-b) >= 0.0)
            {
                local.erase(local.begin() + i);
                plane.erase(plane.begin() + i);
                changed = true;
                break;
            }
        }
    }
    struct EdgeBounds { double minX, maxX, minY, maxY; };
    std::vector<EdgeBounds> bounds;
    bounds.reserve(plane.size());
    double twiceArea = 0.0;
    for(std::size_t i = 0; i < plane.size(); ++i)
    {
        const auto& a = plane[i];
        const auto& b = plane[i + 1 == plane.size() ? 0 : i + 1];
        if(Length(b-a) <= distanceEpsilon) return false;
        const auto& previous = plane[i == 0 ? plane.size() - 1 : i - 1];
        if(std::abs(cross(previous,a,b)) <= areaEpsilon && Dot(a-previous,b-a) <= 0.0) return false;
        twiceArea += a.x*b.y - a.y*b.x;
        bounds.push_back({std::min(a.x,b.x)-distanceEpsilon, std::max(a.x,b.x)+distanceEpsilon,
                          std::min(a.y,b.y)-distanceEpsilon, std::max(a.y,b.y)+distanceEpsilon});
    }
    const auto onSegment = [&](const EdgeBounds& edge, const Point2& p, double signedArea)
    {
        return std::abs(signedArea) <= areaEpsilon &&
            p.x >= edge.minX && p.x <= edge.maxX && p.y >= edge.minY && p.y <= edge.maxY;
    };
    for(std::size_t i = 0; i < plane.size(); ++i)
    {
        const auto& a = plane[i];
        const auto& b = plane[i + 1 == plane.size() ? 0 : i + 1];
        const auto& ab = bounds[i];
        for(std::size_t j = i + 1; j < plane.size(); ++j)
        {
            if(j == i + 1 || (i == 0 && j + 1 == plane.size())) continue;
            const auto& cd = bounds[j];
            // Expand both edges by the existing distance tolerance so endpoint
            // contact is still decided by the original oriented-area tests.
            if(ab.maxX < cd.minX || cd.maxX < ab.minX || ab.maxY < cd.minY || cd.maxY < ab.minY) continue;
            const auto& c = plane[j];
            const auto& d = plane[j + 1 == plane.size() ? 0 : j + 1];
            const double abC = cross(a,b,c), abD = cross(a,b,d), cdA = cross(c,d,a), cdB = cross(c,d,b);
            if(((abC > areaEpsilon && abD < -areaEpsilon) || (abC < -areaEpsilon && abD > areaEpsilon)) &&
               ((cdA > areaEpsilon && cdB < -areaEpsilon) || (cdA < -areaEpsilon && cdB > areaEpsilon))) return false;
            if(onSegment(ab,c,abC) || onSegment(ab,d,abD) ||
               onSegment(cd,a,cdA) || onSegment(cd,b,cdB)) return false;
        }
    }
    if(std::abs(twiceArea) <= areaEpsilon) return false;
    const double winding = twiceArea > 0.0 ? 1.0 : -1.0;
    std::vector<std::uint32_t> remaining;
    remaining.reserve(plane.size());
    for(std::uint32_t i = 0; i < plane.size(); ++i) remaining.push_back(i);
    std::vector<std::uint32_t> triangles;
    triangles.reserve((plane.size() - 2) * 3);
    while(remaining.size() > 3)
    {
        bool clipped = false;
        for(std::size_t i = 0; i < remaining.size(); ++i)
        {
            const std::uint32_t a = remaining[i == 0 ? remaining.size() - 1 : i - 1];
            const std::uint32_t b = remaining[i], c = remaining[i + 1 == remaining.size() ? 0 : i + 1];
            if(cross(plane[a],plane[b],plane[c]) * winding <= areaEpsilon) continue;
            bool contains = false;
            for(const auto p : remaining)
            {
                if(p == a || p == b || p == c) continue;
                // Most other ring vertices lie beyond the closing diagonal.
                // Keep the same area tolerance, including for very thin ears.
                if(cross(plane[c],plane[a],plane[p])*winding >= -areaEpsilon &&
                   cross(plane[a],plane[b],plane[p])*winding >= -areaEpsilon &&
                   cross(plane[b],plane[c],plane[p])*winding >= -areaEpsilon) { contains = true; break; }
            }
            if(contains) continue;
            triangles.insert(triangles.end(), {a,b,c});
            remaining.erase(remaining.begin() + i);
            clipped = true;
            break;
        }
        if(!clipped) return false;
    }
    if(cross(plane[remaining[0]],plane[remaining[1]],plane[remaining[2]])*winding <= areaEpsilon) return false;
    triangles.insert(triangles.end(), remaining.begin(), remaining.end());

    out.vertices.reserve(local.size());
    for(const auto& p : local) out.vertices.push_back(p + origin);
    out.indices = std::move(triangles);
    return true;
}
}
