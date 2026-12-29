#ifndef GISMATH_TERRAIN_GRID_H
#define GISMATH_TERRAIN_GRID_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <vector>

namespace GisMath
{
// Coordinate-free topology for validated north-row-first vertex grids.
// Callers validate dimensions, sample storage and finite/nonmissing values.
namespace TerrainGridTopology
{
using Triangle = std::array<std::uint32_t, 3>;

inline bool IsMissing(double value, const std::optional<double>& marker)
{
    return marker && (value == *marker || (std::isnan(value) && std::isnan(*marker)));
}
inline bool IsPresent(const Triangle& triangle, const double* elevations,
    const std::optional<double>& marker)
{
    return std::all_of(triangle.begin(), triangle.end(),
        [&](std::uint32_t index) { return !IsMissing(elevations[index], marker); });
}
inline std::array<Triangle, 2> CellTriangles(std::uint32_t northWest, std::uint32_t columns)
{
    const auto northEast = northWest + 1, southWest = northWest + columns, southEast = southWest + 1;
    return {Triangle{northWest, southWest, southEast}, Triangle{northWest, southEast, northEast}};
}
template<class Visitor>
void ForEachTriangle(std::uint32_t columns, std::uint32_t rows, Visitor&& visitor)
{
    for(std::uint32_t row = 0; row + 1 < rows; ++row)
        for(std::uint32_t col = 0; col + 1 < columns; ++col)
        {
            const auto faces = CellTriangles(row * columns + col, columns);
            for(unsigned half = 0; half < 2; ++half)
                visitor(col, row, half, faces[half]);
        }
}
}

// Non-owning, north-row-first geographic samples. Coordinates and increments
// are longitude/latitude DEGREES; elevations use the caller's consistent unit.
// This API does not infer or transform a CRS or a vertical datum. The backing
// samples must stay alive and immutable throughout the TerrainGrid lifetime.
struct TerrainGridView
{
    std::uint32_t columns{}, rows{};
    double westCenter{}, southCenter{};
    double longitudeStep{}, latitudeStep{};
    const double* elevations{};
    std::size_t elevationCount{};
    std::optional<double> noData;
};

enum class TerrainGridError
{
    None, Dimensions, SampleCount, Geometry, NoDataMarker, Elevation
};
enum class TerrainGridStatus
{
    Valid, OutsideCoverage, NoData, InvalidCoordinate, InvalidGrid
};
struct TerrainGridSample
{
    TerrainGridStatus status{TerrainGridStatus::InvalidGrid};
    double height{std::numeric_limits<double>::quiet_NaN()};
};

// A validated immutable view; construction performs the only full-grid scan.
// Sampling is O(1), including shared-edge lookup in at most four cells.
class TerrainGrid
{
public:
    TerrainGrid() = default;
    explicit TerrainGrid(TerrainGridView view) : m_view(view), m_error(Validate(view)) {}

    bool IsValid() const { return m_error == TerrainGridError::None; }
    TerrainGridError ValidationError() const { return m_error; }
    const TerrainGridView& View() const { return m_view; }

    static bool IsMissing(double value, const std::optional<double>& marker)
    {
        return TerrainGridTopology::IsMissing(value, marker);
    }

    // Indices are CCW viewed from above in longitude-east/latitude-north axes.
    // A cell has the fixed NW-SE diagonal. No triangle includes a NoData vertex.
    std::vector<std::uint32_t> BuildIndices() const
    {
        std::vector<std::uint32_t> indices;
        if(!IsValid()) return indices;
        ForEachTriangle([&](std::uint32_t, std::uint32_t, unsigned,
            const std::array<std::uint32_t, 3>& triangle, bool valid)
        {
            if(valid) indices.insert(indices.end(), triangle.begin(), triangle.end());
        });
        return indices;
    }

    // Visits every cell face, including missing faces. Cell rows are north-first;
    // half 0 contains SW, half 1 contains NE. References last only for the call.
    // Returns false for an invalid view and does not invoke the visitor then.
    template<class Visitor>
    bool ForEachTriangle(Visitor&& visitor) const
    {
        if(!IsValid()) return false;
        TerrainGridTopology::ForEachTriangle(m_view.columns, m_view.rows,
            [&](std::uint32_t col, std::uint32_t row, unsigned half,
                const TerrainGridTopology::Triangle& triangle)
            {
                visitor(col, row, half, triangle, ValidTriangle(triangle));
            });
        return true;
    }

    bool IsValidTriangle(const std::array<std::uint32_t, 3>& indices) const
    {
        if(!IsValid()) return false;
        for(auto index : indices) if(index >= m_view.elevationCount) return false;
        return ValidTriangle(indices);
    }
    TerrainGridSample Sample(double longitudeDegrees, double latitudeDegrees) const
    {
        TerrainGridSample sample;
        if(!IsValid()) return sample;
        if(!ValidCoordinate(longitudeDegrees, latitudeDegrees))
        { sample.status = TerrainGridStatus::InvalidCoordinate; return sample; }
        const double north = m_view.southCenter + (m_view.rows - 1) * m_view.latitudeStep;
        double x = (longitudeDegrees - m_view.westCenter) / m_view.longitudeStep;
        double y = (north - latitudeDegrees) / m_view.latitudeStep;
        // Compensate cancellation of double geographic coordinates only,
        // capped at 0.001 cell so tiny steps cannot make the tolerance infinite.
        const double toleranceX = std::min(1e-3, 16 * std::numeric_limits<double>::epsilon() *
            std::max(1.0, std::abs(longitudeDegrees)) / m_view.longitudeStep);
        const double toleranceY = std::min(1e-3, 16 * std::numeric_limits<double>::epsilon() *
            std::max(1.0, std::abs(latitudeDegrees)) / m_view.latitudeStep);
        if(x < -toleranceX || y < -toleranceY ||
           x > m_view.columns - 1 + toleranceX || y > m_view.rows - 1 + toleranceY)
        { sample.status = TerrainGridStatus::OutsideCoverage; return sample; }
        if(std::abs(x - std::round(x)) <= toleranceX) x = std::round(x);
        if(std::abs(y - std::round(y)) <= toleranceY) y = std::round(y);
        x = std::clamp(x, 0.0, double(m_view.columns - 1));
        y = std::clamp(y, 0.0, double(m_view.rows - 1));
        sample.status = TerrainGridStatus::NoData;
        // Valid isolated survey vertices remain queryable, but create no face.
        if(x == std::floor(x) && y == std::floor(y))
        {
            const double value = m_view.elevations[std::size_t(y) * m_view.columns + std::size_t(x)];
            if(IsMissing(value, m_view.noData)) return sample;
            sample.status = TerrainGridStatus::Valid;
            sample.height = value;
            return sample;
        }
        const auto column = std::int64_t(std::floor(x)), row = std::int64_t(std::floor(y));
        for(auto r : {row, row - 1})
            for(auto c : {column, column - 1})
            {
                if(r < 0 || c < 0 || r + 1 >= m_view.rows || c + 1 >= m_view.columns) continue;
                const double u = x - double(c), v = y - double(r);
                if(u < 0 || u > 1 || v < 0 || v > 1) continue;
                const auto triangles = TerrainGridTopology::CellTriangles(
                    std::uint32_t(r) * m_view.columns + std::uint32_t(c), m_view.columns);
                for(int half = 0; half < 2; ++half)
                {
                    const double diagonalTolerance = toleranceX + toleranceY;
                    if((half == 0 && v + diagonalTolerance < u) ||
                       (half == 1 && v > u + diagonalTolerance)) continue;
                    const auto& indices = triangles[half];
                    if(!ValidTriangle(indices)) continue;
                    std::array<double, 3> weights = half == 0 ?
                        std::array<double, 3>{1.0 - v, v - u, u} :
                        std::array<double, 3>{1.0 - u, v, u - v};
                    // A shared diagonal can differ by subtraction rounding.
                    for(auto& weight : weights) weight = std::max(0.0, weight);
                    const double total = weights[0] + weights[1] + weights[2];
                    for(auto& weight : weights) weight /= total;
                    sample.status = TerrainGridStatus::Valid;
                    sample.height = weights[0] * m_view.elevations[indices[0]] +
                        weights[1] * m_view.elevations[indices[1]] +
                        weights[2] * m_view.elevations[indices[2]];
                    return sample;
                }
            }
        return sample;
    }

    double Height(double longitudeDegrees, double latitudeDegrees) const
    { return Sample(longitudeDegrees, latitudeDegrees).height; }

private:
    using CellTriangle = TerrainGridTopology::Triangle;
    bool ValidTriangle(const CellTriangle& triangle) const
    {
        return TerrainGridTopology::IsPresent(triangle, m_view.elevations, m_view.noData);
    }
    static bool ValidCoordinate(double lon, double lat)
    {
        return std::isfinite(lon) && std::isfinite(lat) &&
            lon >= -180.0 && lon <= 180.0 && lat >= -90.0 && lat <= 90.0;
    }
    static TerrainGridError Validate(const TerrainGridView& view)
    {
        const auto count = std::uint64_t(view.columns) * view.rows;
        if(view.columns < 2 || view.rows < 2 || count > std::numeric_limits<std::uint32_t>::max())
            return TerrainGridError::Dimensions;
        if(!view.elevations || count != view.elevationCount) return TerrainGridError::SampleCount;
        const double east = view.westCenter + (view.columns - 1) * view.longitudeStep;
        const double north = view.southCenter + (view.rows - 1) * view.latitudeStep;
        if(!ValidCoordinate(view.westCenter, view.southCenter) || !ValidCoordinate(east, north) ||
           !std::isfinite(view.longitudeStep) || !std::isfinite(view.latitudeStep) ||
           view.longitudeStep <= 0.0 || view.latitudeStep <= 0.0 ||
           east <= view.westCenter || north <= view.southCenter)
            return TerrainGridError::Geometry;
        if(view.noData && std::isinf(*view.noData)) return TerrainGridError::NoDataMarker;
        for(std::size_t i = 0; i < view.elevationCount; ++i)
            if(!IsMissing(view.elevations[i], view.noData) && !std::isfinite(view.elevations[i]))
                return TerrainGridError::Elevation;
        return TerrainGridError::None;
    }
    TerrainGridView m_view;
    TerrainGridError m_error{TerrainGridError::Dimensions};
};
}
#endif
