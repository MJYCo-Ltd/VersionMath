#ifndef HYDROLOGY_VOLUMES_H
#define HYDROLOGY_VOLUMES_H

#include <GisMath/TerrainGrid.h>
#include <Math/CompensatedSum.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <initializer_list>
#include <optional>
#include <string>
#include <vector>

namespace Hydrology
{
struct Layout
{
    std::uint32_t columns{}, rows{};
    double westCenter{}, southCenter{}, longitudeStep{}, latitudeStep{};
    std::string horizontalCrs;
};
struct Source
{
    std::string projectId, sourceId;
    std::uint64_t version{};
    std::string horizontalCrs, verticalDatum, elevationUnit;
};
struct Survey { Source source; GisMath::TerrainGridView grid; };
struct Cell
{
    bool included{};
    double southWestM2{}, northEastM2{};
};
// North-first cell rows, (columns-1)*(rows-1) entries. Each included cell
// supplies two strictly positive CONFIRMED HORIZONTAL areas in square metres:
// SW = (NW,SW,SE), NE = (NW,SE,NE). Excluded cells' finite nonnegative areas
// are ignored. This API neither derives areas from degrees nor projects data.
struct Domain
{
    std::string projectId, boundaryId;
    std::uint64_t boundaryVersion{};
    std::string areaSourceId;
    std::uint64_t areaVersion{};
    std::string areaUnit;
    Layout layout;
    std::vector<Cell> cells;
};
struct Levels
{
    std::string projectId, sourceId;
    std::uint64_t version{};
    std::string verticalDatum, unit;
    std::vector<double> values;
};
enum class Status
{
    Complete, Partial, NoCoverage, EmptyBoundary, InvalidInput, Incompatible,
    NumericError, StaleSource
};
struct Coverage
{
    double boundaryAreaM2{}, validAreaM2{}, missingAreaM2{}, coverageFraction{};
};
struct CalculationMetadata
{
    Domain domain; // Owns mask, horizontal areas and their provenance.
    std::optional<double> previousNoData, currentNoData;
    std::optional<Levels> waterLevels; // Owns water-level provenance AND values.
    std::string integrationRule{"linear_NW_SE_horizontal_area_positive_part_v1"};
    std::string elevationUnit{"m"}, areaUnit{"m2"}, volumeUnit{"m3"};
    bool coveredAreaOnly{true};
};
struct StoragePoint { double levelM{}, waterAreaM2{}, volumeM3{}; };
struct CoveredChange { double depositionM3{}, erosionM3{}, netM3{}; };
struct StorageResult
{
    Status status{Status::InvalidInput};
    Coverage coverage;
    std::string error;
    Source current;
    Layout layout;
    CalculationMetadata metadata;
    // Only Complete/Partial contain points; Partial means valid-area subtotals.
    std::vector<StoragePoint> points;
};
struct ChangeResult
{
    Status status{Status::InvalidInput};
    Coverage coverage;
    std::string error;
    Source current;
    Layout layout;
    Source previous;
    CalculationMetadata metadata;
    // Positive deposition/erosion; signed net = current minus previous.
    std::optional<CoveredChange> covered;
    // Current minus previous on vertices used by the included common valid
    // faces. All other vertices are NaN. Empty unless Complete or Partial.
    std::vector<double> vertexChangeM;
    std::vector<std::uint32_t> indices;
};

namespace Detail
{
// Multiplication with a bounded mantissa avoids intermediate overflow and
// underflow when the FINAL physical result is representable.
inline double Product(std::initializer_list<double> factors)
{
    double mantissa = 1.0;
    int exponent = 0;
    for(double factor : factors)
    {
        if(factor == 0.0) return 0.0;
        if(!std::isfinite(factor) || factor < 0.0) return std::numeric_limits<double>::infinity();
        int part;
        mantissa *= std::frexp(factor, &part);
        exponent += part;
    }
    return std::scalbn(mantissa, exponent);
}
inline double Ratio(double positive, double otherPositive)
{
    if(otherPositive == 0.0) return 1.0;
    if(positive >= otherPositive) return 1.0 / (1.0 + otherPositive / positive);
    const double relative = positive / otherPositive;
    return relative / (1.0 + relative);
}
struct PositivePart { double area{}, volume{}; };
inline PositivePart IntegratePositive(double area, std::array<double, 3> heights)
{
    std::sort(heights.begin(), heights.end());
    const double a = heights[0], b = heights[1], c = heights[2];
    if(c <= 0.0) return {};
    if(a >= 0.0)
        return {area, Product({area, c, (a / c + b / c + 1.0) / 3.0})};
    if(b <= 0.0)
    {
        const double u = Ratio(c, -a), v = Ratio(c, -b);
        return {Product({area, u, v}), Product({area, u, v, c, 1.0 / 3.0})};
    }
    const double u = Ratio(b, -a), v = Ratio(c, -a);
    const double fraction = u + (1.0 - u) * v;
    // u*(b+c) + (1-u)*v*c, scaled by c to avoid overflow and
    // subtraction of a huge negative dry contribution.
    const double scaled = u * (b / c + 1.0) + (1.0 - u) * v;
    return {Product({area, fraction}), Product({area, c, scaled, 1.0 / 3.0})};
}
inline bool SameLayout(const GisMath::TerrainGridView& grid, const Layout& layout)
{
    return grid.columns == layout.columns && grid.rows == layout.rows &&
        grid.westCenter == layout.westCenter && grid.southCenter == layout.southCenter &&
        grid.longitudeStep == layout.longitudeStep && grid.latitudeStep == layout.latitudeStep;
}
inline bool ValidSourceIdentity(const Source& source)
{
    return !source.projectId.empty() && !source.sourceId.empty() && source.version > 0;
}
template<class DomainType>
inline bool ValidDomainIdentity(const DomainType& domain)
{
    return !domain.projectId.empty() && !domain.boundaryId.empty() &&
        domain.boundaryVersion > 0 && !domain.areaSourceId.empty() && domain.areaVersion > 0;
}
// Dimensions have already been validated by the caller.
template<class DomainType>
inline Status ValidateAreas(const DomainType& domain, std::string& error)
{
    const auto expected = std::uint64_t(domain.layout.columns - 1) * (domain.layout.rows - 1);
    if(domain.cells.size() != expected)
    { error = "Domain mask/area cell count does not match grid"; return Status::InvalidInput; }
    for(const auto& cell : domain.cells)
        if(!std::isfinite(cell.southWestM2) || !std::isfinite(cell.northEastM2) ||
           cell.southWestM2 < 0 || cell.northEastM2 < 0 ||
           (cell.included && (cell.southWestM2 == 0 || cell.northEastM2 == 0)))
        { error = "Included triangle areas must be positive finite m2; excluded areas must be finite nonnegative"; return Status::InvalidInput; }
    return Status::Complete;
}
inline bool SupportedSource(const Source& source)
{
    return source.horizontalCrs == "EPSG:4326" &&
        source.verticalDatum == "WGS84_ELLIPSOID_METRE" && source.elevationUnit == "m";
}
inline Status Validate(const Survey& survey, const Domain& domain,
    const GisMath::TerrainGrid& grid, std::string& error)
{
    if(!ValidSourceIdentity(survey.source) || !ValidDomainIdentity(domain))
    { error = "Explicit project/source/boundary/area identities and positive versions are required"; return Status::InvalidInput; }
    if(!SupportedSource(survey.source) || domain.layout.horizontalCrs != "EPSG:4326" || domain.areaUnit != "m2")
    { error = "Only EPSG:4326, WGS84_ELLIPSOID_METRE, m and confirmed horizontal m2 areas are supported"; return Status::Incompatible; }
    if(!grid.IsValid() || domain.layout.columns < 2 || domain.layout.rows < 2 ||
       !std::isfinite(domain.layout.westCenter) || !std::isfinite(domain.layout.southCenter) ||
       !std::isfinite(domain.layout.longitudeStep) || !std::isfinite(domain.layout.latitudeStep) ||
       domain.layout.longitudeStep <= 0 || domain.layout.latitudeStep <= 0)
    { error = "Invalid geographic grid/domain geometry, samples or NoData semantics"; return Status::InvalidInput; }
    if(survey.source.projectId != domain.projectId || !SameLayout(survey.grid, domain.layout))
    { error = "Survey project and exact grid layout must match the common domain"; return Status::Incompatible; }
    return ValidateAreas(domain, error);
}
struct Face
{
    std::array<std::uint32_t, 3> indices;
    double area;
};
template<class Grid, class DomainType>
inline bool PrepareFaces(const Grid& grid, const DomainType& domain,
    const Grid* previous, std::vector<Face>& faces, Coverage& coverage)
{
    Math::CompensatedSum boundary, valid, missing;
    bool numeric = true;
    grid.ForEachTriangle([&](std::uint32_t col, std::uint32_t row, unsigned half,
        const std::array<std::uint32_t, 3>& indices, bool present)
    {
        if(!numeric) return;
        const auto& cell = domain.cells[std::size_t(row) * (domain.layout.columns - 1) + col];
        if(!cell.included) return;
        const double area = half == 0 ? cell.southWestM2 : cell.northEastM2;
        if(!boundary.Add(area)) { numeric = false; return; }
        if(present && (!previous || previous->IsValidTriangle(indices)))
        {
            if(!valid.Add(area)) { numeric = false; return; }
            faces.push_back({indices, area});
        }
        else if(!missing.Add(area)) numeric = false;
    });
    coverage = {boundary.Value(), valid.Value(), missing.Value(), 0.0};
    if(!numeric || !std::isfinite(coverage.boundaryAreaM2) ||
       !std::isfinite(coverage.validAreaM2) || !std::isfinite(coverage.missingAreaM2)) return false;
    if(coverage.boundaryAreaM2 > 0) coverage.coverageFraction = coverage.validAreaM2 / coverage.boundaryAreaM2;
    return std::isfinite(coverage.coverageFraction);
}
inline bool PrepareFaces(const GisMath::TerrainGrid& grid, const Domain& domain,
    const GisMath::TerrainGrid* previous, std::vector<Face>& faces, Coverage& coverage)
{
    return PrepareFaces<GisMath::TerrainGrid, Domain>(grid, domain, previous, faces, coverage);
}
inline Status CoverageStatus(const Coverage& coverage)
{
    if(coverage.boundaryAreaM2 == 0.0) return Status::EmptyBoundary;
    if(coverage.validAreaM2 == 0.0) return Status::NoCoverage;
    return coverage.missingAreaM2 == 0.0 ? Status::Complete : Status::Partial;
}
// Accessors return metres for vertices of already prepared, valid faces only.
// Both public coordinate families use these same accumulation algorithms.
template<class Elevation>
inline bool AccumulateStorage(const std::vector<Face>& faces, const std::vector<double>& levelsM,
    Elevation elevation, std::vector<StoragePoint>& points, std::string& error)
{
    for(double level : levelsM)
    {
        Math::CompensatedSum area, volume;
        for(const auto& face : faces)
        {
            std::array<double, 3> depth;
            for(unsigned k = 0; k < 3; ++k) depth[k] = level - elevation(face.indices[k]);
            if(!std::isfinite(depth[0]) || !std::isfinite(depth[1]) || !std::isfinite(depth[2]))
            { error = "Water depth subtraction overflow"; return false; }
            const auto wet = IntegratePositive(face.area, depth);
            if(!area.Add(wet.area) || !volume.Add(wet.volume))
            { error = "Storage integral overflow"; return false; }
        }
        if(!std::isfinite(area.Value()) || !std::isfinite(volume.Value()))
        { error = "Storage accumulation overflow"; return false; }
        points.push_back({level, area.Value(), volume.Value()});
    }
    return true;
}
template<class PreviousElevation, class CurrentElevation>
inline bool AccumulateChange(const std::vector<Face>& faces, std::size_t sampleCount,
    PreviousElevation previousElevation, CurrentElevation currentElevation,
    std::optional<CoveredChange>& covered, std::vector<double>& vertexChangeM,
    std::vector<std::uint32_t>& indices, std::string& error)
{
    vertexChangeM.assign(sampleCount, std::numeric_limits<double>::quiet_NaN());
    Math::CompensatedSum deposition, erosion, net;
    for(const auto& face : faces)
    {
        std::array<double, 3> delta, reverse;
        for(unsigned k = 0; k < 3; ++k)
        {
            const auto index = face.indices[k];
            delta[k] = currentElevation(index) - previousElevation(index);
            reverse[k] = -delta[k];
            if(!std::isfinite(delta[k]))
            { error = "Survey difference overflow"; return false; }
            vertexChangeM[index] = delta[k];
            const double piece = std::copysign(Product({face.area, std::abs(delta[k]), 1.0 / 3.0}), delta[k]);
            if(!net.Add(piece))
            { error = "Net change accumulation overflow"; return false; }
        }
        const auto positive = IntegratePositive(face.area, delta);
        const auto negative = IntegratePositive(face.area, reverse);
        if(!deposition.Add(positive.volume) || !erosion.Add(negative.volume))
        { error = "Deposition or erosion integral overflow"; return false; }
        indices.insert(indices.end(), face.indices.begin(), face.indices.end());
    }
    const CoveredChange totals{deposition.Value(), erosion.Value(), net.Value()};
    if(!std::isfinite(totals.depositionM3) || !std::isfinite(totals.erosionM3) || !std::isfinite(totals.netM3))
    { error = "Change totals overflow"; return false; }
    covered = totals;
    return true;
}
inline void Fail(StorageResult& result, Status status, const std::string& error)
{
    result.status = status; result.error = error; result.coverage = {}; result.points.clear();
}
inline void Fail(ChangeResult& result, Status status, const std::string& error)
{
    result.status = status; result.error = error; result.coverage = {};
    result.covered.reset(); result.vertexChangeM.clear(); result.indices.clear();
}
}

inline StorageResult Storage(const Survey& survey, const Domain& domain, const Levels& levels)
{
    StorageResult result;
    result.current = survey.source; result.layout = domain.layout;
    result.metadata.domain = domain; result.metadata.currentNoData = survey.grid.noData;
    result.metadata.waterLevels = levels;
    const GisMath::TerrainGrid grid(survey.grid);
    const auto valid = Detail::Validate(survey, domain, grid, result.error);
    if(valid != Status::Complete) { Detail::Fail(result, valid, result.error); return result; }
    if(levels.projectId.empty() || levels.sourceId.empty() || levels.version == 0 || levels.values.empty())
    { Detail::Fail(result, Status::InvalidInput, "Explicit water-level identity/version and at least one level required"); return result; }
    if(levels.projectId != domain.projectId || levels.verticalDatum != survey.source.verticalDatum || levels.unit != "m")
    { Detail::Fail(result, Status::Incompatible, "Water levels must use the same project, WGS84 ellipsoid datum and metres"); return result; }
    for(double level : levels.values) if(!std::isfinite(level))
    { Detail::Fail(result, Status::InvalidInput, "Every requested water level must be finite"); return result; }
    std::vector<Detail::Face> faces;
    if(!Detail::PrepareFaces(grid, domain, nullptr, faces, result.coverage))
    { Detail::Fail(result, Status::NumericError, "Coverage area accumulation overflow"); return result; }
    result.status = Detail::CoverageStatus(result.coverage);
    if(result.status == Status::EmptyBoundary || result.status == Status::NoCoverage) return result;
    if(!Detail::AccumulateStorage(faces, levels.values,
        [&](std::uint32_t index) { return survey.grid.elevations[index]; }, result.points, result.error))
        Detail::Fail(result, Status::NumericError, result.error);
    return result;
}

inline ChangeResult Compare(const Survey& previous, const Survey& current, const Domain& domain)
{
    ChangeResult result;
    result.previous = previous.source; result.current = current.source; result.layout = domain.layout;
    result.metadata.domain = domain;
    result.metadata.previousNoData = previous.grid.noData; result.metadata.currentNoData = current.grid.noData;
    const GisMath::TerrainGrid oldGrid(previous.grid), newGrid(current.grid);
    auto valid = Detail::Validate(previous, domain, oldGrid, result.error);
    if(valid == Status::Complete) valid = Detail::Validate(current, domain, newGrid, result.error);
    if(valid != Status::Complete) { Detail::Fail(result, valid, result.error); return result; }
    if(previous.source.sourceId == current.source.sourceId && current.source.version <= previous.source.version)
    { Detail::Fail(result, Status::StaleSource, "A later survey of the same source must have a strictly larger version"); return result; }
    std::vector<Detail::Face> faces;
    if(!Detail::PrepareFaces(newGrid, domain, &oldGrid, faces, result.coverage))
    { Detail::Fail(result, Status::NumericError, "Common coverage area accumulation overflow"); return result; }
    result.status = Detail::CoverageStatus(result.coverage);
    if(result.status == Status::EmptyBoundary || result.status == Status::NoCoverage) return result;
    if(!Detail::AccumulateChange(faces, current.grid.elevationCount,
        [&](std::uint32_t index) { return previous.grid.elevations[index]; },
        [&](std::uint32_t index) { return current.grid.elevations[index]; },
        result.covered, result.vertexChangeM, result.indices, result.error))
        Detail::Fail(result, Status::NumericError, result.error);
    return result;
}
}
#endif
