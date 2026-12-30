#ifndef HYDROLOGY_VOLUMES_H
#define HYDROLOGY_VOLUMES_H

#include <GisMath/TerrainGrid.h>
#include <Math/CompensatedSum.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <unordered_map>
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
inline double ScaledProduct(const double* factors, std::size_t count)
{
    double mantissa = 1.0;
    int exponent = 0;
    for(std::size_t i = 0; i < count; ++i)
    {
        const double factor = factors[i];
        if(factor == 0.0) return 0.0;
        if(!std::isfinite(factor) || factor < 0.0) return std::numeric_limits<double>::infinity();
        int part;
        mantissa *= std::frexp(factor, &part);
        exponent += part;
    }
    return std::scalbn(mantissa, exponent);
}
inline bool BoundedProductFactor(double factor)
{
    return factor >= 0x1p-200 && factor <= 0x1p200;
}
template<std::size_t N>
inline double Product(const double (&factors)[N])
{
    // The fixed count lets the compiler unroll the common bounded products.
    // Preserve factor order and use the same scaled fallback at every size.
    if constexpr(N <= 5)
    {
        double product = 1.0;
        for(double factor : factors)
        {
            if(!BoundedProductFactor(factor)) return ScaledProduct(factors, N);
            product *= factor;
        }
        return product;
    }
    return ScaledProduct(factors, N);
}
inline double Ratio(double positive, double otherPositive)
{
    if(otherPositive == 0.0) return 1.0;
    if(positive >= otherPositive) return 1.0 / (1.0 + otherPositive / positive);
    const double relative = positive / otherPositive;
    return relative / (1.0 + relative);
}
struct PositivePart { double area{}, volume{}; };
inline PositivePart IntegratePositiveNonDrySorted(double area, double a, double b, double c)
{
    if(a >= 0.0)
        return {area, Product({area, c, (a / c + b / c + 1.0) / 3.0})};
    if(b <= 0.0)
    {
        const double u = Ratio(c, -a), v = Ratio(c, -b);
        if(BoundedProductFactor(area) && BoundedProductFactor(u) && BoundedProductFactor(v))
        {
            // Preserve the original multiplication order while sharing the
            // common prefix. An extreme depth still needs all five factors:
            // a rounded or underflowed wet area cannot replace that prefix.
            const double wetArea = (area * u) * v;
            if(BoundedProductFactor(c))
                return {wetArea, (wetArea * c) * (1.0 / 3.0)};
            const double factors[] = {area, u, v, c, 1.0 / 3.0};
            return {wetArea, ScaledProduct(factors, 5)};
        }
        return {Product({area, u, v}), Product({area, u, v, c, 1.0 / 3.0})};
    }
    const double u = Ratio(b, -a), v = Ratio(c, -a);
    const double remainder = (1.0 - u) * v;
    const double fraction = u + remainder;
    // u*(b+c) + (1-u)*v*c, scaled by c to avoid overflow and
    // subtraction of a huge negative dry contribution.
    const double scaled = u * (b / c + 1.0) + remainder;
    return {Product({area, fraction}), Product({area, c, scaled, 1.0 / 3.0})};
}
inline PositivePart IntegratePositiveSorted(double area, double a, double b, double c)
{
    return c <= 0.0 ? PositivePart{} : IntegratePositiveNonDrySorted(area, a, b, c);
}
inline bool SameLayout(const GisMath::TerrainGridView& grid, const Layout& layout)
{
    return grid.columns == layout.columns && grid.rows == layout.rows &&
        grid.westCenter == layout.westCenter && grid.southCenter == layout.southCenter &&
        grid.longitudeStep == layout.longitudeStep && grid.latitudeStep == layout.latitudeStep;
}
template<class SurveyType, class DomainType, class Grid, class SpaceValidation>
inline Status ValidateInput(const SurveyType& survey, const DomainType& domain,
    const Grid& grid, std::string& error, SpaceValidation validateSpace, bool firstSurvey)
{
    const auto& source = survey.source;
    if(source.projectId.empty() || source.sourceId.empty() || source.version == 0 ||
       (firstSurvey && (domain.projectId.empty() || domain.boundaryId.empty() ||
        domain.boundaryVersion == 0 || domain.areaSourceId.empty() || domain.areaVersion == 0)))
    { error = "Explicit project/source/boundary/area identities and positive versions are required"; return Status::InvalidInput; }
    const auto valid = validateSpace(survey, domain, grid, error, firstSurvey);
    if(valid != Status::Complete || !firstSurvey) return valid;
    // Only the first survey validates the common domain. Its spatial checks
    // establish dimensions before areas, all before any later-survey checks.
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
inline Status ValidateSpace(const Survey& survey, const Domain& domain,
    const GisMath::TerrainGrid& grid, std::string& error, bool firstSurvey)
{
    if(!SupportedSource(survey.source) ||
       (firstSurvey && (domain.layout.horizontalCrs != "EPSG:4326" || domain.areaUnit != "m2")))
    { error = "Only EPSG:4326, WGS84_ELLIPSOID_METRE, m and confirmed horizontal m2 areas are supported"; return Status::Incompatible; }
    if(!grid.IsValid() || (firstSurvey && (domain.layout.columns < 2 || domain.layout.rows < 2 ||
       !std::isfinite(domain.layout.westCenter) || !std::isfinite(domain.layout.southCenter) ||
       !std::isfinite(domain.layout.longitudeStep) || !std::isfinite(domain.layout.latitudeStep) ||
       domain.layout.longitudeStep <= 0 || domain.layout.latitudeStep <= 0)))
    { error = "Invalid geographic grid/domain geometry, samples or NoData semantics"; return Status::InvalidInput; }
    if(survey.source.projectId != domain.projectId || !SameLayout(survey.grid, domain.layout))
    { error = "Survey project and exact grid layout must match the common domain"; return Status::Incompatible; }
    return Status::Complete;
}
struct PreparedFaces
{
    // Allocate only after finding coverage; SW/NE occupy the low two bits.
    std::vector<std::uint8_t> cellMasks;
    std::size_t count{};
};
inline double FaceAreaM2(const Cell& cell, unsigned half)
{
    return half == 0 ? cell.southWestM2 : cell.northEastM2;
}
template<class Grid, class DomainType>
inline bool PrepareFaces(const Grid& grid, const DomainType& domain,
    const double* previousElevations, const std::optional<double>& previousNoData,
    PreparedFaces& faces, Coverage& coverage)
{
    Math::CompensatedSum boundary, valid, missing;
    bool numeric = true;
    grid.ForEachTriangle([&](std::uint32_t col, std::uint32_t row, unsigned half,
        const std::array<std::uint32_t, 3>& indices, bool present)
    {
        if(!numeric) return;
        const auto cellIndex = std::size_t(row) * (domain.layout.columns - 1) + col;
        const auto& cell = domain.cells[cellIndex];
        if(!cell.included) return;
        const double area = FaceAreaM2(cell, half);
        if(!boundary.Add(area)) { numeric = false; return; }
        // Both surveys and their exact common layout have already passed
        // validation, so these topology-generated indices need no bounds check.
        if(present && (!previousElevations || GisMath::TerrainGridTopology::IsPresent(
            indices, previousElevations, previousNoData)))
        {
            if(!valid.Add(area)) { numeric = false; return; }
            if(faces.cellMasks.empty()) faces.cellMasks.resize(domain.cells.size());
            faces.cellMasks[cellIndex] |= std::uint8_t(1u << half);
            ++faces.count;
        }
        else if(!missing.Add(area)) numeric = false;
    });
    coverage = {boundary.Value(), valid.Value(), missing.Value(), 0.0};
    if(!numeric || !std::isfinite(coverage.boundaryAreaM2) ||
       !std::isfinite(coverage.validAreaM2) || !std::isfinite(coverage.missingAreaM2)) return false;
    if(coverage.boundaryAreaM2 > 0) coverage.coverageFraction = coverage.validAreaM2 / coverage.boundaryAreaM2;
    return std::isfinite(coverage.coverageFraction);
}
template<class DomainType, class Visitor>
inline bool VisitPreparedFaces(const PreparedFaces& faces, const DomainType& domain, Visitor&& visitor)
{
    return GisMath::TerrainGridTopology::Detail::ForEachCell(domain.layout.columns, domain.layout.rows,
        [&](std::uint32_t col, std::uint32_t row, const auto& triangles) -> bool
    {
        const auto cellIndex = std::size_t(row) * (domain.layout.columns - 1) + col;
        const auto mask = faces.cellMasks[cellIndex];
        if(mask == 0) return true;
        const auto& cell = domain.cells[cellIndex];
        for(unsigned half = 0; half < 2; ++half)
            if((mask & (1u << half)) && !visitor(triangles[half], FaceAreaM2(cell, half))) return false;
        return true;
    });
}
inline Status CoverageStatus(const Coverage& coverage)
{
    if(coverage.boundaryAreaM2 == 0.0) return Status::EmptyBoundary;
    if(coverage.validAreaM2 == 0.0) return Status::NoCoverage;
    return coverage.missingAreaM2 == 0.0 ? Status::Complete : Status::Partial;
}
// Accessors return metres for vertices of already prepared, valid faces only.
// Both public coordinate families use these same accumulation algorithms.
struct StorageTotals { Math::CompensatedSum area, volume; };
template<bool DepthsFinite = false>
inline bool AccumulateStorageLevels(const std::array<double, 3>& heights, double area,
    const std::vector<double>& levelsM, std::vector<StorageTotals>& totals,
    std::size_t& firstFailure, std::string& error)
{
    for(std::size_t i = 0; i < firstFailure; ++i)
    {
        // Sorted endpoints bound the middle subtraction. Check both even for
        // a dry face, since a negative overflow must still fail this level.
        const double a = levelsM[i] - heights[2], c = levelsM[i] - heights[0];
        if constexpr(!DepthsFinite)
        {
            if(!std::isfinite(a) || !std::isfinite(c))
            { error = "Water depth subtraction overflow"; firstFailure = i; break; }
        }
        if(c <= 0.0) continue;
        const double b = levelsM[i] - heights[1];
        const auto wet = IntegratePositiveNonDrySorted(area, a, b, c);
        if(!totals[i].area.Add(wet.area) || !totals[i].volume.Add(wet.volume))
        { error = "Storage integral overflow"; firstFailure = i; break; }
    }
    // Continue preceding levels on later faces so the original level-first
    // error priority and each level's face accumulation order are retained.
    return firstFailure != 0;
}

template<class DomainType, class Elevation>
inline bool AccumulateStorage(const PreparedFaces& faces, const DomainType& domain, const std::vector<double>& levelsM,
    Elevation elevation, std::vector<StoragePoint>& points, std::string& error)
{
    if(levelsM.empty()) return true;
    std::vector<double> uniqueLevels;
    std::vector<std::size_t> levelIndices;
    if(levelsM.size() > 1)
    {
        std::unordered_map<double, std::size_t> byLevel;
        byLevel.reserve(levelsM.size());
        uniqueLevels.reserve(levelsM.size()); levelIndices.reserve(levelsM.size());
        for(double level : levelsM)
        {
            const auto inserted = byLevel.emplace(level, uniqueLevels.size());
            if(inserted.second) uniqueLevels.push_back(level);
            levelIndices.push_back(inserted.first->second);
        }
    }
    // First appearances retain the original failure priority. Equal signed
    // zeros share an integral, while output levels below retain their own sign.
    const auto& integratedLevels = levelsM.size() == 1 ? levelsM : uniqueLevels;
    const auto levelRange = std::minmax_element(integratedLevels.begin(), integratedLevels.end());
    std::vector<StorageTotals> totals(integratedLevels.size());
    if(levelsM.size() <= points.max_size() - points.size())
        points.reserve(points.size() + levelsM.size());
    auto firstFailure = integratedLevels.size();
    const bool complete = VisitPreparedFaces(faces, domain,
        [&](const GisMath::TerrainGridTopology::Triangle& indices, double area)
    {
        std::array<double, 3> heights;
        for(unsigned k = 0; k < 3; ++k) heights[k] = elevation(indices[k]);
        std::sort(heights.begin(), heights.end());
        if(integratedLevels.size() > 1 && std::isfinite(*levelRange.first - heights[2]) &&
            std::isfinite(*levelRange.second - heights[0]))
        {
            // These extremes bound every requested subtraction on this face.
            // A dry face is skipped only after its negative range is checked.
            if(*levelRange.second <= heights[0]) return true;
            return AccumulateStorageLevels<true>(heights, area, integratedLevels, totals, firstFailure, error);
        }
        return AccumulateStorageLevels(heights, area, integratedLevels, totals, firstFailure, error);
    });
    if(!complete) return false;
    for(std::size_t i = 0; i < firstFailure; ++i)
    {
        if(!std::isfinite(totals[i].area.Value()) || !std::isfinite(totals[i].volume.Value()))
        { error = "Storage accumulation overflow"; return false; }
    }
    if(firstFailure != integratedLevels.size()) return false;
    for(std::size_t i = 0; i < levelsM.size(); ++i)
    {
        const auto& total = totals[levelIndices.empty() ? i : levelIndices[i]];
        points.push_back({levelsM[i], total.area.Value(), total.volume.Value()});
    }
    return true;
}
template<class DomainType, class PreviousElevation, class CurrentElevation>
inline bool AccumulateChange(const PreparedFaces& faces, const DomainType& domain, std::size_t sampleCount,
    PreviousElevation previousElevation, CurrentElevation currentElevation,
    std::optional<CoveredChange>& covered, std::vector<double>& vertexChangeM,
    std::vector<std::uint32_t>& indices, std::string& error)
{
    vertexChangeM.assign(sampleCount, std::numeric_limits<double>::quiet_NaN());
    if(faces.count <= (indices.max_size() - indices.size()) / 3)
        indices.reserve(indices.size() + faces.count * 3);
    Math::CompensatedSum deposition, erosion, net;
    if(!VisitPreparedFaces(faces, domain,
        [&](const GisMath::TerrainGridTopology::Triangle& triangle, double area)
    {
        std::array<double, 3> delta;
        for(unsigned k = 0; k < 3; ++k)
        {
            const auto index = triangle[k];
            if(std::isnan(vertexChangeM[index]))
            {
                vertexChangeM[index] = currentElevation(index) - previousElevation(index);
                if(!std::isfinite(vertexChangeM[index]))
                { error = "Survey difference overflow"; return false; }
            }
            delta[k] = vertexChangeM[index];
            const double piece = std::copysign(Product({area, std::abs(delta[k]), 1.0 / 3.0}), delta[k]);
            if(!net.Add(piece))
            { error = "Net change accumulation overflow"; return false; }
        }
        std::sort(delta.begin(), delta.end());
        const auto positive = IntegratePositiveSorted(area, delta[0], delta[1], delta[2]);
        const auto negative = IntegratePositiveSorted(area, -delta[2], -delta[1], -delta[0]);
        if(!deposition.Add(positive.volume) || !erosion.Add(negative.volume))
        { error = "Deposition or erosion integral overflow"; return false; }
        indices.insert(indices.end(), triangle.begin(), triangle.end());
        return true;
    })) return false;
    const CoveredChange totals{deposition.Value(), erosion.Value(), net.Value()};
    if(!std::isfinite(totals.depositionM3) || !std::isfinite(totals.erosionM3) || !std::isfinite(totals.netM3))
    { error = "Change totals overflow"; return false; }
    covered = totals;
    return true;
}
template<class Result>
inline void FailStorage(Result& result, Status status, const std::string& error)
{
    result.status = status; result.error = error; result.coverage = {}; result.points.clear();
}
template<class Result>
inline void FailChange(Result& result, Status status, const std::string& error)
{
    result.status = status; result.error = error; result.coverage = {};
    result.covered.reset(); result.vertexChangeM.clear(); result.indices.clear();
}
template<class Grid, class Result, class SurveyType, class DomainType, class ValidateSurvey, class Elevation>
inline void StorageWorkflow(Result& result, const SurveyType& survey, const DomainType& domain,
    const Levels& levels, ValidateSurvey validate, Elevation elevation,
    const char* unit, const char* levelCompatibilityError, double metresPerUnit)
{
    result.current = survey.source; result.layout = domain.layout;
    result.metadata.domain = domain; result.metadata.currentNoData = survey.grid.noData;
    result.metadata.waterLevels = levels;
    const Grid grid(survey.grid);
    const auto valid = ValidateInput(survey, domain, grid, result.error, validate, true);
    if(valid != Status::Complete) { FailStorage(result, valid, result.error); return; }
    if(levels.projectId.empty() || levels.sourceId.empty() || levels.version == 0 || levels.values.empty())
    { FailStorage(result, Status::InvalidInput, "Explicit water-level identity/version and at least one level required"); return; }
    if(levels.projectId != domain.projectId || levels.verticalDatum != survey.source.verticalDatum || levels.unit != unit)
    { FailStorage(result, Status::Incompatible, levelCompatibilityError); return; }
    std::vector<double> convertedLevels;
    if(metresPerUnit != 1.0) convertedLevels.reserve(levels.values.size());
    for(double level : levels.values)
    {
        if(!std::isfinite(level))
        { FailStorage(result, Status::InvalidInput, "Every requested water level must be finite"); return; }
        if(metresPerUnit != 1.0) convertedLevels.push_back(level * metresPerUnit);
    }
    PreparedFaces faces;
    if(!PrepareFaces(grid, domain, nullptr, {}, faces, result.coverage))
    { FailStorage(result, Status::NumericError, "Coverage area accumulation overflow"); return; }
    result.status = CoverageStatus(result.coverage);
    if(result.status == Status::EmptyBoundary || result.status == Status::NoCoverage) return;
    if(!AccumulateStorage(faces, domain, metresPerUnit == 1.0 ? levels.values : convertedLevels,
        elevation, result.points, result.error))
        FailStorage(result, Status::NumericError, result.error);
}

template<class Grid, class Result, class SurveyType, class DomainType,
    class ValidateSurvey, class PreviousElevation, class CurrentElevation>
inline void CompareWorkflow(Result& result, const SurveyType& previous, const SurveyType& current,
    const DomainType& domain, ValidateSurvey validate,
    PreviousElevation previousElevation, CurrentElevation currentElevation)
{
    result.previous = previous.source; result.current = current.source; result.layout = domain.layout;
    result.metadata.domain = domain;
    result.metadata.previousNoData = previous.grid.noData; result.metadata.currentNoData = current.grid.noData;
    const Grid oldGrid(previous.grid), newGrid(current.grid);
    auto valid = ValidateInput(previous, domain, oldGrid, result.error, validate, true);
    if(valid == Status::Complete)
        valid = ValidateInput(current, domain, newGrid, result.error, validate, false);
    if(valid != Status::Complete) { FailChange(result, valid, result.error); return; }
    if(previous.source.sourceId == current.source.sourceId && current.source.version <= previous.source.version)
    { FailChange(result, Status::StaleSource, "A later survey of the same source must have a strictly larger version"); return; }
    PreparedFaces faces;
    if(!PrepareFaces(newGrid, domain, previous.grid.elevations, previous.grid.noData, faces, result.coverage))
    { FailChange(result, Status::NumericError, "Common coverage area accumulation overflow"); return; }
    result.status = CoverageStatus(result.coverage);
    if(result.status == Status::EmptyBoundary || result.status == Status::NoCoverage) return;
    if(!AccumulateChange(faces, domain, current.grid.elevationCount, previousElevation, currentElevation,
        result.covered, result.vertexChangeM, result.indices, result.error))
        FailChange(result, Status::NumericError, result.error);
}
}

inline StorageResult Storage(const Survey& survey, const Domain& domain, const Levels& levels)
{
    StorageResult result;
    Detail::StorageWorkflow<GisMath::TerrainGrid>(result, survey, domain, levels, Detail::ValidateSpace,
        [&](std::uint32_t index) { return survey.grid.elevations[index]; }, "m",
        "Water levels must use the same project, WGS84 ellipsoid datum and metres", 1.0);
    return result;
}

inline ChangeResult Compare(const Survey& previous, const Survey& current, const Domain& domain)
{
    ChangeResult result;
    Detail::CompareWorkflow<GisMath::TerrainGrid>(result, previous, current, domain, Detail::ValidateSpace,
        [&](std::uint32_t index) { return previous.grid.elevations[index]; },
        [&](std::uint32_t index) { return current.grid.elevations[index]; });
    return result;
}
}
#endif
