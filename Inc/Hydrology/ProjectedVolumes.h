#ifndef HYDROLOGY_PROJECTED_VOLUMES_H
#define HYDROLOGY_PROJECTED_VOLUMES_H

#include <array>
#include <Hydrology/Volumes.h>

namespace Hydrology
{
// Explicitly separate from the geographic Storage/Compare API.
namespace Projected
{
inline constexpr double FootUSInMetres = 1200.0 / 3937.0;
inline constexpr char HorizontalCrs[] = "NAD83_UTM15N_Foot_US";
inline constexpr char HorizontalUnit[] = "Foot_US";

// NAD83_UTM15N_Foot_US means NAD83 UTM zone 15N with false easting
// 1640416.66667 US survey feet. All coordinates are already in that CRS.
// The origin is the SOUTHWEST sample centre, in easting/northing Foot_US.
// Samples are vertices, north-row-first and west-to-east within each row.
// Both steps must be positive. Horizontal units are mandatory, independently
// of Source::elevationUnit; neither CRS aliases nor unit aliases are accepted.
struct Layout
{
    std::uint32_t columns{}, rows{};
    double eastingOrigin{}, northingOrigin{}, eastingStep{}, northingStep{};
    std::string horizontalCrs, horizontalUnit;
};
struct GridView
{
    Layout layout;
    const double* elevations{};
    std::size_t elevationCount{};
    std::optional<double> noData;
};
// Source retains its original CRS, NAVD88 datum and explicit Foot_US elevation
// unit. Each survey independently declares horizontal units in grid.layout.
// Samples must stay alive and immutable throughout the calculation.
struct Survey { Hydrology::Source source; GridView grid; };
struct Domain
{
    std::string projectId, boundaryId;
    std::uint64_t boundaryVersion{};
    std::string areaSourceId;
    std::uint64_t areaVersion{};
    std::string areaUnit;
    Layout layout;
    // Same north-first cell mask and SW/NE face order as Hydrology::Domain.
    // Supply externally confirmed horizontal m2 areas. Never derive them
    // from the projected steps here; excluded areas are finite/nonnegative.
    std::vector<Cell> cells;
};
struct CalculationMetadata
{
    Domain domain;
    Layout currentLayout;
    std::optional<Layout> previousLayout;
    std::optional<double> previousNoData, currentNoData;
    std::optional<Levels> waterLevels; // Original Foot_US values and provenance.
    std::string integrationRule{"linear_NW_SE_horizontal_area_positive_part_v1"};
    std::string elevationUnit{"m"}, areaUnit{"m2"}, volumeUnit{"m3"};
    double metresPerFootUS{FootUSInMetres};
    bool coveredAreaOnly{true};
};
struct StorageResult
{
    Status status{Status::InvalidInput};
    Coverage coverage;
    std::string error;
    Hydrology::Source current;
    Layout layout;
    CalculationMetadata metadata;
    std::vector<StoragePoint> points; // levelM, waterAreaM2, volumeM3 are SI.
};
struct ChangeResult
{
    Status status{Status::InvalidInput};
    Coverage coverage;
    std::string error;
    Hydrology::Source current;
    Layout layout;
    Hydrology::Source previous;
    CalculationMetadata metadata;
    std::optional<CoveredChange> covered; // m3; net = current minus previous.
    std::vector<double> vertexChangeM; // NaN outside included common faces.
    std::vector<std::uint32_t> indices;
};

namespace Detail
{
inline bool ValidLayout(const Layout& layout)
{
    const auto count = std::uint64_t(layout.columns) * layout.rows;
    if(layout.columns < 2 || layout.rows < 2 ||
       count > std::numeric_limits<std::uint32_t>::max() ||
       count > std::numeric_limits<std::size_t>::max() / sizeof(double)) return false;
    const double east = layout.eastingOrigin + (layout.columns - 1) * layout.eastingStep;
    const double north = layout.northingOrigin + (layout.rows - 1) * layout.northingStep;
    return std::isfinite(layout.eastingOrigin) && std::isfinite(layout.northingOrigin) &&
        std::isfinite(layout.eastingStep) && std::isfinite(layout.northingStep) &&
        layout.eastingStep > 0.0 && layout.northingStep > 0.0 &&
        std::isfinite(east) && std::isfinite(north) &&
        east > layout.eastingOrigin && north > layout.northingOrigin;
}
inline bool SameLayout(const Layout& a, const Layout& b)
{
    return a.columns == b.columns && a.rows == b.rows &&
        a.eastingOrigin == b.eastingOrigin && a.northingOrigin == b.northingOrigin &&
        a.eastingStep == b.eastingStep && a.northingStep == b.northingStep &&
        a.horizontalCrs == b.horizontalCrs && a.horizontalUnit == b.horizontalUnit;
}
// Only validation and coordinate-free topology; no geographic TerrainGrid is
// constructed, and no coordinates or heights are relabelled as degrees.
class Grid
{
public:
    explicit Grid(const GridView& view) : m_view(view), m_valid(Validate(view)) {}
    bool IsValid() const { return m_valid; }
    bool IsValidTriangle(const GisMath::TerrainGridTopology::Triangle& indices) const
    {
        if(!m_valid) return false;
        return GisMath::TerrainGridTopology::Detail::IsValidTriangle(m_view, indices);
    }
    template<class Visitor>
    bool ForEachTriangle(Visitor&& visitor) const
    {
        if(!m_valid) return false;
        GisMath::TerrainGridTopology::Detail::VisitTriangles(
            m_view.layout.columns, m_view.layout.rows, m_view, visitor);
        return true;
    }
private:
    static bool Validate(const GridView& view)
    {
        if(!ValidLayout(view.layout) || !view.elevations ||
           std::uint64_t(view.layout.columns) * view.layout.rows != view.elevationCount) return false;
        return GisMath::TerrainGridTopology::Detail::ValidateSamples(view) == GisMath::TerrainGridError::None;
    }
    const GridView& m_view;
    bool m_valid;
};
inline Status ValidateSpace(const Survey& survey, const Domain& domain, const Grid& grid,
    std::string& error, bool firstSurvey)
{
    if(survey.source.horizontalCrs != HorizontalCrs ||
       survey.grid.layout.horizontalCrs != survey.source.horizontalCrs ||
       survey.grid.layout.horizontalUnit != HorizontalUnit ||
       survey.source.verticalDatum != "NAVD88" || survey.source.elevationUnit != "Foot_US" ||
       (firstSurvey && (domain.layout.horizontalCrs != survey.source.horizontalCrs ||
        domain.layout.horizontalUnit != HorizontalUnit || domain.areaUnit != "m2")))
    { error = "Only NAD83_UTM15N_Foot_US, explicit horizontal Foot_US, NAVD88, elevation Foot_US and confirmed horizontal m2 areas are supported"; return Status::Incompatible; }
    if(!grid.IsValid() || (firstSurvey && !ValidLayout(domain.layout)))
    { error = "Invalid projected grid/domain geometry, samples or NoData semantics"; return Status::InvalidInput; }
    if(survey.source.projectId != domain.projectId || !SameLayout(survey.grid.layout, domain.layout))
    { error = "Survey project and exact projected layout must match the common domain"; return Status::Incompatible; }
    return Status::Complete;
}
}

// GDAL corner transform in declared horizontal units, rows north to south.
// A rotated or sheared grid cannot be represented by Layout. Do not discard
// either off-axis coefficient or infer horizontal areas from these steps.
inline std::optional<Layout> FromNorthUpGeoTransform(std::uint32_t columns, std::uint32_t rows,
    const std::array<double, 6>& gt, const std::string& horizontalCrs,
    const std::string& horizontalUnit)
{
    if(horizontalCrs != HorizontalCrs || horizontalUnit != HorizontalUnit ||
       gt[2] != 0.0 || gt[4] != 0.0 || !(gt[1] > 0.0) || !(gt[5] < 0.0))
        return std::nullopt;
    const double south = gt[3] + static_cast<double>(rows) * gt[5];
    Layout layout{columns, rows, gt[0] + 0.5 * gt[1],
        gt[3] + (static_cast<double>(rows) - 0.5) * gt[5],
        gt[1], -gt[5], horizontalCrs, horizontalUnit};
    if(!std::isfinite(south) || !(layout.eastingOrigin > gt[0]) ||
       !(layout.northingOrigin > south) ||
       !(layout.eastingOrigin + gt[1] > layout.eastingOrigin) ||
       !(layout.northingOrigin - gt[5] > layout.northingOrigin) ||
       !Detail::ValidLayout(layout))
        return std::nullopt;
    return layout;
}

// No reprojection, vertical datum conversion, resampling or automatic area.
// Only NAVD88 Foot_US levels are accepted. Original input metadata is owned by
// the result; retain original samples externally under their source versions
// for recomputation. Only Complete/Partial contain measurement outputs.
inline StorageResult Storage(const Survey& survey, const Domain& domain, const Levels& levels)
{
    StorageResult result;
    result.metadata.currentLayout = survey.grid.layout;
    // NoData was tested on ORIGINAL values by Grid and PrepareFaces.
    // This accessor is invoked only for vertices of valid included faces.
    Hydrology::Detail::StorageWorkflow<Detail::Grid>(result, survey, domain, levels, Detail::ValidateSpace,
        [&](std::uint32_t index) { return survey.grid.elevations[index] * FootUSInMetres; },
        "Foot_US", "Water levels must use the same project, NAVD88 datum and explicit Foot_US", FootUSInMetres);
    return result;
}

inline ChangeResult Compare(const Survey& previous, const Survey& current, const Domain& domain)
{
    ChangeResult result;
    result.metadata.previousLayout = previous.grid.layout; result.metadata.currentLayout = current.grid.layout;
    // Convert each valid original elevation before subtraction, never a
    // NoData marker or an unscaled difference that could overflow first.
    Hydrology::Detail::CompareWorkflow<Detail::Grid>(result, previous, current, domain, Detail::ValidateSpace,
        [&](std::uint32_t index) { return previous.grid.elevations[index] * FootUSInMetres; },
        [&](std::uint32_t index) { return current.grid.elevations[index] * FootUSInMetres; });
    return result;
}
}
}
#endif
