#include <GisMath/TerrainGrid.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

int CheckTerrainGrid()
{
    int failures = 0;
    const auto check = [&](bool condition, const char* label)
    {
        if(!condition) { ++failures; std::fprintf(stderr, "TerrainGrid FAIL: %s\n", label); }
    };
    const auto viewOf = [](const std::vector<double>& heights)
    {
        return GisMath::TerrainGridView{2, 2, 110.0, 30.0, 0.001, 0.001,
            heights.data(), heights.size(), -9999.0};
    };
    {
        const std::vector<double> heights{-10, 0, 10, 20};
        const GisMath::TerrainGrid grid(viewOf(heights));
        check(grid.IsValid() && grid.View().elevations == heights.data(), "validated non-owning view");
        const auto height = [&](double lon, double lat, double expected, const char* label)
        {
            const auto sample = grid.Sample(lon, lat);
            check(sample.status == GisMath::TerrainGridStatus::Valid &&
                std::abs(sample.height - expected) < 1e-7, label);
        };
        height(110, 30.001, -10, "negative NW vertex and north-first order");
        height(110.001, 30.001, 0, "original real zero NE vertex");
        height(110, 30, 10, "SW vertex");
        height(110.001, 30, 20, "SE vertex");
        height(110, 30.0005, 0, "west boundary");
        height(110.001, 30.0005, 10, "east boundary");
        height(110.0005, 30.001, -5, "north boundary");
        height(110.0005, 30, 15, "south boundary");
        height(110.00025, 30.00025, 7.5, "NW-SW-SE half");
        height(110.00075, 30.00075, 2.5, "NW-SE-NE half");
        height(110.0005, 30.0005, 5, "shared diagonal");
        check(grid.BuildIndices() == std::vector<std::uint32_t>{0, 2, 3, 0, 3, 1}, "one shared NW-SE topology");
        check(grid.Sample(109.9999, 30).status == GisMath::TerrainGridStatus::OutsideCoverage &&
            std::isnan(grid.Height(110.002, 30)), "no outside extrapolation");
        check(grid.Sample(std::numeric_limits<double>::quiet_NaN(), 30).status ==
            GisMath::TerrainGridStatus::InvalidCoordinate, "NaN query rejected");
        check(grid.Sample(110, 91).status == GisMath::TerrainGridStatus::InvalidCoordinate, "latitude bounds");
    }
    {
        const std::vector<double> heights{-10, 0, -9999, 20};
        const GisMath::TerrainGrid grid(viewOf(heights));
        check(grid.BuildIndices() == std::vector<std::uint32_t>{0, 3, 1}, "missing corner removes only affected face");
        check(grid.Sample(110.00025, 30.00025).status == GisMath::TerrainGridStatus::NoData, "missing face is not bridged");
        check(grid.Sample(110, 30).status == GisMath::TerrainGridStatus::NoData, "missing surveyed vertex");
        check(std::abs(grid.Height(110.00075, 30.00075) - 2.5) < 1e-7, "valid adjacent face");
        check(std::abs(grid.Height(110.0005, 30.0005) - 5) < 1e-7, "shared diagonal uses valid adjacent face");
        check(std::abs(grid.Height(110.00050000000001, 30.0005) - 5) < 1e-7, "double diagonal cancellation tolerance");
    }
    {
        const std::vector<double> heights{-9999, 0, -9999, -9999};
        const GisMath::TerrainGrid grid(viewOf(heights));
        check(grid.BuildIndices().empty(), "isolated point creates no face");
        check(grid.Height(110.001, 30.001) == 0, "isolated real zero remains queryable");
        check(grid.Sample(110.0005, 30.0005).status == GisMath::TerrainGridStatus::NoData, "isolated vertex does not interpolate");
    }
    {
        const std::vector<double> heights(4, -9999);
        const GisMath::TerrainGrid grid(viewOf(heights));
        check(grid.IsValid() && grid.BuildIndices().empty(), "all missing is valid empty topology");
        check(grid.Sample(110, 30).status == GisMath::TerrainGridStatus::NoData &&
            grid.Sample(110.0005, 30.0005).status == GisMath::TerrainGridStatus::NoData, "all missing remains unknown");
    }
    {
        const std::vector<double> heights(4, 0);
        auto view = viewOf(heights); view.longitudeStep = view.latitudeStep = 0.1;
        const GisMath::TerrainGrid grid(view);
        check(grid.IsValid() && grid.Height(110.05, 30.05) == 0, "coarse real-zero grid has no ECEF chord error");
    }
    {
        const std::vector<double> heights{0, 1, 2, 10, 11, 12};
        auto view = viewOf(heights); view.columns = 3; view.longitudeStep = 0.0005;
        const GisMath::TerrainGrid grid(view);
        check(grid.IsValid() && std::abs(grid.Height(110.00025, 30.00075) - 3) < 1e-7,
            "non-square resolution and dimension");
        check(grid.BuildIndices().size() == 12, "all cells use common topology");
        check(grid.Height(110.001, 30) == 12, "non-square outer boundary");
    }
    {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const std::vector<double> heights{-10, 0, nan, 20};
        auto view = viewOf(heights); view.noData = nan;
        const GisMath::TerrainGrid marked(view);
        check(marked.IsValid() && marked.BuildIndices().size() == 3 &&
            marked.Sample(110, 30).status == GisMath::TerrainGridStatus::NoData, "explicit NaN marker supported");
        view.noData.reset();
        check(GisMath::TerrainGrid(view).ValidationError() == GisMath::TerrainGridError::Elevation,
            "undeclared NaN is invalid data");
    }
    {
        const std::vector<double> heights{-10, 0, 10, 20};
        const auto original = viewOf(heights);
        auto view = original; view.columns = 1;
        check(!GisMath::TerrainGrid(view).IsValid(), "too few columns");
        view = original; view.elevationCount = 3;
        check(GisMath::TerrainGrid(view).ValidationError() == GisMath::TerrainGridError::SampleCount, "wrong sample count");
        view = original; view.elevations = nullptr;
        check(!GisMath::TerrainGrid(view).IsValid(), "null samples");
        view = original; view.longitudeStep = 0;
        check(!GisMath::TerrainGrid(view).IsValid(), "zero step");
        view = original; view.latitudeStep = -0.001;
        check(!GisMath::TerrainGrid(view).IsValid(), "negative step");
        view = original; view.longitudeStep = std::numeric_limits<double>::infinity();
        check(!GisMath::TerrainGrid(view).IsValid(), "non-finite geometry");
        view = original; view.westCenter = 180;
        check(!GisMath::TerrainGrid(view).IsValid(), "antimeridian wrap is not inferred");
        view = original; view.southCenter = 90;
        check(!GisMath::TerrainGrid(view).IsValid(), "out-of-range northern boundary");
        view = original; view.noData = std::numeric_limits<double>::infinity();
        check(GisMath::TerrainGrid(view).ValidationError() == GisMath::TerrainGridError::NoDataMarker, "infinite NoData marker");
        view = original; view.columns = view.rows = std::numeric_limits<std::uint32_t>::max();
        check(GisMath::TerrainGrid(view).ValidationError() == GisMath::TerrainGridError::Dimensions, "bounded index arithmetic");
        const GisMath::TerrainGrid invalid;
        check(invalid.Sample(110, 30).status == GisMath::TerrainGridStatus::InvalidGrid &&
            invalid.BuildIndices().empty(), "invalid grid fails without dereferencing samples");
    }
    {
        const std::vector<double> heights(4, 0);
        auto view = viewOf(heights);
        view.westCenter = view.southCenter = 0;
        view.longitudeStep = view.latitudeStep = 1e-310;
        const GisMath::TerrainGrid grid(view);
        check(grid.IsValid() && grid.Height(5e-311, 5e-311) == 0, "finite subnormal geometry");
        check(grid.Sample(1, 1).status == GisMath::TerrainGridStatus::OutsideCoverage,
            "tiny steps do not turn an infinite normalized query into a valid boundary");
    }
    return failures;
}

int CheckTriangleMesh();
int CheckSimplePolygon();
int main()
{
    const int terrain = CheckTerrainGrid();
    const int mesh = CheckTriangleMesh();
    const int polygon = CheckSimplePolygon();
    std::printf("TerrainGridCheck: %d failure(s)\nTriangleMeshCheck: %d failure(s)\nSimplePolygonCheck: %d failure(s)\n",
        terrain, mesh, polygon);
    return terrain || mesh || polygon ? 1 : 0;
}
