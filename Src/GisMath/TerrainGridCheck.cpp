#include <GisMath/TerrainGrid.h>
#include <Math/TriangleMesh.h>
#include <Math/SimplePolygon.h>
#include "../CheckBenchmark.h"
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
        const std::vector<double> heights{-10, -9999, 10, 20};
        const GisMath::TerrainGrid grid(viewOf(heights));
        check(grid.BuildIndices() == std::vector<std::uint32_t>{0, 2, 3},
            "missing NE corner preserves only the SW face");
        check(grid.Sample(110.00075, 30.00075).status == GisMath::TerrainGridStatus::NoData &&
            std::abs(grid.Height(110.00025, 30.00025) - 7.5) < 1e-7 &&
            std::abs(grid.Height(110.0005, 30.0005) - 5) < 1e-7,
            "missing NE face leaves SW interior and shared diagonal queryable");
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
        const std::vector<double> heights{4, 5, 6, 7, 8, 9};
        auto view = viewOf(heights); view.rows = 3;
        const GisMath::TerrainGrid grid(view);
        const std::vector<std::uint32_t> expected{0,2,3,0,3,1, 2,4,5,2,5,3};
        check(grid.IsValid() && grid.BuildIndices() == expected,
            "three-row topology preserves exact north-first row-switch order");
        std::vector<std::uint32_t> visited;
        check(grid.ForEachTriangle([&](std::uint32_t, std::uint32_t, unsigned,
            const std::array<std::uint32_t,3>& triangle, bool valid)
        {
            check(valid == grid.IsValidTriangle(triangle), "visitor validity agrees with triangle validation");
            if(valid) visited.insert(visited.end(),triangle.begin(),triangle.end());
        }) && visited == expected, "visitor order agrees with exported indices across row switch");
        auto masked = heights; masked[1] = -9999;
        view.elevations = masked.data(); view.noData = -9999;
        const GisMath::TerrainGrid maskedGrid(view);
        check(maskedGrid.BuildIndices() == std::vector<std::uint32_t>{0,2,3, 2,4,5,2,5,3},
            "non-square row transition remains ordered across a missing-mask change");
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
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const std::vector<double> heights{1,nan,nan, 2,3,nan, nan,nan,nan};
        const GisMath::TerrainGrid grid({3,3,110,30,.001,.001,heights.data(),heights.size(),nan});
        const std::vector<std::uint32_t> expected{0,3,4};
        check(grid.IsValid() && grid.BuildIndices() == expected,
            "sparse NaN grid retains its sole complete local face");
        std::vector<std::uint32_t> visited;
        check(grid.ForEachTriangle([&](std::uint32_t, std::uint32_t, unsigned,
            const std::array<std::uint32_t,3>& triangle, bool valid)
        {
            check(valid == grid.IsValidTriangle(triangle), "NaN face validity agrees with public validator");
            if(valid) visited.insert(visited.end(),triangle.begin(),triangle.end());
        }) && visited == expected && grid.Sample(110.00025,30.00125).status == GisMath::TerrainGridStatus::Valid &&
            grid.Sample(110.002,30).status == GisMath::TerrainGridStatus::NoData,
            "sparse NaN visitor, output order, local sample, and missing area agree");
        const std::vector<double> skippedRow{nan,nan,nan, nan,5,6, nan,8,9};
        const GisMath::TerrainGrid skipped({3,3,110,30,.001,.001,skippedRow.data(),skippedRow.size(),nan});
        check(skipped.BuildIndices() == std::vector<std::uint32_t>{4,7,8,4,8,5},
            "all-missing row is skipped while the next row keeps absolute indices");
    }
    {
        for(unsigned count : {31u,32u,33u})
        {
            const unsigned rows = count == 33 ? 18 : 17;
            std::vector<double> heights(std::size_t(rows)*2,1.0);
            if(count%2) heights[1] = -9999;
            const GisMath::TerrainGrid grid({2,rows,110,30,.001,.001,heights.data(),heights.size(),-9999});
            std::vector<std::uint32_t> expected;
            const bool visited = grid.ForEachTriangle([&](std::uint32_t, std::uint32_t, unsigned,
                const std::array<std::uint32_t,3>& triangle, bool valid)
            {
                check(valid == grid.IsValidTriangle(triangle), "narrow-grid visitor validity matches public validator");
                if(valid) expected.insert(expected.end(),triangle.begin(),triangle.end());
            });
            check(visited && expected.size() == count*3 && grid.BuildIndices() == expected,
                "narrow-grid odd/even face count preserves first-row face order");
        }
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
        const std::vector<double> heights{11,-7,31,42,123.456,53,64,75,86};
        const GisMath::TerrainGrid grid({3,3,110,30,.001,.001,
            heights.data(),heights.size(),std::nullopt});
        check(grid.IsValid() && !grid.View().noData && grid.BuildIndices() ==
            std::vector<std::uint32_t>{0,3,4,0,4,1, 1,4,5,1,5,2, 3,6,7,3,7,4, 4,7,8,4,8,5},
            "unmarked complete multicell grid retains exact north-first face order");
        const double infinity = std::numeric_limits<double>::infinity();
        const double centreLon = 110.001, centreLat = 30.001;
        for(double lon : {std::nextafter(centreLon,-infinity),std::nextafter(centreLon,infinity)})
            for(double lat : {std::nextafter(centreLat,-infinity),std::nextafter(centreLat,infinity)})
            {
                const auto sample = grid.Sample(lon,lat);
                check(sample.status == GisMath::TerrainGridStatus::Valid && sample.height == heights[4],
                    "one-ULP queries on both sides of internal grid lines snap to the shared vertex");
            }
        for(unsigned row : {0u,2u}) for(unsigned col : {0u,2u})
        {
            const double lon = 110+col*.001, lat = 30+(2-row)*.001;
            const double outwardLon = col == 0 ? -infinity : infinity;
            const double outwardLat = row == 0 ? infinity : -infinity;
            for(bool outward : {false,true})
            {
                const auto sample = grid.Sample(std::nextafter(lon,outward ? outwardLon : -outwardLon),
                    std::nextafter(lat,outward ? outwardLat : -outwardLat));
                check(sample.status == GisMath::TerrainGridStatus::Valid && sample.height == heights[row*3+col],
                    "one-ULP queries inside and outside outer corners snap to the surveyed vertex");
            }
            const auto outsideLon = grid.Sample(lon+(col == 0 ? -1e-6 : 1e-6),lat);
            const auto outsideLat = grid.Sample(lon,lat+(row == 0 ? 1e-6 : -1e-6));
            check(outsideLon.status == GisMath::TerrainGridStatus::OutsideCoverage && std::isnan(outsideLon.height) &&
                outsideLat.status == GisMath::TerrainGridStatus::OutsideCoverage && std::isnan(outsideLat.height),
                "queries beyond rounding slack are outside every outer boundary");
        }
    }
    {
        // The usable side of an internal grid edge must agree with the faces
        // exported to independent ray queries, even beside two missing cells.
        const std::vector<double> heights{-9999, 1, 2, 10, 11, 12, 20, 21, -9999};
        const GisMath::TerrainGrid grid({3, 3, 110, 30, .001, .001,
            heights.data(), heights.size(), -9999});
        const auto indices = grid.BuildIndices();
        check(indices == std::vector<std::uint32_t>{1,4,5, 1,5,2, 3,6,7, 3,7,4},
            "sparse multicell topology preserves shared vertices");
        std::vector<std::array<double, 3>> vertices;
        for(unsigned row = 0; row < 3; ++row) for(unsigned col = 0; col < 3; ++col)
            vertices.push_back({double(col), double(2-row), heights[row*3+col]});
        for(const auto& xy : std::array<std::array<double,2>,6>{{
            {1,1.5}, {.5,1}, {1.5,1}, {1,.5}, {.25,1.75}, {1.75,.25}}})
        {
            const auto sample = grid.Sample(110+xy[0]*.001, 30+xy[1]*.001);
            double nearest = std::numeric_limits<double>::infinity();
            bool hit = false;
            for(std::size_t i = 0; i < indices.size(); i += 3)
                hit = Math::IntersectRayTriangle(std::array<double,3>{xy[0],xy[1],100},
                    std::array<double,3>{0,0,-1}, vertices[indices[i]], vertices[indices[i+1]],
                    vertices[indices[i+2]], nearest) || hit;
            check(hit == (sample.status == GisMath::TerrainGridStatus::Valid) &&
                (hit ? std::abs(sample.height-(100-nearest)) < 1e-7 :
                    sample.status == GisMath::TerrainGridStatus::NoData && std::isnan(sample.height)),
                "shared multicell edges and missing interiors agree with exported triangles");
        }
    }
    {
        // In north-first normalized coordinates this plane is h = x + y.
        // Only the tiny exact binary step reaches the 0.001-cell axis cap.
        const std::vector<double> heights{0, 1, 1, 2};
        for(double step : {1.0,std::ldexp(1.0,-42)})
        {
            const GisMath::TerrainGrid grid({2,2,0,0,step,step,heights.data(),heights.size(),std::nullopt});
            check(grid.IsValid(), "ordinary and tiny binary steps define valid tolerance comparison grids");
            for(double distance : {0.0005,0.0015})
                for(unsigned axis = 0; axis < 2; ++axis) for(bool upper : {false,true})
                {
                    const bool snaps = step < 1 && distance < 0.001;
                    const double coordinate = upper ? 1-distance : distance;
                    const double expectedCoordinate = snaps ? (upper ? 1.0 : 0.0) : coordinate;
                    const auto inside = grid.Sample((axis == 0 ? coordinate : .5)*step,
                        (axis == 1 ? coordinate : .5)*step);
                    const double expectedHeight = axis == 0 ? .5+expectedCoordinate : 1.5-expectedCoordinate;
                    check(inside.status == GisMath::TerrainGridStatus::Valid &&
                        std::abs(inside.height-expectedHeight) < 1e-12,
                        "axis snapping uses actual tolerance: only tiny-step 0.0005-cell offsets snap");
                    const double outsideCoordinate = upper ? 1+distance : -distance;
                    const auto outside = grid.Sample((axis == 0 ? outsideCoordinate : .5)*step,
                        (axis == 1 ? outsideCoordinate : .5)*step);
                    if(snaps)
                        check(outside.status == GisMath::TerrainGridStatus::Valid &&
                            std::abs(outside.height-expectedHeight) < 1e-12,
                            "tiny-step rounding tolerance clamps either outer end on both axes");
                    else
                        check(outside.status == GisMath::TerrainGridStatus::OutsideCoverage && std::isnan(outside.height),
                            "outer offsets beyond actual axis tolerance remain outside coverage");
                }
        }
        const std::vector<double> missingNE{0, -9999, 1, 2};
        const GisMath::TerrainGrid grid({2,2,0,0,1,1,missingNE.data(),missingNE.size(),-9999});
        const auto missing = grid.Sample(.5005,.5);
        check(missing.status == GisMath::TerrainGridStatus::NoData && std::isnan(missing.height),
            "ordinary-step NE interior 0.0005 cell beyond diagonal cannot borrow the SW face using tolerance cap");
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
namespace
{
std::vector<Math::SimplePolygonPoint> BenchmarkRing(unsigned n, bool convex)
{
    std::vector<Math::SimplePolygonPoint> ring;
    for(unsigned i = 0; i < n; ++i)
    {
        const double angle = 6.2831853071795864769*i/n;
        const double radius = convex ? 100 : (i%2 ? 90 : 100);
        ring.push_back({radius*std::cos(angle),radius*std::sin(angle),7});
    }
    return ring;
}
std::vector<double> BenchmarkHeights(unsigned n, bool marked,
    std::vector<std::array<double,3>>* vertices = nullptr)
{
    std::vector<double> heights;
    heights.reserve(std::size_t(n)*n);
    if(vertices) { vertices->clear(); vertices->reserve(std::size_t(n)*n); }
    for(unsigned row = 0; row < n; ++row) for(unsigned col = 0; col < n; ++col)
    {
        const double height = (row*17+col*31)%97 * .125 - 6 + row*.002;
        heights.push_back(marked && (row*7+col*11)%101 == 23 ? -9999 : height);
        if(vertices) vertices->push_back({double(col),double(n-1-row),height});
    }
    return heights;
}
CheckBenchmark::Values PolygonValues(const Math::SimplePolygonMesh& result, unsigned n)
{
    CheckBenchmark::Values values;
    values.Require(result.vertices.size() == n && result.indices.size() == (n-2)*3);
    values.Add(double(result.vertices.size()));
    for(const auto& vertex : result.vertices) { values.Add(vertex.x); values.Add(vertex.y); values.Add(vertex.z); }
    values.Add(double(result.indices.size()));
    for(auto index : result.indices) { values.Require(index < result.vertices.size()); values.Add(double(index)); }
    return values;
}
bool RunIndexBenchmark(const char* name, int repeats, const GisMath::TerrainGrid& grid,
    const std::vector<std::uint32_t>& expected)
{
    return CheckBenchmark::Run(name,repeats,[&]() { return grid.BuildIndices(); },[&](const auto& result)
    {
        CheckBenchmark::Values values;
        values.Require(!result.empty() && result.size()%3 == 0 && result == expected);
        values.Add(double(result.size()));
        for(std::size_t i = 0; i < result.size(); ++i)
        {
            values.Add(double(result[i]));
            if(i%3 == 2)
                values.Require(grid.IsValidTriangle({result[i-2],result[i-1],result[i]}));
        }
        return values;
    });
}
bool RunPolygonBenchmark(const char* name, const CheckBenchmark::Options& options, bool convex)
{
    const auto ring = BenchmarkRing(options.size,convex);
    return CheckBenchmark::Run(name,options.repeats,[&]()
    {
        Math::SimplePolygonMesh result;
        if(!Math::TriangulateSimplePolygon(ring,result)) result.indices.clear();
        return result;
    },[&](const auto& result) { return PolygonValues(result,options.size); });
}
enum class SampleQueries { SouthWest, NorthEast, Edges, Vertices };
std::vector<std::array<double,2>> BenchmarkSampleQueries(unsigned n, SampleQueries kind)
{
    std::vector<std::array<double,2>> queries;
    if(kind == SampleQueries::Vertices)
    {
        for(unsigned row = 0; row < n; ++row) for(unsigned col = 0; col < n; ++col)
            queries.push_back({double(col),double(n-1-row)});
        return queries;
    }
    for(unsigned row = 0; row+1 < n; ++row) for(unsigned col = 0; col+1 < n; ++col)
    {
        if(kind == SampleQueries::SouthWest) queries.push_back({col+.25, n-1-row-.75});
        else if(kind == SampleQueries::NorthEast) queries.push_back({col+.75, n-1-row-.25});
        else
        {
            queries.push_back({col+.5,n-1-row-.5}); // Shared NW-SE diagonal.
            queries.push_back({col+1.,n-1-row-.5}); // Vertical cell edge.
            queries.push_back({col+.5,double(n-2-row)}); // Horizontal cell edge.
        }
    }
    return queries;
}
std::vector<GisMath::TerrainGridSample> BenchmarkSample(const GisMath::TerrainGrid& grid,
    const std::vector<std::array<double,2>>& queries)
{
    std::vector<GisMath::TerrainGridSample> result;
    result.reserve(queries.size());
    for(const auto& q : queries) result.push_back(grid.Sample(110+q[0]*.0001,30+q[1]*.0001));
    return result;
}
bool RunSampleBenchmark(const char* name, int repeats, const GisMath::TerrainGrid& grid,
    const std::vector<std::array<double,2>>& queries)
{
    return CheckBenchmark::Run(name,repeats,[&]() { return BenchmarkSample(grid,queries); },[&](const auto& result)
    {
        CheckBenchmark::Values values;
        values.Require(result.size() == queries.size());
        values.Add(double(result.size()));
        std::size_t valid = 0;
        for(const auto& value : result)
        {
            values.Require(value.status == GisMath::TerrainGridStatus::Valid || value.status == GisMath::TerrainGridStatus::NoData);
            values.Add(double(value.status));
            if(value.status == GisMath::TerrainGridStatus::Valid) { values.Add(value.height); ++valid; }
            else { values.Require(std::isnan(value.height)); values.AddMissing(value.height); }
        }
        values.Require(valid > 0);
        return values;
    });
}
bool BenchmarkTerrainSampling(const CheckBenchmark::Options& options)
{
    const auto n = options.size;
    const auto heights = BenchmarkHeights(n,true);
    const GisMath::TerrainGrid grid({n,n,110,30,.0001,.0001,heights.data(),heights.size(),-9999});
    if(!grid.IsValid()) return false;
    bool ok = RunSampleBenchmark("sample",options.repeats,grid,BenchmarkSampleQueries(n,SampleQueries::SouthWest));
    ok = RunSampleBenchmark("sample_ne",options.repeats,grid,BenchmarkSampleQueries(n,SampleQueries::NorthEast)) && ok;
    ok = RunSampleBenchmark("sample_edges",options.repeats,grid,BenchmarkSampleQueries(n,SampleQueries::Edges)) && ok;
    // The original mask has no missing vertex at size 3. Add one only for
    // this scenario, after all scenarios using the unchanged original data.
    auto vertexHeights = heights;
    vertexHeights[n+1] = -9999;
    const GisMath::TerrainGrid verticesGrid({n,n,110,30,.0001,.0001,vertexHeights.data(),vertexHeights.size(),-9999});
    ok = RunSampleBenchmark("sample_vertices",options.repeats,verticesGrid,
        BenchmarkSampleQueries(n,SampleQueries::Vertices)) && ok;
    return ok;
}
bool BenchmarkTerrain(const CheckBenchmark::Options& options)
{
    using CheckBenchmark::Values;
    using Point = std::array<double,3>;
    const auto n = options.size;
    std::vector<Point> vertices;
    const auto heights = BenchmarkHeights(n,true,&vertices);
    const GisMath::TerrainGrid grid({n,n,110,30,.0001,.0001,heights.data(),heights.size(),-9999});
    if(!grid.IsValid()) return false;
    const auto queries = BenchmarkSampleQueries(n,SampleQueries::SouthWest);
    bool ok = RunSampleBenchmark("sample",options.repeats,grid,queries);
    const auto indices = grid.BuildIndices();
    ok = RunIndexBenchmark("indices",options.repeats,grid,indices) && ok;
    Math::TriangleMeshIndex mesh;
    mesh.Build(vertices, indices); // Building the acceleration structure is untimed.
    const auto sampled = BenchmarkSample(grid,queries);
    ok = CheckBenchmark::Run("ray", options.repeats, [&]()
    {
        std::vector<double> result;
        result.reserve(queries.size());
        for(const auto& q : queries)
        {
            double nearest = std::numeric_limits<double>::infinity();
            const bool hit = mesh.Intersect(vertices, indices, Point{q[0],q[1],100},Point{0,0,-1},nearest);
            result.push_back(hit ? nearest : std::numeric_limits<double>::quiet_NaN());
        }
        return result;
    }, [&](const auto& result)
    {
        Values values;
        values.Require(result.size() == queries.size());
        values.Add(double(result.size()));
        for(std::size_t i = 0; i < result.size(); ++i)
        {
            const bool hit = std::isfinite(result[i]);
            values.Require(hit == (sampled[i].status == GisMath::TerrainGridStatus::Valid));
            if(hit) values.Require(std::abs(100-result[i]-sampled[i].height) < 1e-6);
            values.AddMissing(result[i]);
        }
        return values;
    }) && ok;
    ok = RunPolygonBenchmark("polygon",options,false) && ok;
    return ok;
}
bool BenchmarkTerrainGeometry(const CheckBenchmark::Options& options)
{
    const unsigned n = options.size;
    const auto complete = BenchmarkHeights(n,false);
    const auto runIndices = [&](const char* name, const std::vector<double>& heights,
        std::optional<double> marker)
    {
        const GisMath::TerrainGrid grid({n,n,110,30,.0001,.0001,heights.data(),heights.size(),marker});
        if(!grid.IsValid()) return false;
        std::vector<std::uint32_t> expected;
        bool consistent = true;
        const bool visited = grid.ForEachTriangle([&](std::uint32_t, std::uint32_t, unsigned,
            const std::array<std::uint32_t,3>& triangle, bool valid)
        {
            const bool present = grid.IsValidTriangle(triangle);
            consistent = consistent && valid == present;
            if(present) expected.insert(expected.end(),triangle.begin(),triangle.end());
        });
        if(!visited || !consistent || expected.empty() || grid.BuildIndices() != expected) return false;
        return RunIndexBenchmark(name,options.repeats,grid,expected);
    };
    bool ok = runIndices("indices",BenchmarkHeights(n,true),-9999.0);
    ok = RunPolygonBenchmark("polygon",options,false) && ok;
    ok = runIndices("indices_dense",complete,std::nullopt) && ok;
    ok = runIndices("indices_marked",complete,-9999.0) && ok;
    std::vector<double> sparse(std::size_t(n)*n,std::numeric_limits<double>::quiet_NaN());
    sparse[0] = complete[0]; sparse[n] = complete[n]; sparse[n+1] = complete[n+1];
    ok = runIndices("indices_sparse",sparse,std::numeric_limits<double>::quiet_NaN()) && ok;
    std::vector<double> islands(std::size_t(n)*n,std::numeric_limits<double>::quiet_NaN());
    for(unsigned row = 0; row < n; ++row) for(unsigned col = 0; col < n; ++col)
        if(row%16 < 2 && col%16 < 2) islands[row*n+col] = complete[row*n+col];
    ok = runIndices("indices_islands",islands,std::numeric_limits<double>::quiet_NaN()) && ok;
    ok = RunPolygonBenchmark("polygon_convex",options,true) && ok;
    return ok;
}
}
int main(int argc, char** argv)
{
    if(argc > 1)
    {
        CheckBenchmark::Options options;
        const bool geometry = CheckBenchmark::Parse(argc,argv,options,"--benchmark-geometry");
        const bool sampling = CheckBenchmark::Parse(argc,argv,options,"--benchmark-sampling");
        if(!geometry && !sampling && !CheckBenchmark::Parse(argc,argv,options))
        {
            std::fprintf(stderr,"Usage: TerrainCheck [--benchmark | --benchmark-geometry | --benchmark-sampling] [repeats:1..51] [size:3..513]\n");
            return 2;
        }
        return (geometry ? BenchmarkTerrainGeometry(options) :
            sampling ? BenchmarkTerrainSampling(options) : BenchmarkTerrain(options)) ? 0 : 1;
    }
    const int terrain = CheckTerrainGrid();
    const int mesh = CheckTriangleMesh();
    const int polygon = CheckSimplePolygon();
    std::printf("TerrainGridCheck: %d failure(s)\nTriangleMeshCheck: %d failure(s)\nSimplePolygonCheck: %d failure(s)\n",
        terrain, mesh, polygon);
    return terrain || mesh || polygon ? 1 : 0;
}
