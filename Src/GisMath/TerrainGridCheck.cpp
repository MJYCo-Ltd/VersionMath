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
bool BenchmarkTerrain(const CheckBenchmark::Options& options)
{
    using CheckBenchmark::Values;
    using Point = std::array<double,3>;
    const auto n = options.size;
    std::vector<double> heights;
    std::vector<Point> vertices;
    for(unsigned row = 0; row < n; ++row) for(unsigned col = 0; col < n; ++col)
    {
        const double height = (row*17+col*31)%97 * .125 - 6 + row*.002;
        heights.push_back((row*7+col*11)%101 == 23 ? -9999 : height);
        vertices.push_back({double(col), double(n-1-row), height});
    }
    const GisMath::TerrainGrid grid({n,n,110,30,.0001,.0001,heights.data(),heights.size(),-9999});
    if(!grid.IsValid()) return false;
    std::vector<std::array<double,2>> queries;
    for(unsigned row = 0; row+1 < n; ++row) for(unsigned col = 0; col+1 < n; ++col)
        queries.push_back({col+.25, n-1-row-.75});
    const auto sample = [&]()
    {
        std::vector<GisMath::TerrainGridSample> result;
        result.reserve(queries.size());
        for(const auto& q : queries) result.push_back(grid.Sample(110+q[0]*.0001,30+q[1]*.0001));
        return result;
    };
    bool ok = CheckBenchmark::Run("sample", options.repeats, sample, [&](const auto& result)
    {
        Values values;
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
    const auto indices = grid.BuildIndices();
    const auto indexValues = [&](const auto& result)
    {
        Values values;
        values.Require(!result.empty() && result.size()%3 == 0 && result.size() == indices.size());
        values.Add(double(result.size()));
        for(auto index : result) { values.Require(index < heights.size()); values.Add(double(index)); }
        return values;
    };
    ok = CheckBenchmark::Run("indices", options.repeats, [&]() { return grid.BuildIndices(); }, indexValues) && ok;
    Math::TriangleMeshIndex mesh;
    mesh.Build(vertices, indices); // Building the acceleration structure is untimed.
    const auto sampled = sample();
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
    std::vector<Math::SimplePolygonPoint> ring;
    for(unsigned i = 0; i < n; ++i)
    {
        const double angle = 6.2831853071795864769*i/n;
        const double radius = i%2 ? 90 : 100;
        ring.push_back({radius*std::cos(angle),radius*std::sin(angle),7});
    }
    ok = CheckBenchmark::Run("polygon", options.repeats, [&]()
    {
        Math::SimplePolygonMesh result;
        if(!Math::TriangulateSimplePolygon(ring,result)) result.indices.clear();
        return result;
    }, [&](const auto& result)
    {
        Values values;
        values.Require(result.vertices.size() == n && result.indices.size() == (n-2)*3);
        values.Add(double(result.vertices.size()));
        for(const auto& vertex : result.vertices) { values.Add(vertex.x); values.Add(vertex.y); values.Add(vertex.z); }
        values.Add(double(result.indices.size()));
        for(auto index : result.indices) { values.Require(index < result.vertices.size()); values.Add(double(index)); }
        return values;
    }) && ok;
    return ok;
}
}
int main(int argc, char** argv)
{
    if(argc > 1)
    {
        CheckBenchmark::Options options;
        if(!CheckBenchmark::Parse(argc,argv,options))
        {
            std::fprintf(stderr,"Usage: TerrainCheck [--benchmark [repeats:1..51] [size:3..513]]\n");
            return 2;
        }
        return BenchmarkTerrain(options) ? 0 : 1;
    }
    const int terrain = CheckTerrainGrid();
    const int mesh = CheckTriangleMesh();
    const int polygon = CheckSimplePolygon();
    std::printf("TerrainGridCheck: %d failure(s)\nTriangleMeshCheck: %d failure(s)\nSimplePolygonCheck: %d failure(s)\n",
        terrain, mesh, polygon);
    return terrain || mesh || polygon ? 1 : 0;
}
