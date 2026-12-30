#include <Hydrology/Volumes.h>
#ifdef HYDROLOGY_RK4_REFERENCE
#include <Math/RK4.h>
#endif
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <locale>
#include <sstream>
#include <string>
#include <vector>

namespace
{
int failures = 0;
void Check(bool condition, const char* label)
{
    if(!condition) { ++failures; std::fprintf(stderr, "Volumes FAIL: %s\n", label); }
}
bool Near(double actual, double expected, double tolerance = 1e-11)
{
    return std::isfinite(actual) &&
        std::abs(actual - expected) <= tolerance * std::max(std::abs(expected), 1e-300);
}
struct Case
{
    std::uint32_t columns{2}, rows{2};
    std::vector<double> oldHeights{-2, -2, -2, -2};
    std::vector<double> newHeights{-2, -2, -2, -2};
    Hydrology::Domain domain{"test-project", "confirmed-boundary", 1, "synthetic-horizontal-areas", 1, "m2",
        {2, 2, 110, 30, 0.001, 0.001, "EPSG:4326"}, {{true, 3, 6}}};
    Hydrology::Survey Survey(bool current) const
    {
        const auto& values = current ? newHeights : oldHeights;
        return {{"test-project", "survey", current ? 2u : 1u, "EPSG:4326", "WGS84_ELLIPSOID_METRE", "m"},
            {columns, rows, 110, 30, domain.layout.longitudeStep, domain.layout.latitudeStep,
                values.data(), values.size(), -9999}};
    }
    Hydrology::Levels Levels(std::vector<double> values) const
    {
        return {"test-project", "design-water-levels", 1, "WGS84_ELLIPSOID_METRE", "m", std::move(values)};
    }
};
void CheckStorageAndSlopes()
{
    {
        Case c;
        const auto result = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({-3, -2, -1, 0, 1}));
        Check(result.status == Hydrology::Status::Complete && result.points.size() == 5, "flat negative-bed complete storage");
        if(result.points.size() == 5)
        {
            const std::array<double, 5> areas{0, 0, 9, 9, 9}, volumes{0, 0, 9, 18, 27};
            for(unsigned i = 0; i < 5; ++i)
                Check(Near(result.points[i].waterAreaM2, areas[i]) && Near(result.points[i].volumeM3, volumes[i]),
                    "independent flat-bed dry/equal/wet hand calculation");
            for(unsigned i = 1; i < 5; ++i)
                Check(result.points[i].volumeM3 >= result.points[i-1].volumeM3 &&
                    result.points[i].waterAreaM2 >= result.points[i-1].waterAreaM2, "ordered curve monotonicity");
        }
        Check(Near(result.coverage.boundaryAreaM2, 9) && Near(result.coverage.validAreaM2, 9) &&
            Near(result.coverage.missingAreaM2, 0) && Near(result.coverage.coverageFraction, 1), "confirmed nonuniform areas");
        c.newHeights.assign(4, 0);
        auto levels = c.Levels({2, 0, 1, 1});
        auto domain = c.domain;
        const auto zero = Hydrology::Storage(c.Survey(true), domain, levels);
        Check(zero.points.size() == 4 && zero.points[0].levelM == 2 && zero.points[1].levelM == 0 &&
            zero.points[2].levelM == 1 && zero.points[3].levelM == 1, "caller water-level order preserved");
        if(zero.points.size() == 4)
            Check(Near(zero.points[1].waterAreaM2, 0) && Near(zero.points[1].volumeM3, 0) &&
                Near(zero.points[2].volumeM3, 9), "real zero bed is not missing");
        domain.cells[0].included = false; levels.values.clear();
        Check(zero.metadata.domain.cells[0].included && zero.metadata.waterLevels &&
            zero.metadata.waterLevels->values.size() == 4 && zero.current.version == 2 &&
            zero.metadata.integrationRule == "linear_NW_SE_horizontal_area_positive_part_v1",
            "result owns reproducible domain, levels, identities and measurement rule");
    }
    {
        Case c;
        c.domain.cells[0] = {true, 6, 9};
        c.newHeights = {2, -9999, 1, -2}; // Wet depths -2,-1,2 on SW.
        const auto result = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({0}));
        Check(result.status == Hydrology::Status::Partial && result.points.size() == 1, "one complete face only");
        if(!result.points.empty())
            Check(Near(result.points[0].waterAreaM2, 2) && Near(result.points[0].volumeM3, 4.0/3.0),
                "one positive vertex: area 6/3, volume 4/3");
        Check(Near(result.coverage.validAreaM2, 6) && Near(result.coverage.missingAreaM2, 9) &&
            Near(result.coverage.coverageFraction, 0.4), "partial result is valid-area subtotal");
        c.newHeights = {2, -9999, -1, -2}; // Wet depths -2,1,2.
        const auto two = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({0}));
        Check(two.points.size() == 1 && Near(two.points[0].waterAreaM2, 4) &&
            Near(two.points[0].volumeM3, 10.0/3.0), "two positive vertices: area 4, volume 10/3");
    }
}
void CheckChangesAndCoverage()
{
    {
        Case c;
        c.oldHeights.assign(4, -2); c.newHeights.assign(4, 0);
        const auto rise = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(rise.status == Hydrology::Status::Complete && rise.covered &&
            Near(rise.covered->depositionM3, 18) && Near(rise.covered->erosionM3, 0) &&
            Near(rise.covered->netM3, 18), "uniform raising is deposition");
        Check(rise.indices == std::vector<std::uint32_t>{0, 2, 3, 0, 3, 1} &&
            rise.vertexChangeM == std::vector<double>(4, 2), "change mesh uses common topology and signed vertex differences");
        c.newHeights.assign(4, -4);
        const auto drop = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(drop.covered && Near(drop.covered->depositionM3, 0) && Near(drop.covered->erosionM3, 18) &&
            Near(drop.covered->netM3, -18), "uniform lowering is erosion");
    }
    {
        Case c;
        c.columns = 3; c.domain.layout.columns = 3;
        c.oldHeights.assign(6, 0); c.newHeights = {1, 0, -1, 1, 0, -1};
        c.domain.cells = {{true, 3, 3}, {true, 3, 3}};
        const auto both = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(both.covered && Near(both.covered->depositionM3, 3) && Near(both.covered->erosionM3, 3) &&
            Near(both.covered->netM3, 0), "same domain retains deposition and erosion separately");
        c.domain.cells[1].included = false;
        const auto mask = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(mask.covered && Near(mask.coverage.boundaryAreaM2, 6) &&
            Near(mask.covered->depositionM3, 3) && Near(mask.covered->erosionM3, 0) && mask.indices.size() == 6,
            "one cell mask excludes other changes without changing area rules");
    }
    {
        Case c;
        c.domain.cells[0] = {true, 6, 9};
        c.oldHeights = {0, -9999, 0, 0}; c.newHeights = {-2, -9999, 1, 2};
        const auto mixed = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(mixed.status == Hydrology::Status::Partial && mixed.covered &&
            Near(mixed.covered->depositionM3, 10.0/3.0) && Near(mixed.covered->erosionM3, 4.0/3.0) &&
            Near(mixed.covered->netM3, 2), "mixed signs within one triangle do not cancel gross amounts");
        Check(mixed.vertexChangeM.size() == 4 && std::isnan(mixed.vertexChangeM[1]) &&
            mixed.indices == std::vector<std::uint32_t>{0, 2, 3}, "partial mesh excludes missing faces");
        c.oldHeights = {0, -9999, 0, 0}; c.newHeights = {0, 0, -9999, 0};
        const auto intersection = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(intersection.status == Hydrology::Status::NoCoverage && !intersection.covered &&
            intersection.indices.empty() && intersection.vertexChangeM.empty() &&
            Near(intersection.coverage.missingAreaM2, 15), "two-period valid intersection, never union or filling");
        c.newHeights.assign(4, -9999);
        const auto empty = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({0}));
        Check(empty.status == Hydrology::Status::NoCoverage && empty.points.empty(), "all missing produces no storage number");
        c.domain.cells[0].included = false;
        const auto boundary = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(boundary.status == Hydrology::Status::EmptyBoundary && !boundary.covered &&
            boundary.indices.empty() && Near(boundary.coverage.boundaryAreaM2, 0), "empty boundary has no numerical result");
    }
}
void CheckValidation()
{
    Case c;
    const auto rejectStorage = [&](Hydrology::Survey survey, Hydrology::Domain domain, Hydrology::Levels levels,
        Hydrology::Status status, const char* label)
    {
        const auto result = Hydrology::Storage(survey, domain, levels);
        Check(result.status == status && result.points.empty() && !result.error.empty(), label);
    };
    auto survey = c.Survey(true);
    survey.grid.westCenter += 0.00001;
    rejectStorage(survey, c.domain, c.Levels({0}), Hydrology::Status::Incompatible, "shifted grid rejected without resampling");
    survey = c.Survey(true); survey.source.projectId = "another-project";
    rejectStorage(survey, c.domain, c.Levels({0}), Hydrology::Status::Incompatible, "different engineering project rejected");
    survey = c.Survey(true); survey.source.verticalDatum = "LOCAL_DATUM";
    rejectStorage(survey, c.domain, c.Levels({0}), Hydrology::Status::Incompatible, "unknown height datum rejected");
    survey = c.Survey(true); survey.source.elevationUnit = "cm";
    rejectStorage(survey, c.domain, c.Levels({0}), Hydrology::Status::Incompatible, "non-metre survey rejected");
    survey = c.Survey(true); survey.source.horizontalCrs = "EPSG:3857";
    rejectStorage(survey, c.domain, c.Levels({0}), Hydrology::Status::Incompatible, "unconverted CRS rejected");
    auto domain = c.domain; domain.areaUnit = "degree2";
    rejectStorage(c.Survey(true), domain, c.Levels({0}), Hydrology::Status::Incompatible, "angular area is not horizontal square metres");
    domain = c.domain; domain.boundaryVersion = 0;
    rejectStorage(c.Survey(true), domain, c.Levels({0}), Hydrology::Status::InvalidInput, "zero boundary version rejected");
    domain = c.domain; domain.cells[0].southWestM2 = 0;
    rejectStorage(c.Survey(true), domain, c.Levels({0}), Hydrology::Status::InvalidInput, "included zero area rejected");
    domain = c.domain; domain.cells[0].northEastM2 = std::numeric_limits<double>::quiet_NaN();
    rejectStorage(c.Survey(true), domain, c.Levels({0}), Hydrology::Status::InvalidInput, "NaN triangle area rejected");
    domain = c.domain; domain.cells[0].southWestM2 = std::numeric_limits<double>::infinity();
    rejectStorage(c.Survey(true), domain, c.Levels({0}), Hydrology::Status::InvalidInput, "infinite triangle area rejected");
    domain = c.domain; domain.cells.clear();
    rejectStorage(c.Survey(true), domain, c.Levels({0}), Hydrology::Status::InvalidInput, "incorrect mask dimensions rejected");
    auto levels = c.Levels({0}); levels.unit = "cm";
    rejectStorage(c.Survey(true), c.domain, levels, Hydrology::Status::Incompatible, "water-level units checked");
    levels = c.Levels({0}); levels.verticalDatum = "UNKNOWN";
    rejectStorage(c.Survey(true), c.domain, levels, Hydrology::Status::Incompatible, "water-level datum checked");
    levels = c.Levels({std::numeric_limits<double>::infinity()});
    rejectStorage(c.Survey(true), c.domain, levels, Hydrology::Status::InvalidInput, "non-finite water level rejected");
    rejectStorage(c.Survey(true), c.domain, c.Levels({}), Hydrology::Status::InvalidInput, "empty level request rejected");
    survey = c.Survey(true); survey.source.version = 0;
    rejectStorage(survey, c.domain, c.Levels({0}), Hydrology::Status::InvalidInput, "source version required");
    auto previous = c.Survey(false), current = c.Survey(true);
    current.source.version = previous.source.version;
    auto change = Hydrology::Compare(previous, current, c.domain);
    Check(change.status == Hydrology::Status::StaleSource && !change.covered && change.indices.empty(),
        "same source version must strictly increase");
    current.source.version = 0;
    Check(Hydrology::Compare(previous, current, c.domain).status == Hydrology::Status::InvalidInput, "invalid source version is not freshness proof");
    previous.source.version = 3; current = c.Survey(true);
    Check(Hydrology::Compare(previous, current, c.domain).status == Hydrology::Status::StaleSource, "decreasing source version rejected");
    current.source.sourceId = "independent-survey"; current.source.version = 1;
    Check(Hydrology::Compare(previous, current, c.domain).status == Hydrology::Status::Complete,
        "different sources use explicit caller previous/current ordering");
    c.newHeights[0] = std::numeric_limits<double>::infinity();
    rejectStorage(c.Survey(true), c.domain, c.Levels({0}), Hydrology::Status::InvalidInput, "undeclared non-finite elevation rejected");
}
void CheckNumerics()
{
    {
        Case c;
        c.newHeights.assign(4, -1e308); c.domain.cells[0] = {true, 1e-308, 1e-308};
        const auto result = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({0}));
        Check(result.status == Hydrology::Status::Complete && result.points.size() == 1 &&
            Near(result.points[0].volumeM3, 2), "scaled product avoids a+b+c intermediate overflow");
    }
    {
        Case c;
        c.domain.cells[0] = {true, 3, 1};
        c.newHeights = {1e16, -9999, -1, -1};
        const auto stable = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({0}));
        Check(stable.status == Hydrology::Status::Partial && stable.points.size() == 1 &&
            Near(stable.points[0].waterAreaM2, 6e-16) && Near(stable.points[0].volumeM3, 3e-16),
            "large dry vertex does not erase tiny positive storage");
        c.newHeights = {1e308, -9999, 1e308, -1e308};
        const auto ratio = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({0}));
        Check(ratio.points.size() == 1 && Near(ratio.points[0].waterAreaM2, 0.75) &&
            Near(ratio.points[0].volumeM3, 2.5e307), "scaled wet fractions avoid c-a denominator overflow");
    }
    {
        Case c;
        c.domain.cells[0] = {true, 3, 1};
        c.oldHeights = {0, -9999, 0, 0}; c.newHeights = {-1e16, -9999, 1, 1e16};
        const auto change = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(change.covered && Near(change.covered->netM3, 1) &&
            change.covered->depositionM3 > 1e15 && change.covered->erosionM3 > 1e15,
            "compensated signed net preserves small volume amid gross cancellation");
    }
    {
        Case c;
        const double maximum = std::numeric_limits<double>::max();
        c.domain.cells[0] = {true, maximum, maximum};
        auto storage = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({0}));
        Check(storage.status == Hydrology::Status::NumericError && storage.points.empty(), "area overflow is not a credible result");
        c.domain.cells[0] = {true, 1, 1}; c.newHeights.assign(4, -maximum);
        storage = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({0}));
        Check(storage.status == Hydrology::Status::NumericError && storage.points.empty(), "volume overflow removes every point");
        storage = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({maximum}));
        Check(storage.status == Hydrology::Status::NumericError && storage.points.empty(), "water-depth subtraction overflow explicit");
        c.oldHeights.assign(4, -maximum); c.newHeights.assign(4, maximum);
        const auto change = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(change.status == Hydrology::Status::NumericError && !change.covered &&
            change.indices.empty() && change.vertexChangeM.empty(), "survey difference overflow removes numerical/mesh outputs");
    }
}
void CheckCompensatedSum()
{
    Math::CompensatedSum sum;
    Check(sum.Add(1e16) && sum.Add(1), "shared compensated sum accepts finite values");
    const double prior = sum.Value();
    Check(!sum.Add(std::numeric_limits<double>::quiet_NaN()) && sum.Value() == prior,
        "shared sum rejects NaN without changing prior total");
    Check(!sum.Add(std::numeric_limits<double>::infinity()) && sum.Value() == prior,
        "shared sum rejects infinity without changing prior total");
    Check(sum.Add(-1e16) && sum.Value() == 1, "shared compensation preserves 1e16+1-1e16");
    Math::CompensatedSum overflow;
    const double maximum = std::numeric_limits<double>::max();
    Check(overflow.Add(maximum) && !overflow.Add(maximum) && overflow.Value() == maximum,
        "shared sum atomically rejects overflow and retains prior total");
    Check(overflow.Add(-maximum) && overflow.Value() == 0, "overflow rejection retains reusable prior state");
}
#ifdef HYDROLOGY_RK4_REFERENCE
struct LinearArea { double intercept, slope; };
void LinearAreaRate(double height, const Math::CVector&, Math::CVector& derivative, void* context)
{
    const auto& area = *static_cast<const LinearArea*>(context);
    // Independent rectangular planar ramp: dV/dH is its linear wet/exceedance
    // area, derived from the width fraction, not Hydrology's triangle formula.
    derivative.Resize(1);
    derivative(0) = area.intercept + area.slope * height;
}
double IntegrateLinearArea(LinearArea area, double endpoint)
{
    Numerical::CRK4 reference(LinearAreaRate, 1, &area);
    Math::CVector value(1u); // Existing public constructor initializes to zero.
    value(0) = 0;
    double at = 0;
    for(unsigned step = 0; step < 8; ++step) reference.Step(at, value, endpoint / 8);
    Check(Near(at, endpoint), "RK4 reference reaches requested level");
    return value(0);
}
void CheckRK4Reference()
{
    Case c;
    c.domain.cells[0] = {true, 3, 3}; // Rectangle horizontal area = 6 m2.
    c.newHeights = {0, 2, 0, 2}; // Uniform width ramp z=2*x, 0<=x<=1.
    const auto storage = Hydrology::Storage(c.Survey(true), c.domain, c.Levels({0, 0.5, 1, 1.5, 2}));
    const double storageReference = IntegrateLinearArea({0, 3}, 2); // A(H)=3H, V(2)=6.
    Check(storage.status == Hydrology::Status::Complete && storage.points.size() == 5,
        "RK4 planar-ramp real Storage result");
    if(storage.points.size() != 5) return;
    for(const auto& point : storage.points)
        Check(Near(point.waterAreaM2, 3 * point.levelM) && Near(point.volumeM3, 1.5 * point.levelM * point.levelM),
            "Storage versus independent linear-area analytic curve");
    Check(Near(storage.points.back().volumeM3, storageReference) && Near(storageReference, 6),
        "Storage versus existing CRK4::Step");

    c.oldHeights.assign(4, 0); c.newHeights = {-4, 2, -4, 2};
    // Signed ramp delta=-4+6*x. Positive-layer area=2-H for 0..2;
    // negative-layer area=4-H for 0..4. Independent integrals are 2 and 8 m3.
    const double depositionReference = IntegrateLinearArea({2, -1}, 2);
    const double erosionReference = IntegrateLinearArea({4, -1}, 4);
    const auto change = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
    Check(change.status == Hydrology::Status::Complete && change.covered,
        "RK4 signed-ramp real Compare result");
    if(!change.covered) return;
    Check(Near(change.covered->depositionM3, depositionReference) && Near(depositionReference, 2) &&
        Near(change.covered->erosionM3, erosionReference) && Near(erosionReference, 8) &&
        Near(change.covered->netM3, -6), "Compare gross positive/negative amounts versus RK4 and analytic areas");
    std::printf("RK4 reference: storage=%.17g rk4=%.17g analytic=6; deposition=%.17g rk4=%.17g analytic=2; erosion=%.17g rk4=%.17g analytic=8; net=%.17g analytic=-6\n",
        storage.points.back().volumeM3, storageReference, change.covered->depositionM3, depositionReference,
        change.covered->erosionM3, erosionReference, change.covered->netM3);
}
#endif

bool Number(const std::string& text, double& value)
{
    std::istringstream stream(text); stream.imbue(std::locale::classic());
    if(!(stream >> value)) return false;
    stream >> std::ws;
    return stream.eof() && !stream.bad() && std::isfinite(value);
}
bool ReadAscii(const std::filesystem::path& path, std::vector<double>& cells)
{
    std::ifstream file(path);
    file.imbue(std::locale::classic());
    if(!file) return false;
    const std::array<std::string, 6> keys{"ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "NODATA_value"};
    const std::array<double, 6> values{5, 2, 500000, 3400000, 10, -9999};
    for(unsigned i = 0; i < keys.size(); ++i)
    {
        std::string key; double value;
        if(!(file >> key >> value) || key != keys[i] || value != values[i]) return false;
    }
    cells.clear();
    double value;
    for(unsigned i = 0; i < 10; ++i)
    {
        if(!(file >> value) || !std::isfinite(value)) return false;
        cells.push_back(value);
    }
    std::string extra;
    return !(file >> extra);
}
std::vector<std::string> Csv(const std::string& line)
{
    std::vector<std::string> fields;
    std::size_t start = 0;
    for(;;)
    {
        const auto comma = line.find(',', start);
        fields.push_back(line.substr(start, comma == std::string::npos ? comma : comma - start));
        if(comma == std::string::npos) break;
        start = comma + 1;
    }
    return fields;
}
bool Line(std::ifstream& file, std::string& line)
{
    if(!std::getline(file, line)) return false;
    if(!line.empty() && line.back() == '\r') line.pop_back();
    return true;
}
void CheckPortableFixture(const std::filesystem::path& path)
{
    const int before = failures;
    std::vector<double> previousCells, currentCells, boundary;
    const bool read = ReadAscii(path / "previous.asc", previousCells) &&
        ReadAscii(path / "current.asc", currentCells) && ReadAscii(path / "boundary.asc", boundary);
    Check(read, "mandatory portable ASCII fixtures and exact metre-grid headers");
    if(!read) return;
    const std::vector<double> expectedCurrent{1,1,0,-2,-2,1,1,0,-2,-2};
    const std::vector<double> expectedBoundary{1,1,0,1,1,1,0,0,1,1};
    Check(previousCells == std::vector<double>(10, -1) && currentCells == expectedCurrent &&
        boundary == expectedBoundary, "portable flat-zone samples and mask are unchanged");
    if(previousCells != std::vector<double>(10, -1) || currentCells != expectedCurrent || boundary != expectedBoundary) return;
    std::ifstream levelFile(path / "levels.csv");
    std::string line;
    Check(Line(levelFile, line) && line == "level_m", "mandatory level CSV header");
    std::vector<double> levels;
    while(Line(levelFile, line))
    {
        double value = 0;
        if(!Number(line, value)) { Check(false, "finite level CSV number"); return; }
        levels.push_back(value);
    }
    const std::vector<double> expectedLevels{-2,-1,0,1,2};
    Check(levels == expectedLevels, "portable level list");
    if(levels != expectedLevels) return;
    std::ifstream expectedFile(path / "expected.csv");
    Check(Line(expectedFile, line) && line == "kind,level_m,water_area_m2,volume_m3,deposition_m3,erosion_m3,net_m3",
        "mandatory expected CSV header");
    const std::array<double, 5> expectedAreas{0,400,400,400,700}, expectedVolumes{0,400,800,1200,1900};
    for(unsigned i = 0; i < 5; ++i)
    {
        Check(Line(expectedFile, line), "expected CSV storage row exists");
        const auto fields = Csv(line);
        double level = 0, area = 0, volume = 0;
        const bool valid = fields.size() == 7 && fields[0] == "storage" &&
            Number(fields[1], level) && Number(fields[2], area) && Number(fields[3], volume) &&
            fields[4].empty() && fields[5].empty() && fields[6].empty();
        Check(valid && level == expectedLevels[i] && area == expectedAreas[i] && volume == expectedVolumes[i],
            "expected CSV agrees with independent constant-platform hand calculation");
    }
    Check(Line(expectedFile, line), "expected CSV change row exists");
    const auto fields = Csv(line);
    double deposition = 0, erosion = 0, net = 0;
    Check(fields.size() == 7 && fields[0] == "change" && fields[1].empty() && fields[2].empty() &&
        fields[3].empty() && Number(fields[4], deposition) && Number(fields[5], erosion) && Number(fields[6], net) &&
        deposition == 600 && erosion == 400 && net == 200, "expected CSV change hand totals");
    Check(!Line(expectedFile, line), "no extra expected CSV rows");
    if(failures != before) return;

    Case c;
    c.columns = 6; c.rows = 3;
    c.domain.layout.columns = 6; c.domain.layout.rows = 3;
    c.domain.areaSourceId = "portable-planar10m-confirmed-horizontal-cell-areas";
    c.domain.cells.assign(10, {false, 50, 50});
    c.oldHeights.assign(18, -9999); c.newHeights.assign(18, -9999);
    bool equivalent = true;
    for(std::uint32_t row = 0; row < 2; ++row)
        for(std::uint32_t col = 0; col < 5; ++col)
        {
            const auto index = std::size_t(row) * 5 + col;
            if(boundary[index] != 1) continue;
            c.domain.cells[index].included = true;
            for(auto vertex : std::array<std::uint32_t,4>{row*6+col, row*6+col+1, (row+1)*6+col, (row+1)*6+col+1})
            {
                if((c.oldHeights[vertex] != -9999 && c.oldHeights[vertex] != previousCells[index]) ||
                   (c.newHeights[vertex] != -9999 && c.newHeights[vertex] != currentCells[index])) equivalent = false;
                c.oldHeights[vertex] = previousCells[index]; c.newHeights[vertex] = currentCells[index];
            }
        }
    Check(equivalent, "selected raster cells map to equal-valued shared vertices; no slope reinterpretation");
    if(!equivalent) return;
    const auto storage = Hydrology::Storage(c.Survey(true), c.domain, c.Levels(levels));
    const auto change = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
    Check(storage.status == Hydrology::Status::Complete && storage.points.size() == 5 &&
        Near(storage.coverage.boundaryAreaM2, 700) && change.status == Hydrology::Status::Complete && change.covered,
        "portable fixture has complete common selected area");
    if(storage.points.size() == 5 && change.covered)
    {
        for(unsigned i = 0; i < 5; ++i)
            Check(Near(storage.points[i].waterAreaM2, expectedAreas[i]) &&
                Near(storage.points[i].volumeM3, expectedVolumes[i]), "portable fixture measured storage matches expected CSV");
        Check(Near(change.covered->depositionM3, 600) && Near(change.covered->erosionM3, 400) &&
            Near(change.covered->netM3, 200), "portable fixture measured change matches expected CSV");
        std::printf("fixture flat-zones synthetic-index-labels-only: area_m2=%.17g; storage(level_m,water_area_m2,volume_m3)=",
            storage.coverage.boundaryAreaM2);
        for(const auto& point : storage.points) std::printf("(%.17g,%.17g,%.17g)", point.levelM, point.waterAreaM2, point.volumeM3);
        std::printf("; deposition_m3=%.17g erosion_m3=%.17g net_m3=%.17g\n",
            change.covered->depositionM3, change.covered->erosionM3, change.covered->netM3);
    }
}
}
int main(int argc, char** argv)
{
    if(argc != 2)
    {
        std::fprintf(stderr, "Usage: VolumesCheck <required fixtures/flat-zones directory>\n");
        return 2;
    }
    CheckCompensatedSum();
    CheckStorageAndSlopes();
    CheckChangesAndCoverage();
    CheckValidation();
    CheckNumerics();
#ifdef HYDROLOGY_RK4_REFERENCE
    CheckRK4Reference();
#endif
    CheckPortableFixture(std::filesystem::u8path(argv[1]));
    std::printf("VolumesCheck: %d failure(s)\n", failures);
    return failures ? 1 : 0;
}
