#include <Hydrology/Volumes.h>
#include <Hydrology/ProjectedVolumes.h>
#include "../CheckBenchmark.h"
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
    Check(change.status == Hydrology::Status::StaleSource && !change.covered && change.indices.empty() && change.vertexChangeM.empty(),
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
    const auto invalid = Hydrology::Compare(c.Survey(false), c.Survey(true), c.domain);
    Check(invalid.status == Hydrology::Status::InvalidInput && !invalid.error.empty() &&
        !invalid.covered && invalid.indices.empty() && invalid.vertexChangeM.empty(),
        "invalid geographic comparison clears all numerical outputs");
}
void CheckNumerics()
{
    {
        Case c;
        c.newHeights.assign(4,std::numeric_limits<double>::max());
        // Every face is dry, but subtracting this finite level still overflows
        // toward negative infinity and must not be hidden by the dry fast path.
        const auto result = Hydrology::Storage(c.Survey(true),c.domain,
            c.Levels({0,-std::numeric_limits<double>::max()}));
        Check(result.status == Hydrology::Status::NumericError &&
            result.error == "Water depth subtraction overflow" && result.points.empty() &&
            result.coverage.boundaryAreaM2 == 0 && result.coverage.validAreaM2 == 0,
            "all-dry negative depth overflow clears the entire multilevel result");
    }
    {
        Case c;
        c.domain.cells[0] = {true,std::ldexp(1.0,-1020),1};
        c.newHeights = {std::ldexp(1.0,540),-9999,std::ldexp(1.0,540),-std::ldexp(1.0,500)};
        // Only SE is wet. Its similar triangle has each edge shortened by
        // 1/(1+2^40). Wet area rounds to zero (about 2^-1100), but integrating
        // depth 2^500 gives the representable volume 2^-600/(3*(1+2^-40)^2).
        const double edgeCorrection = 1+std::ldexp(1.0,-40);
        const double expectedVolume = std::ldexp(1.0,-600)/(3*edgeCorrection*edgeCorrection);
        const auto result = Hydrology::Storage(c.Survey(true),c.domain,c.Levels({0}));
        Check(result.status == Hydrology::Status::Partial && result.points.size() == 1 &&
            result.points[0].waterAreaM2 == 0 && result.points[0].volumeM3 > 0 &&
            Near(result.points[0].volumeM3,expectedVolume),
            "partly wet area underflow does not erase representable volume");
    }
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
    {
        Case c;
        const double maximum = std::numeric_limits<double>::max();
        c.columns = c.domain.layout.columns = 4;
        c.rows = c.domain.layout.rows = 2;
        c.domain.cells = {{true,1,1},{false,0,0},{true,1,1}};
        c.newHeights = {0,0,-maximum,-maximum, 0,0,-maximum,-maximum};
        // The second requested level overflows accumulation in the first
        // cell, but the first level fails subtraction only in the last cell.
        // Traversal order must retain the first requested level's failure.
        const auto storage = Hydrology::Storage(c.Survey(true),c.domain,
            c.Levels({maximum*.25,maximum*.75}));
        Check(storage.status == Hydrology::Status::NumericError &&
            storage.error == "Water depth subtraction overflow" && storage.points.empty() &&
            storage.coverage.boundaryAreaM2 == 0 && storage.coverage.validAreaM2 == 0 &&
            storage.coverage.missingAreaM2 == 0 && storage.coverage.coverageFraction == 0,
            "multilevel failure preserves earliest requested level error and clears coverage and points");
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

namespace P = Hydrology::Projected;
constexpr double ProjectedFootM = 1200.0 / 3937.0;
struct ProjectedCase
{
    std::vector<double> oldHeights{550, 550, 550, 550};
    std::vector<double> newHeights{550, 550, 550, 550};
    P::Domain domain{"test-project", "projected-boundary", 1, "confirmed-horizontal-areas", 1, "m2",
        {2, 2, 1640416.66667, 10000000, 3, 3, "NAD83_UTM15N_Foot_US", "Foot_US"},
        {{true, 4.5 * ProjectedFootM * ProjectedFootM, 4.5 * ProjectedFootM * ProjectedFootM}}};
    P::Survey Survey(bool current) const
    {
        const auto& values = current ? newHeights : oldHeights;
        return {{"test-project", "projected-bed", current ? 2u : 1u,
                    "NAD83_UTM15N_Foot_US", "NAVD88", "Foot_US"},
            {domain.layout, values.data(), values.size(), -9999}};
    }
    Hydrology::Levels Levels(std::vector<double> values) const
    {
        return {"test-project", "projected-water-levels", 1, "NAVD88", "Foot_US", std::move(values)};
    }
};
// Reuse the same independent hand calculation at both public entry points.
// Three selected cells share vertices; the fourth cell alone uses vertex 8.
template<class TestCase, class Storage, class Compare>
void CheckSharedVertexCase(TestCase& c, double unitM, Storage storage, Compare compare)
{
    c.domain.layout.columns = c.domain.layout.rows = 3;
    c.domain.cells = {{true,3,6},{true,3,6},{true,3,6},{false,0,0}};
    c.oldHeights.assign(9,0);
    c.newHeights = {-1/unitM,0,1/unitM, -1/unitM,0,1/unitM, -1/unitM,0,1/unitM};
    const auto change = compare(c.Survey(false),c.Survey(true),c.domain);
    Check(change.status == Hydrology::Status::Complete && change.covered &&
        Near(change.coverage.boundaryAreaM2,27) && Near(change.coverage.validAreaM2,27) &&
        Near(change.coverage.missingAreaM2,0) && Near(change.coverage.coverageFraction,1),
        "multicell shared-vertex mask has complete selected coverage at both entry points");
    if(change.covered)
        Check(Near(change.covered->depositionM3,5) && Near(change.covered->erosionM3,8) &&
            Near(change.covered->netM3,-3), "multicell positive and negative hand integrals retain both components");
    Check(change.indices == std::vector<std::uint32_t>{0,3,4,0,4,1, 1,4,5,1,5,2, 3,6,7,3,7,4} &&
        change.vertexChangeM.size() == 9, "shared-vertex change topology follows selected cells once");
    if(change.vertexChangeM.size() == 9)
    {
        for(unsigned i = 0; i < 8; ++i)
            Check(Near(change.vertexChangeM[i],double(i%3)-1), "selected shared vertices retain signed metre differences");
        Check(std::isnan(change.vertexChangeM[8]), "finite but unselected vertex remains NaN in change output");
    }
    const auto levels = c.Levels({-.5/unitM,2/unitM,.5/unitM,.5/unitM,-2/unitM});
    const auto curve = storage(c.Survey(true),c.domain,levels);
    Check(curve.status == Hydrology::Status::Complete && curve.points.size() == levels.values.size(),
        "multicell unordered repeated levels produce one result per input");
    if(curve.points.size() == levels.values.size())
    {
        for(std::size_t i = 0; i < levels.values.size(); ++i)
        {
            const auto single = storage(c.Survey(true),c.domain,c.Levels({levels.values[i]}));
            Check(single.status == curve.status && single.points.size() == 1 &&
                Near(curve.points[i].levelM,levels.values[i]*unitM), "batch preserves original water-level order in metres");
            if(single.points.size() == 1)
                Check(Near(curve.points[i].waterAreaM2,single.points[0].waterAreaM2) &&
                    Near(curve.points[i].volumeM3,single.points[0].volumeM3),
                    "multicell batch agrees with independent single-level public calls");
        }
        Check(Near(curve.points[1].waterAreaM2,27) && Near(curve.points[1].volumeM3,57) &&
            Near(curve.points[4].waterAreaM2,0) && Near(curve.points[4].volumeM3,0) &&
            curve.points[2].volumeM3 == curve.points[3].volumeM3 &&
            curve.points[2].waterAreaM2 == curve.points[3].waterAreaM2,
            "wet and dry multicell hand totals and duplicate levels");
    }
    const auto signedLevels = c.Levels({-0.0,.5/unitM,+0.0,2/unitM,.5/unitM,-0.0});
    const auto repeated = storage(c.Survey(true),c.domain,signedLevels);
    Check(repeated.status == Hydrology::Status::Complete && repeated.points.size() == signedLevels.values.size(),
        "nonadjacent repeated signed-zero levels retain every requested point");
    if(repeated.points.size() == signedLevels.values.size())
        for(std::size_t i = 0; i < signedLevels.values.size(); ++i)
        {
            const auto single = storage(c.Survey(true),c.domain,c.Levels({signedLevels.values[i]}));
            Check(single.points.size() == 1 && repeated.points[i].levelM == signedLevels.values[i]*unitM &&
                std::signbit(repeated.points[i].levelM) == std::signbit(signedLevels.values[i]) &&
                repeated.points[i].waterAreaM2 == single.points[0].waterAreaM2 &&
                repeated.points[i].volumeM3 == single.points[0].volumeM3,
                "duplicate levels preserve original order, zero sign and single-call integral bits");
        }
    // The first included cell is missing, followed by NE-only and SW-only
    // common faces on the next row. Each period owns a different NoData code.
    c.domain.cells = {{false,0,0},{true,2,5},{true,7,11},{true,13,17}};
    c.oldHeights.assign(9,-1/unitM); c.oldHeights[6] = 0;
    c.newHeights.assign(9,0); c.newHeights[5] = std::numeric_limits<double>::quiet_NaN();
    auto before = c.Survey(false), after = c.Survey(true);
    before.grid.noData = 0; after.grid.noData = std::numeric_limits<double>::quiet_NaN();
    const auto partial = compare(before,after,c.domain);
    Check(partial.status == Hydrology::Status::Partial && partial.covered &&
        Near(partial.coverage.boundaryAreaM2,55) && Near(partial.coverage.validAreaM2,24) &&
        Near(partial.coverage.missingAreaM2,31) && Near(partial.coverage.coverageFraction,24.0/55.0) &&
        partial.indices == std::vector<std::uint32_t>{3,7,4,4,7,8},
        "mixed half masks after missing cells retain row/half order and independent period NoData");
    if(partial.covered)
        Check(Near(partial.covered->depositionM3,24) && Near(partial.covered->erosionM3,0) &&
            Near(partial.covered->netM3,24), "mixed half masks retain independent horizontal face weights");
    if(partial.vertexChangeM.size() == 9)
        for(unsigned i = 0; i < 9; ++i)
            Check(i == 3 || i == 4 || i == 7 || i == 8 ? Near(partial.vertexChangeM[i],1) :
                std::isnan(partial.vertexChangeM[i]), "only common half-mask vertices receive metre differences");
    else Check(false, "partial shared-vertex output retains sample count");
    const auto currentOnly = storage(after,c.domain,c.Levels({1/unitM}));
    Check(currentOnly.status == Hydrology::Status::Partial && currentOnly.points.size() == 1 &&
        Near(currentOnly.coverage.validAreaM2,31) && Near(currentOnly.coverage.missingAreaM2,24) &&
        Near(currentOnly.points[0].waterAreaM2,31) && Near(currentOnly.points[0].volumeM3,31),
        "storage half masks use only the current period marker, retaining real zero elevations");
    c.oldHeights.assign(9,0);
    before = c.Survey(false); before.grid.noData = 0;
    const auto noCommon = compare(before,after,c.domain);
    Check(noCommon.status == Hydrology::Status::NoCoverage && !noCommon.covered &&
        noCommon.indices.empty() && noCommon.vertexChangeM.empty() &&
        Near(noCommon.coverage.boundaryAreaM2,55) && Near(noCommon.coverage.missingAreaM2,55),
        "all-missing previous period has no common faces despite valid current faces");
}
void CheckSharedVertices()
{
    Case geographic;
    geographic.columns = geographic.rows = 3;
    CheckSharedVertexCase(geographic,1.0,
        [](const auto& survey,const auto& domain,const auto& levels) { return Hydrology::Storage(survey,domain,levels); },
        [](const auto& before,const auto& after,const auto& domain) { return Hydrology::Compare(before,after,domain); });
    ProjectedCase projected;
    CheckSharedVertexCase(projected,ProjectedFootM,
        [](const auto& survey,const auto& domain,const auto& levels) { return P::Storage(survey,domain,levels); },
        [](const auto& before,const auto& after,const auto& domain) { return P::Compare(before,after,domain); });
}
void CheckProjectedVolumes()
{
    using Hydrology::Status;
    const double q = 1200.0 / 3937.0, faceArea = 4.5 * q * q;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double infinity = std::numeric_limits<double>::infinity();
    const double maximum = std::numeric_limits<double>::max();
    const auto fromGt = [](std::uint32_t columns, std::uint32_t rows, const std::array<double, 6>& gt,
        const std::string& crs = "NAD83_UTM15N_Foot_US", const std::string& unit = "Foot_US")
    {
        return P::FromNorthUpGeoTransform(columns, rows, gt, crs, unit);
    };
    {
        const auto layout = fromGt(5, 3, {{100, 2, 0, 200, 0, -3}});
        const auto other = fromGt(2, 4, {{-10, 4, 0, 30, 0, -8}});
        Check(layout && layout->columns == 5 && layout->rows == 3 &&
            Near(layout->eastingOrigin, 101) && Near(layout->northingOrigin, 192.5) &&
            layout->eastingStep == 2 && layout->northingStep == 3 &&
            other && Near(other->eastingOrigin, -8) && Near(other->northingOrigin, 2),
            "north-up GDAL transforms map different dimensions to southwest sample centres");
        Check(!fromGt(2, 2, {{0, 10 / q, 3 / q, 0, 4 / q, -8 / q}}) &&
            !fromGt(2, 2, {{0, 10, 1e-300, 0, 0, -8}}) &&
            !fromGt(2, 2, {{0, 10, 0, 0, 1e-300, -8}}),
            "GDAL transform rejects rotation and either nonzero skew term");
        Check(!fromGt(2, 2, {{0, 10, 0, 0, 0, -8}}, "NAD83_UTM15N_Foot_US", "Meter") &&
            !fromGt(2, 2, {{0, 10, 0, 0, 0, -8}}, "unknown", "Foot_US") &&
            !fromGt(2, 2, {{0, -10, 0, 0, 0, -8}}) &&
            !fromGt(2, 2, {{0, 10, 0, 0, 0, 8}}) &&
            !fromGt(2, 2, {{nan, 10, 0, 0, 0, -8}}) &&
            !fromGt(2, 2, {{0, 10, 0, 0, 0, -infinity}}) &&
            !fromGt(1, 2, {{0, 10, 0, 0, 0, -8}}) &&
            !fromGt(2, 0, {{0, 10, 0, 0, 0, -8}}) &&
            !fromGt(2, 2, {{1e20, 1, 0, 0, 0, -8}}),
            "GDAL transform rejects unsupported CRS/units, invalid axes, values and collapsed steps");
    }
    for(double origin : {0.0, 1e12})
    {
        const auto layout = fromGt(2, 2, {{origin, 11.5 / q, 0, origin, 0, -8 / q}});
        Check(layout.has_value(), "north-up 11.5 by 8 metre transform is accepted");
        if(!layout) continue;
        ProjectedCase c;
        c.domain.layout = *layout;
        c.domain.cells = {{true, 46, 46}};
        c.newHeights = {0, 0, 0, 0};
        const auto flatResult = P::Storage(c.Survey(true), c.domain, c.Levels({2 / q}));
        Check(flatResult.status == Status::Complete && flatResult.points.size() == 1 &&
            Near(flatResult.coverage.boundaryAreaM2, 92) &&
            Near(flatResult.points[0].waterAreaM2, 92) && Near(flatResult.points[0].volumeM3, 184),
            "projected storage flat two metre depth over two 46 m2 faces");
        c.newHeights = {0, 2 / q, 0, 2 / q};
        const auto slopeResult = P::Storage(c.Survey(true), c.domain, c.Levels({1 / q}));
        Check(slopeResult.status == Status::Complete && slopeResult.points.size() == 1 &&
            Near(slopeResult.points[0].waterAreaM2, 46) && Near(slopeResult.points[0].volumeM3, 23),
            "projected storage west-zero east-two metre slope at one metre stage");
    }
    const auto rejectStorage = [](P::Survey survey, P::Domain domain, Hydrology::Levels levels,
        Status status, const char* label)
    {
        const auto result = P::Storage(survey, domain, levels);
        Check(result.status == status && result.points.empty() && !result.error.empty() &&
            result.coverage.boundaryAreaM2 == 0 && result.coverage.validAreaM2 == 0, label);
    };
    const auto rejectChange = [](P::Survey previous, P::Survey current, P::Domain domain,
        Status status, const char* label)
    {
        const auto result = P::Compare(previous, current, domain);
        Check(result.status == status && !result.covered && result.indices.empty() &&
            result.vertexChangeM.empty() && !result.error.empty() &&
            result.coverage.boundaryAreaM2 == 0 && result.coverage.validAreaM2 == 0, label);
    };
    {
        ProjectedCase c;
        double bed = 0, below = 0, equal = 0, above = 0, step = 0;
        const bool parsed = Number("550", bed) && Number("549", below) && Number("550", equal) &&
            Number("552", above) && Number("3", step);
        Check(parsed && bed == 550 && below == 549 && equal == 550 && above == 552 && step == 3,
            "projected original Foot_US samples, levels and spacing parse correctly");
        c.newHeights.assign(4, bed);
        c.domain.layout.eastingStep = step; c.domain.layout.northingStep = step;
        auto domain = c.domain;
        auto levels = c.Levels({below, equal, above});
        auto survey = c.Survey(true);
        const auto result = P::Storage(survey, domain, levels);
        Check(result.status == Status::Complete && result.points.size() == 3 &&
            Near(result.coverage.boundaryAreaM2, 2 * faceArea) &&
            Near(result.coverage.validAreaM2, 2 * faceArea) &&
            Near(result.coverage.coverageFraction, 1), "projected 2x2 three-foot grid complete coverage");
        if(result.points.size() == 3)
        {
            Check(Near(result.points[0].levelM, 549 * q) && Near(result.points[0].waterAreaM2, 0) &&
                Near(result.points[0].volumeM3, 0) && Near(result.points[1].levelM, 550 * q) &&
                Near(result.points[1].waterAreaM2, 0) && Near(result.points[1].volumeM3, 0) &&
                Near(result.points[2].levelM, 552 * q) && Near(result.points[2].waterAreaM2, 2 * faceArea) &&
                Near(result.points[2].volumeM3, 4 * faceArea * q),
                "projected flat 550 ft bed at 549/550/552 ft has independent SI hand totals");
            std::printf("projected NAD83_UTM15N_Foot_US NAVD88: metre_per_foot=%.17g area_m2=%.17g; storage(level_m,water_area_m2,volume_m3)=",
                q, result.coverage.boundaryAreaM2);
            for(const auto& point : result.points)
                std::printf("(%.17g,%.17g,%.17g)", point.levelM, point.waterAreaM2, point.volumeM3);
            std::printf("\n");
        }
        domain.cells[0].included = false; domain.layout.eastingOrigin = 0;
        domain.boundaryVersion = 99; levels.values.clear(); levels.unit = "m";
        survey.source.version = 99; survey.grid.layout.horizontalUnit = "m";
        Check(result.current.projectId == "test-project" && result.current.sourceId == "projected-bed" &&
            result.current.version == 2 && result.current.horizontalCrs == "NAD83_UTM15N_Foot_US" &&
            result.current.verticalDatum == "NAVD88" && result.current.elevationUnit == "Foot_US" &&
            result.layout.horizontalUnit == "Foot_US" && result.layout.columns == 2 && result.layout.rows == 2 &&
            result.layout.eastingOrigin == 1640416.66667 && result.layout.northingOrigin == 10000000 &&
            result.layout.eastingStep == 3 && result.layout.northingStep == 3 &&
            result.metadata.currentLayout.horizontalCrs == "NAD83_UTM15N_Foot_US" &&
            result.metadata.currentLayout.horizontalUnit == "Foot_US" && !result.metadata.previousLayout &&
            result.metadata.domain.projectId == "test-project" &&
            result.metadata.domain.boundaryId == "projected-boundary" &&
            result.metadata.domain.boundaryVersion == 1 &&
            result.metadata.domain.areaSourceId == "confirmed-horizontal-areas" &&
            result.metadata.domain.areaVersion == 1 && result.metadata.domain.areaUnit == "m2" &&
            result.metadata.domain.cells[0].included &&
            Near(result.metadata.domain.cells[0].southWestM2, faceArea) &&
            result.metadata.domain.layout.eastingOrigin == 1640416.66667 &&
            result.metadata.currentNoData == std::optional<double>{-9999} &&
            result.metadata.waterLevels && result.metadata.waterLevels->projectId == "test-project" &&
            result.metadata.waterLevels->sourceId == "projected-water-levels" &&
            result.metadata.waterLevels->version == 1 && result.metadata.waterLevels->verticalDatum == "NAVD88" &&
            result.metadata.waterLevels->unit == "Foot_US" &&
            result.metadata.waterLevels->values == std::vector<double>{549, 550, 552} &&
            result.metadata.elevationUnit == "m" && result.metadata.areaUnit == "m2" &&
            result.metadata.volumeUnit == "m3" && result.metadata.metresPerFootUS == q &&
            result.metadata.integrationRule == "linear_NW_SE_horizontal_area_positive_part_v1" &&
            result.metadata.coveredAreaOnly,
            "projected result owns original identities, units, layouts, NoData, levels and domain versions");
    }
    {
        ProjectedCase c;
        c.newHeights.assign(4, 552);
        const auto rise = P::Compare(c.Survey(false), c.Survey(true), c.domain);
        c.newHeights.assign(4, 548);
        const auto drop = P::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(rise.status == Status::Complete && rise.covered && drop.status == Status::Complete && drop.covered,
            "projected uniform raising and lowering complete");
        if(rise.covered && drop.covered)
        {
            Check(Near(rise.covered->depositionM3, 4 * faceArea * q) && Near(rise.covered->erosionM3, 0) &&
                Near(rise.covered->netM3, 4 * faceArea * q) && Near(drop.covered->depositionM3, 0) &&
                Near(drop.covered->erosionM3, 4 * faceArea * q) &&
                Near(drop.covered->netM3, -4 * faceArea * q), "projected two-foot rise/drop SI volumes");
            std::printf("projected change: rise(deposition_m3,erosion_m3,net_m3)=(%.17g,%.17g,%.17g); drop=(%.17g,%.17g,%.17g)\n",
                rise.covered->depositionM3, rise.covered->erosionM3, rise.covered->netM3,
                drop.covered->depositionM3, drop.covered->erosionM3, drop.covered->netM3);
        }
        Check(rise.indices == std::vector<std::uint32_t>{0, 2, 3, 0, 3, 1} &&
            rise.vertexChangeM.size() == 4 &&
            std::all_of(rise.vertexChangeM.begin(), rise.vertexChangeM.end(),
                [&](double value) { return Near(value, 2 * q); }) &&
            rise.previous.version == 1 && rise.current.version == 2 &&
            rise.metadata.previousLayout && rise.metadata.previousLayout->horizontalUnit == "Foot_US" &&
            rise.metadata.previousLayout->northingOrigin == 10000000 &&
            rise.metadata.currentLayout.eastingStep == 3 &&
            rise.metadata.previousNoData == std::optional<double>{-9999},
            "projected north-first common topology, metre differences and two-period provenance");
        c.newHeights.assign(4, 552); c.newHeights[1] = -9999; // Only NE is missing.
        const auto partial = P::Storage(c.Survey(true), c.domain, c.Levels({552}));
        const auto common = P::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(partial.status == Status::Partial && partial.points.size() == 1 &&
            Near(partial.coverage.validAreaM2, faceArea) && Near(partial.coverage.missingAreaM2, faceArea) &&
            Near(partial.coverage.coverageFraction, 0.5) &&
            Near(partial.points[0].volumeM3, 0), "projected NE-only NoData leaves exactly the SW face");
        const auto wet = P::Storage(c.Survey(true), c.domain, c.Levels({554}));
        Check(wet.points.size() == 1 && Near(wet.points[0].waterAreaM2, faceArea) &&
            Near(wet.points[0].volumeM3, 2 * faceArea * q) &&
            common.status == Status::Partial && common.covered &&
            Near(common.covered->depositionM3, 2 * faceArea * q) &&
            common.indices == std::vector<std::uint32_t>{0, 2, 3} &&
            common.vertexChangeM.size() == 4 && std::isnan(common.vertexChangeM[1]),
            "projected missing NE is excluded before conversion from storage and change");
        if(wet.points.size() == 1 && common.covered)
            std::printf("projected NE missing: valid_m2=%.17g missing_m2=%.17g fraction=%.17g storage_m3=%.17g deposition_m3=%.17g\n",
                wet.coverage.validAreaM2, wet.coverage.missingAreaM2, wet.coverage.coverageFraction,
                wet.points[0].volumeM3, common.covered->depositionM3);
        c.domain.cells[0] = {true, 2, 7}; c.newHeights.assign(4, 552);
        const auto independent = P::Storage(c.Survey(true), c.domain, c.Levels({554}));
        const auto independentChange = P::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(independent.points.size() == 1 && Near(independent.coverage.boundaryAreaM2, 9) &&
            Near(independent.points[0].waterAreaM2, 9) && Near(independent.points[0].volumeM3, 18 * q) &&
            independentChange.covered && Near(independentChange.covered->depositionM3, 18 * q),
            "projected independent 2/7 m2 face areas are used without deriving area from spacing");
    }
    {
        ProjectedCase c;
        c.oldHeights.assign(4, -3);
        for(double marker : std::array<double, 3>{0, -1, nan})
        {
            c.newHeights.assign(4, -2); c.newHeights[1] = marker;
            auto survey = c.Survey(true); survey.grid.noData = marker;
            const auto storage = P::Storage(survey, c.domain, c.Levels({-1}));
            const auto change = P::Compare(c.Survey(false), survey, c.domain);
            Check(storage.status == Status::Partial && storage.points.size() == 1 &&
                Near(storage.coverage.coverageFraction, 0.5) &&
                Near(storage.points[0].volumeM3, faceArea * q) &&
                GisMath::TerrainGrid::IsMissing(marker, storage.metadata.currentNoData) &&
                change.status == Status::Partial && change.covered &&
                Near(change.covered->depositionM3, faceArea * q) &&
                GisMath::TerrainGrid::IsMissing(marker, change.metadata.currentNoData),
                "projected explicit zero/negative/NaN NoData is matched in original Foot_US values");
        }
        for(double bed : std::array<double, 2>{0, -1})
        {
            c.newHeights.assign(4, bed);
            const auto result = P::Storage(c.Survey(true), c.domain, c.Levels({bed + 1}));
            Check(result.status == Status::Complete && result.points.size() == 1 &&
                Near(result.points[0].volumeM3, 2 * faceArea * q),
                "projected undeclared real zero and negative elevations remain valid");
        }
        const double sentinel = -double(std::numeric_limits<float>::max());
        c.newHeights.assign(4, sentinel);
        auto survey = c.Survey(true);
        const auto real = P::Storage(survey, c.domain, c.Levels({0}));
        Check(real.status == Status::Complete && real.points.size() == 1 &&
            Near(real.points[0].volumeM3, 2 * faceArea * (-sentinel * q)),
            "projected undeclared -FLT_MAX is a finite elevation, never implicit NoData");
        survey.grid.noData = sentinel;
        const auto missing = P::Storage(survey, c.domain, c.Levels({0}));
        Check(missing.status == Status::NoCoverage && missing.points.empty(),
            "projected explicitly declared -FLT_MAX has no storage measurement");
        c.oldHeights.assign(4, 0); c.newHeights = {-2, -9999, 1, 2};
        const auto slope = P::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(slope.status == Status::Partial && slope.covered &&
            Near(slope.covered->depositionM3, faceArea * q * 5 / 9) &&
            Near(slope.covered->erosionM3, faceArea * q * 2 / 9) &&
            Near(slope.covered->netM3, faceArea * q / 3),
            "projected mixed-sign SW face shares the analytic positive-part algorithm");
        c.oldHeights = {0, -9999, 0, 0}; c.newHeights = {0, 0, -9999, 0};
        const auto intersection = P::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(intersection.status == Status::NoCoverage && !intersection.covered &&
            intersection.vertexChangeM.empty() && intersection.indices.empty() &&
            Near(intersection.coverage.missingAreaM2, 2 * faceArea),
            "projected two-period coverage is intersection with no fabricated amount");
        c.domain.cells[0].included = false;
        const auto empty = P::Storage(c.Survey(true), c.domain, c.Levels({0}));
        const auto emptyChange = P::Compare(c.Survey(false), c.Survey(true), c.domain);
        Check(empty.status == Status::EmptyBoundary && empty.points.empty() &&
            emptyChange.status == Status::EmptyBoundary && !emptyChange.covered &&
            emptyChange.indices.empty() && emptyChange.vertexChangeM.empty(),
            "projected empty boundary has no storage or change measurement");
    }
    {
        ProjectedCase c;
        auto survey = c.Survey(true);
        survey.grid.layout.eastingOrigin += 1;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::Incompatible, "projected easting shift rejected");
        rejectChange(c.Survey(false), survey, c.domain, Status::Incompatible, "projected two-period shift rejected");
        survey = c.Survey(true); survey.grid.layout.northingOrigin += 1;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::Incompatible, "projected northing shift rejected");
        survey = c.Survey(true); survey.grid.layout.northingStep = 4;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::Incompatible, "projected resolution mismatch rejected");
        survey = c.Survey(true); survey.source.horizontalCrs = "NAD83_UTM16N_Foot_US";
        rejectStorage(survey, c.domain, c.Levels({552}), Status::Incompatible, "projected other UTM zone rejected");
        survey = c.Survey(true); survey.grid.layout.horizontalCrs = "EPSG:4326";
        rejectStorage(survey, c.domain, c.Levels({552}), Status::Incompatible, "projected grid/source CRS mismatch rejected");
        auto domain = c.domain; domain.layout.horizontalCrs = "EPSG:3857";
        rejectStorage(c.Survey(true), domain, c.Levels({552}), Status::Incompatible, "projected domain CRS mismatch rejected");
        for(const char* unit : {"", "m", "ft"})
        {
            survey = c.Survey(true); survey.grid.layout.horizontalUnit = unit;
            rejectStorage(survey, c.domain, c.Levels({552}), Status::Incompatible, "projected explicit horizontal Foot_US required");
            domain = c.domain; domain.layout.horizontalUnit = unit;
            rejectStorage(c.Survey(true), domain, c.Levels({552}), Status::Incompatible, "projected domain horizontal units checked");
            survey = c.Survey(true); survey.source.elevationUnit = unit;
            rejectStorage(survey, c.domain, c.Levels({552}), Status::Incompatible, "projected explicit elevation Foot_US required");
            auto levels = c.Levels({552}); levels.unit = unit;
            rejectStorage(c.Survey(true), c.domain, levels, Status::Incompatible, "projected explicit water-level Foot_US required");
        }
        survey = c.Survey(true); survey.source.verticalDatum = "NGVD29";
        rejectStorage(survey, c.domain, c.Levels({552}), Status::Incompatible, "projected non-NAVD88 elevations rejected");
        auto levels = c.Levels({552}); levels.verticalDatum = "WGS84_ELLIPSOID_METRE";
        rejectStorage(c.Survey(true), c.domain, levels, Status::Incompatible, "projected water-level datum mismatch rejected");
        levels = c.Levels({552}); levels.projectId = "another-project";
        rejectStorage(c.Survey(true), c.domain, levels, Status::Incompatible, "projected water-level project mismatch rejected");
        levels = c.Levels({552}); levels.version = 0;
        rejectStorage(c.Survey(true), c.domain, levels, Status::InvalidInput, "projected water-level positive version required");
        rejectStorage(c.Survey(true), c.domain, c.Levels({}), Status::InvalidInput, "projected empty levels rejected");
        domain = c.domain; domain.areaUnit = "Foot_US2";
        rejectStorage(c.Survey(true), domain, c.Levels({552}), Status::Incompatible, "projected square-foot area is not m2");
        domain = c.domain; domain.areaVersion = 0;
        rejectStorage(c.Survey(true), domain, c.Levels({552}), Status::InvalidInput, "projected area provenance version required");
        survey = c.Survey(true); survey.source.projectId = "another-project";
        rejectStorage(survey, c.domain, c.Levels({552}), Status::Incompatible, "projected survey project mismatch rejected");
        survey = c.Survey(true); survey.source.sourceId.clear();
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected source identity required");
        survey = c.Survey(true); survey.grid.elevations = nullptr;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected null samples rejected");
        survey = c.Survey(true); survey.grid.elevationCount = 3;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected sample count mismatch rejected");
        survey = c.Survey(true); survey.grid.elevationCount = std::numeric_limits<std::size_t>::max();
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected excessive sample count rejected before reading");
        survey = c.Survey(true); survey.grid.layout.columns = std::numeric_limits<std::uint32_t>::max();
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected dimensions/index overflow rejected");
        survey = c.Survey(true); survey.grid.layout.rows = 1;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected degenerate dimensions rejected");
        survey = c.Survey(true); survey.grid.layout.eastingStep = 0;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected zero horizontal step rejected");
        survey = c.Survey(true); survey.grid.layout.northingStep = -3;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected negative horizontal step rejected");
        survey = c.Survey(true); survey.grid.layout.eastingOrigin = maximum; survey.grid.layout.eastingStep = maximum;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected endpoint overflow rejected");
        domain = c.domain; domain.layout.northingOrigin = nan;
        rejectStorage(c.Survey(true), domain, c.Levels({552}), Status::InvalidInput, "projected invalid domain geometry rejected");
        domain = c.domain; domain.cells.clear();
        rejectStorage(c.Survey(true), domain, c.Levels({552}), Status::InvalidInput, "projected domain mask count checked");
        for(double area : std::array<double, 4>{0, -1, nan, infinity})
        {
            domain = c.domain; domain.cells[0].southWestM2 = area;
            rejectStorage(c.Survey(true), domain, c.Levels({552}), Status::InvalidInput, "projected invalid included face area rejected");
        }
        for(double bad : std::array<double, 3>{nan, infinity, -infinity})
        {
            c.newHeights.assign(4, 550); c.newHeights[2] = bad;
            rejectStorage(c.Survey(true), c.domain, c.Levels({552}), Status::InvalidInput, "projected undeclared nonfinite elevation rejected");
            rejectChange(c.Survey(false), c.Survey(true), c.domain, Status::InvalidInput, "projected invalid change has no amount or mesh");
            rejectStorage(c.Survey(false), c.domain, c.Levels({bad}), Status::InvalidInput, "projected nonfinite water level rejected");
        }
        c.newHeights.assign(4, 550);
        survey = c.Survey(true); survey.grid.noData = infinity;
        rejectStorage(survey, c.domain, c.Levels({552}), Status::InvalidInput, "projected infinite NoData marker rejected");
        auto previous = c.Survey(false), current = c.Survey(true);
        current.source.version = previous.source.version;
        rejectChange(previous, current, c.domain, Status::StaleSource, "projected same-source equal versions rejected");
        current.source.version = 0;
        rejectChange(previous, current, c.domain, Status::InvalidInput, "projected zero source version rejected");
        previous.source.version = 3; current = c.Survey(true);
        rejectChange(previous, current, c.domain, Status::StaleSource, "projected decreasing source version rejected");
        current.source.sourceId = "independent-survey"; current.source.version = 1;
        const auto independent = P::Compare(previous, current, c.domain);
        Check(independent.status == Status::Complete && independent.covered &&
            independent.previous.sourceId == "projected-bed" && independent.previous.version == 3 &&
            independent.current.sourceId == "independent-survey" && independent.current.version == 1,
            "projected independent sources retain caller ordering and both original versions");
        domain = c.domain; domain.cells[0] = {true, maximum, maximum};
        rejectStorage(c.Survey(true), domain, c.Levels({552}), Status::NumericError, "projected coverage overflow clears storage outputs");
        rejectChange(c.Survey(false), c.Survey(true), domain, Status::NumericError, "projected coverage overflow clears change outputs");
        domain = c.domain; domain.cells[0] = {true, 1, 1};
        c.oldHeights.assign(4, -maximum); c.newHeights.assign(4, maximum);
        rejectStorage(c.Survey(false), domain, c.Levels({maximum}), Status::NumericError, "projected SI volume overflow has no storage points");
        rejectChange(c.Survey(false), c.Survey(true), domain, Status::NumericError, "projected SI change overflow has no amount or mesh");
        domain.cells[0] = {true, 0.25, 0.25};
        const auto scaled = P::Compare(c.Survey(false), c.Survey(true), domain);
        Check(scaled.status == Status::Complete && scaled.covered &&
            Near(scaled.covered->depositionM3, maximum * q),
            "projected elevations convert before a raw Foot_US subtraction could overflow");
        Case geographic;
        auto original = geographic.Survey(true);
        original.source.horizontalCrs = "NAD83_UTM15N_Foot_US";
        original.source.verticalDatum = "NAVD88"; original.source.elevationUnit = "m";
        const auto rejected = Hydrology::Storage(original, geographic.domain, geographic.Levels({0}));
        Check(rejected.status == Status::Incompatible && rejected.points.empty(),
            "original geographic Storage still rejects NAD83 UTM/NAVD88/metre source");
    }
}
void BenchmarkCoverage(CheckBenchmark::Values& values, const Hydrology::Coverage& coverage)
{
    values.Require(coverage.boundaryAreaM2 > 0 && coverage.validAreaM2 > 0 &&
        coverage.missingAreaM2 >= 0 && coverage.coverageFraction > 0 && coverage.coverageFraction <= 1 &&
        Near(coverage.validAreaM2+coverage.missingAreaM2,coverage.boundaryAreaM2));
    values.Add(coverage.boundaryAreaM2);
    values.Add(coverage.validAreaM2);
    values.Add(coverage.missingAreaM2);
    values.Add(coverage.coverageFraction);
}
template<class Result>
CheckBenchmark::Values BenchmarkStorageValues(const Result& result, std::size_t count)
{
    CheckBenchmark::Values values;
    values.Require((result.status == Hydrology::Status::Complete || result.status == Hydrology::Status::Partial) &&
        result.error.empty() && result.points.size() == count && result.metadata.waterLevels &&
        result.metadata.waterLevels->values.size() == count);
    values.Add(double(result.status));
    BenchmarkCoverage(values,result.coverage);
    values.Add(double(result.points.size()));
    for(const auto& point : result.points)
    {
        values.Require(point.waterAreaM2 >= 0 && point.waterAreaM2 <= result.coverage.validAreaM2 && point.volumeM3 >= 0);
        values.Add(point.levelM); values.Add(point.waterAreaM2); values.Add(point.volumeM3);
    }
    if(result.metadata.waterLevels)
        for(double level : result.metadata.waterLevels->values) values.Add(level);
    return values;
}
template<class Result>
CheckBenchmark::Values BenchmarkChangeValues(const Result& result, std::size_t vertexCount)
{
    CheckBenchmark::Values values;
    values.Require((result.status == Hydrology::Status::Complete || result.status == Hydrology::Status::Partial) &&
        result.error.empty() && result.covered && result.vertexChangeM.size() == vertexCount &&
        !result.indices.empty() && result.indices.size()%3 == 0);
    values.Add(double(result.status));
    BenchmarkCoverage(values,result.coverage);
    if(result.covered)
    {
        values.Require(result.covered->depositionM3 >= 0 && result.covered->erosionM3 >= 0);
        values.Add(result.covered->depositionM3); values.Add(result.covered->erosionM3); values.Add(result.covered->netM3);
    }
    std::vector<bool> used(vertexCount,false);
    values.Add(double(result.indices.size()));
    for(auto index : result.indices)
    {
        values.Require(index < vertexCount);
        if(index < vertexCount) used[index] = true;
        values.Add(double(index));
    }
    values.Add(double(result.vertexChangeM.size()));
    for(std::size_t i = 0; i < result.vertexChangeM.size(); ++i)
    {
        const double value = result.vertexChangeM[i];
        values.Require(i < used.size() && (used[i] ? std::isfinite(value) : std::isnan(value)));
        values.AddMissing(value);
    }
    return values;
}
bool BenchmarkVolumes(const CheckBenchmark::Options& options, bool storageOnly = false)
{
    Case geographic;
    ProjectedCase projected;
    const auto n = options.size;
    geographic.columns = geographic.rows = n;
    geographic.domain.layout.columns = geographic.domain.layout.rows = n;
    geographic.domain.layout.longitudeStep = geographic.domain.layout.latitudeStep = .0001;
    projected.domain.layout.columns = projected.domain.layout.rows = n;
    geographic.oldHeights.clear(); geographic.newHeights.clear();
    projected.oldHeights.clear(); projected.newHeights.clear();
    geographic.domain.cells.clear();
    for(unsigned row = 0; row < n; ++row) for(unsigned col = 0; col < n; ++col)
    {
        const double before = double((row*17+col*31)%97)*.125 - 6 + row*.002;
        const double after = before + (int((row*7+col*3)%11)-5)*.125;
        const bool oldMissing = (row*7+col*11)%101 == 23;
        const bool newMissing = (row*13+col*5)%103 == 17;
        geographic.oldHeights.push_back(oldMissing ? -9999 : before);
        geographic.newHeights.push_back(newMissing ? -9999 : after);
        projected.oldHeights.push_back(oldMissing ? -9999 : before/ProjectedFootM);
        projected.newHeights.push_back(newMissing ? -9999 : after/ProjectedFootM);
        if(row+1 < n && col+1 < n)
        {
            const bool included = (row+2*col)%17 != 3;
            geographic.domain.cells.push_back({included, included ? 1+(row+col)%5*.125 : 0,
                included ? 1+(row*3+col)%7*.0625 : 0});
        }
    }
    projected.domain.cells = geographic.domain.cells;
    std::vector<double> geoLevelValues, projectedLevelValues;
    for(unsigned i = 0; i < 16; ++i)
    {
        // A reproducible permutation with a duplicate and dry/partly wet levels.
        const double level = -5 + (i == 15 ? 7 : (i*7)%16)*.75;
        geoLevelValues.push_back(level);
        projectedLevelValues.push_back(level/ProjectedFootM);
    }
    const auto geoBefore = geographic.Survey(false), geoAfter = geographic.Survey(true);
    const auto projectedBefore = projected.Survey(false), projectedAfter = projected.Survey(true);
    const auto geoOne = geographic.Levels({.5}), geoMany = geographic.Levels(geoLevelValues);
    const auto projectedOne = projected.Levels({.5/ProjectedFootM}), projectedMany = projected.Levels(projectedLevelValues);
    const auto runProjectedStorage = [&](const char* name, const Hydrology::Levels& levels)
    {
        return CheckBenchmark::Run(name,options.repeats,
            [&]() { return P::Storage(projectedAfter,projected.domain,levels); },
            [&](const auto& result) { return BenchmarkStorageValues(result,levels.values.size()); });
    };
    bool ok = true;
    if(!storageOnly)
        ok = CheckBenchmark::Run("geo_storage1",options.repeats,
            [&]() { return Hydrology::Storage(geoAfter,geographic.domain,geoOne); },
            [](const auto& result) { return BenchmarkStorageValues(result,1); });
    ok = CheckBenchmark::Run("geo_storage16",options.repeats,
        [&]() { return Hydrology::Storage(geoAfter,geographic.domain,geoMany); },
        [](const auto& result) { return BenchmarkStorageValues(result,16); }) && ok;
    if(!storageOnly)
    {
        ok = CheckBenchmark::Run("geo_compare",options.repeats,
            [&]() { return Hydrology::Compare(geoBefore,geoAfter,geographic.domain); },
            [&](const auto& result) { return BenchmarkChangeValues(result,std::size_t(n)*n); }) && ok;
        ok = runProjectedStorage("projected_storage1",projectedOne) && ok;
    }
    ok = runProjectedStorage("projected_storage16",projectedMany) && ok;
    if(storageOnly)
    {
        std::vector<double> unique, dry, wet;
        for(unsigned i = 0; i < 16; ++i)
        {
            unique.push_back((-5+(i*7)%16*.75)/ProjectedFootM);
            dry.push_back((-32-double(i))/ProjectedFootM);
            wet.push_back((32+double(i))/ProjectedFootM);
        }
        ok = runProjectedStorage("projected_unique16",projected.Levels(unique)) && ok;
        ok = runProjectedStorage("projected_dry16",projected.Levels(dry)) && ok;
        ok = runProjectedStorage("projected_wet16",projected.Levels(wet)) && ok;
    }
    else
        ok = CheckBenchmark::Run("projected_compare",options.repeats,
            [&]() { return P::Compare(projectedBefore,projectedAfter,projected.domain); },
            [&](const auto& result) { return BenchmarkChangeValues(result,std::size_t(n)*n); }) && ok;
    return ok;
}
}
int main(int argc, char** argv)
{
    if(argc >= 2 && (std::strcmp(argv[1],"--benchmark") == 0 || std::strcmp(argv[1],"--benchmark-storage") == 0))
    {
        const bool storageOnly = std::strcmp(argv[1],"--benchmark-storage") == 0;
        CheckBenchmark::Options options;
        if(!CheckBenchmark::Parse(argc,argv,options,storageOnly ? "--benchmark-storage" : "--benchmark"))
        {
            std::fprintf(stderr,"Usage: VolumesCheck [--benchmark | --benchmark-storage] [repeats:1..51] [size:3..513]\n");
            return 2;
        }
        return BenchmarkVolumes(options,storageOnly) ? 0 : 1;
    }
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
    CheckProjectedVolumes();
    CheckSharedVertices();
#ifdef HYDROLOGY_RK4_REFERENCE
    CheckRK4Reference();
#endif
    CheckPortableFixture(std::filesystem::u8path(argv[1]));
    std::printf("VolumesCheck: %d failure(s)\n", failures);
    return failures ? 1 : 0;
}
