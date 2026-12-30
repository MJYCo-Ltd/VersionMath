#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <future>
#include <limits>
#include <memory>
#include <thread>
#include <new>
#include <stdexcept>
#include <system_error>
#include <utility>
#include <sofa.h>
#include <VersionMathCommon.h>
#include <Math/VecMat.h>
#include <Math/MathCommonAlgorithm.h>
#include <Satellite/CoorSys.h>
#include <Satellite/SGP4.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include "../Inc/OrbitSampling.h"
#include "../../Satellite/Inc/EarthRotation.h"
#include "../Inc/SatelliteToolKitCommon.h"

namespace {
// One parallel invocation at a time; concurrent or nested callers remain serial.
std::atomic_flag pdopParallel = ATOMIC_FLAG_INIT;
struct ParallelLease {
    bool held = false;
    ~ParallelLease() { if (held) pdopParallel.clear(); }
};
unsigned int WorkerCount(size_t samples, size_t satellites)
{
    if (samples < 32 || satellites < 2 || samples <= 1023/satellites)
        return 1;
    unsigned int count = (std::min)(4u,(std::max)(1u,std::thread::hardware_concurrency()));
#ifdef _MSC_VER
    char* environment = nullptr;
    size_t environmentSize = 0;
    _dupenv_s(&environment,&environmentSize,"VERSIONMATH_THREADS");
    const std::unique_ptr<char,decltype(&std::free)> settingOwner(environment,&std::free);
    const char* setting = settingOwner.get();
#else
    const char* setting = std::getenv("VERSIONMATH_THREADS");
#endif
    if (setting && *setting) {
        char* end = nullptr;
        const unsigned long parsed = std::strtoul(setting,&end,10);
        if (end != setting && *end == '\0' && parsed > 0 && parsed <= 8)
            count = static_cast<unsigned int>(parsed);
    }
    return static_cast<unsigned int>((std::min)(samples,static_cast<size_t>(count)));
}

template<class Block>
bool RunPDOPTimeBlocks(size_t samples, size_t satellites, const Block& block,
                       std::vector<Satellite::CKepler> twoBody)
{
    // Tasks finish before this function returns and before the caller's state dies.
    ParallelLease lease;
    unsigned int workers = WorkerCount(samples,satellites);
    if (workers > 1) {
        lease.held = !pdopParallel.test_and_set();
        if (!lease.held)
            workers = 1;
    }
    if (workers == 1)
        return block(0,samples,std::move(twoBody));
    std::vector<std::future<bool>> tasks;
    tasks.reserve(workers);
    for (unsigned int worker=0; worker<workers; ++worker) {
        const size_t first = samples/workers*worker +
                             (std::min)(samples%workers,static_cast<size_t>(worker));
        const size_t last = first + samples/workers + (worker < samples%workers);
        if (worker+1 == workers)
            tasks.emplace_back(std::async(std::launch::async | std::launch::deferred,
                                         block,first,last,std::move(twoBody)));
        else
            tasks.emplace_back(std::async(std::launch::async | std::launch::deferred,
                                         block,first,last,twoBody));
    }
    bool success = true;
    for (auto& task : tasks)
        if (!task.get())
            success = false;
    return success;
}
}

std::vector<double> CalPDOP(const std::vector<Satellite_Element>& satellites,
                            const BJTime& start, const BJTime& end,
                            double deltaTime, const Pos& position)
{
    using namespace SatelliteToolKitDetail;
    const double milliseconds = deltaTime*1000.0;
    if (satellites.empty() || !std::isfinite(milliseconds) || milliseconds <= 0.0 ||
        milliseconds > (std::numeric_limits<unsigned int>::max)())
        return {};
    const unsigned int stepMs = static_cast<unsigned int>(std::llround(milliseconds));
    MillisecondGrid grid;
    if (!PrepareGrid(start,end,stepMs,grid))
        return {};
    StationFrame station;
    if (!PrepareStation({position.dX*DD2R,position.dY*DD2R,position.dZ},station))
        return {};

    try {
        std::vector<std::unique_ptr<Satellite::CSGP4>> tle(satellites.size());
        bool needsTeme = false, needsJ2000 = false;
        size_t twoBodyCount = 0;
        for (size_t j=0; j<satellites.size(); ++j) {
            const Satellite_Element& one = satellites[j];
            if (one.elemType == SAT_TLE) {
                tle[j].reset(new Satellite::CSGP4(one.stTLE.sLine1,one.stTLE.sLine2));
                if (!*tle[j])
                    return {};
                needsTeme = true;
            } else if (one.elemType == SAT_TWOBODY) {
                needsJ2000 = true;
                ++twoBodyCount;
            } else {
                return {};
            }
        }
        std::vector<double> result;
        if (grid.count > result.max_size())
            return {};
        result.resize(grid.count);
        std::vector<Satellite::CKepler> twoBody;
        twoBody.reserve(twoBodyCount);
        std::vector<double> beginSeconds(satellites.size());
        for (size_t j=0; j<satellites.size(); ++j)
            if (!tle[j] && !PrepareTwoBody(satellites[j].stKepler,grid.startMjd,
                                           beginSeconds[j],twoBody))
                return {};
        auto block = [&](size_t first, size_t last,
                         std::vector<Satellite::CKepler> twoBody) -> bool {
            // Copies own mutable output and quaternion state for this block.
            Math::CMatrix normal(4,4);
            Math::CVector teme, direction(3), permutation(4), rightHandSide(4);
            for (size_t index=first; index<last; ++index) {
                const auto time = grid.Sample(index);
                const double mjd = time.mjd;
                const double elapsed = time.elapsed;
                double temeMatrix[3][3], j2000Matrix[3][3];
                SatelliteDetail::EarthRotations(mjd,needsTeme ? temeMatrix : nullptr,
                                               needsJ2000 ? j2000Matrix : nullptr);
                double accumulated[16]{};
                size_t visible = 0;
                size_t twoBodyIndex = 0;
                for (size_t j=0; j<satellites.size(); ++j) {
                    const Math::CVector* state;
                    double (*rotation)[3];
                    if (tle[j]) {
                        teme = tle[j]->CalPV(mjd);
                        state = &teme;
                        rotation = temeMatrix;
                    } else {
                        state = &twoBody[twoBodyIndex++].CalPV(beginSeconds[j]+elapsed);
                        rotation = j2000Matrix;
                    }
                    if (!FiniteState(*state))
                        return false;
                    double inertial[] = {(*state)(0),(*state)(1),(*state)(2)}, fixed[3];
                    iauRxp(rotation,inertial,fixed);
                    const Pos ecf{fixed[0],fixed[1],fixed[2]};
                    if (!FinitePosition(ecf)) return false;
                    Pos offset;
                    const double elevation = StationElevation(station,ecf,&offset);
                    if (!std::isfinite(elevation))
                        return false;
                    if (elevation > 5*DD2R) {
                        direction.Set(offset.dX,offset.dY,offset.dZ);
                        direction.Normalize();
                        const double row[] = {direction(0),direction(1),direction(2),-1.0};
                        for (int a=0; a<4; ++a)
                            for (int b=a; b<4; ++b)
                                accumulated[a*4+b] += row[a]*row[b];
                        ++visible;
                    }
                }
                if (visible) {
                    for (int a=0; a<4; ++a)
                        for (int b=a; b<4; ++b)
                            normal(b,a) = normal(a,b) = accumulated[a*4+b];
                    if (!Math::LU_Decomp(normal,permutation))
                        return false;
                    double diagonal[3];
                    for (int column=0; column<3; ++column) {
                        rightHandSide = 0.0;
                        rightHandSide(column) = 1.0;
                        Math::LU_BackSub(normal,permutation,rightHandSide);
                        diagonal[column] = rightHandSide(column);
                    }
                    // Preserve singular/negative trace behavior of the public API.
                    result[index] = std::sqrt(diagonal[0]+diagonal[1]+diagonal[2]);
                } else {
                    result[index] = 0.0;
                }
            }
            return true;
        };
        if (!RunPDOPTimeBlocks(grid.count,satellites.size(),block,std::move(twoBody)))
            return {};
        return result;
    } catch (const std::bad_alloc&) {
        // std::async futures join during unwinding; no partial output is published.
        return {};
    } catch (const std::length_error&) {
        return {};
    } catch (const std::system_error&) {
        return {};
    }
}
