#include <volt/analysis/crystal_symmetry_utils.h>
#include <volt/analysis/ptm.h>
#include <volt/analysis/ptm_crystal_info_provider.h>
#include <volt/analysis/ptm_structure_analysis.h>
#include <volt/topology/crystal_coordination_topology.h>
#include <volt/matcher/template_matcher.h>
#include <volt/topology/crystal_coordination_topology_init.h>
#include <volt/analysis/nearest_neighbor_finder.h>
#include <volt/analysis/polyhedral_template_matching_log.h>
#include <volt/core/progress.h>

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>
#include <tbb/parallel_reduce.h>
#include <tbb/enumerable_thread_specific.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <limits>
#include <memory>
#include <vector>

namespace Volt{

namespace PtmStructureAnalysisDetail{

// CNA slot of every neighbour of each PTM diamond template (index: template slot, 0-based; value: slot of the CNA
// coordination structure). It comes from the proper rotation that takes the template onto the CNA lattice vectors,
// found from two first neighbours and checked on all sixteen, so the neighbours that PTM matched can be handed to
// DXA in the same canonical order as the CNA ordering produces.
std::vector<std::array<int, 16>> ptmDiamondSlotMaps(int structureType){
    const bool cubic = structureType == StructureType::CUBIC_DIAMOND;
    const ptm::refdata_t* ref = ptm::refdata[cubic ? PTM_MATCH_DCUB : PTM_MATCH_DHEX];
    const int numTemplates = cubic ? 2 : 4;   // ptm_template_dcub[2], ptm_template_dhex[4]
    const CoordinationStructure& coord = CoordinationStructures::getCoordStruct(structureType);
    if(coord.numNeighbors != 16 || ref->num_nbrs != 16){
        throw std::runtime_error("PTM diamond ordering: expected 16 neighbours.");
    }
    using V = std::array<double, 3>;
    auto dot = [](const V& a, const V& b){ return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    auto norm = [&](const V& a){ return std::sqrt(dot(a, a)); };
    auto frame = [&](const V& a, const V& b){
        std::array<V, 3> e;
        const double la = norm(a);
        e[0] = {a[0] / la, a[1] / la, a[2] / la};
        const double p = dot(b, e[0]);
        const V c = {b[0] - p * e[0][0], b[1] - p * e[0][1], b[2] - p * e[0][2]};
        const double lc = norm(c);
        e[1] = {c[0] / lc, c[1] / lc, c[2] / lc};
        e[2] = {e[0][1] * e[1][2] - e[0][2] * e[1][1], e[0][2] * e[1][0] - e[0][0] * e[1][2], e[0][0] * e[1][1] - e[0][1] * e[1][0]};
        return e;
    };
    std::vector<V> C(16);
    double shortest = std::numeric_limits<double>::max();
    for(int j = 0; j < 16; ++j){
        const Vector3& v = coord.latticeVectors[static_cast<std::size_t>(j)];
        C[static_cast<std::size_t>(j)] = {v.x(), v.y(), v.z()};
        shortest = std::min(shortest, norm(C[static_cast<std::size_t>(j)]));
    }
    std::vector<int> inner;
    for(int j = 0; j < 16; ++j){
        V& c = C[static_cast<std::size_t>(j)];
        if(norm(c) < shortest * 1.05) inner.push_back(j);
        c = {c[0] / shortest, c[1] / shortest, c[2] / shortest};
    }

    std::vector<std::array<int, 16>> maps(static_cast<std::size_t>(numTemplates));
    for(int t = 0; t < numTemplates; ++t){
        std::vector<V> T(16);
        for(int k = 0; k < 16; ++k){
            const double* q = ref->points[t][k + 1];
            T[static_cast<std::size_t>(k)] = {q[0], q[1], q[2]};
        }
        const double s = norm(T[0]);
        for(auto& v : T) v = {v[0] / s, v[1] / s, v[2] / s};
        const auto E = frame(T[0], T[1]);
        bool found = false;
        for(int p : inner){
            for(int q : inner){
                if(p == q || found) continue;
                const auto F = frame(C[static_cast<std::size_t>(p)], C[static_cast<std::size_t>(q)]);
                std::array<int, 16> map{};
                std::array<bool, 16> used{};
                bool ok = true;
                for(int k = 0; k < 16 && ok; ++k){
                    V r{0.0, 0.0, 0.0};
                    for(int a = 0; a < 3; ++a){
                        const double c = dot(E[static_cast<std::size_t>(a)], T[static_cast<std::size_t>(k)]);
                        for(int x = 0; x < 3; ++x) r[static_cast<std::size_t>(x)] += c * F[static_cast<std::size_t>(a)][static_cast<std::size_t>(x)];
                    }
                    int hit = -1;
                    for(int j = 0; j < 16; ++j){
                        const V& cj = C[static_cast<std::size_t>(j)];
                        const V d = {r[0] - cj[0], r[1] - cj[1], r[2] - cj[2]};
                        if(!used[static_cast<std::size_t>(j)] && norm(d) < 1e-3){ hit = j; break; }
                    }
                    if(hit < 0){ ok = false; break; }
                    used[static_cast<std::size_t>(hit)] = true;
                    map[static_cast<std::size_t>(k)] = hit;
                }
                if(ok){ maps[static_cast<std::size_t>(t)] = map; found = true; }
            }
        }
        if(!found){
            throw std::runtime_error("PTM diamond ordering: template " + std::to_string(t) + " does not map onto the CNA lattice vectors.");
        }
    }
    return maps;
}


bool setupPTM(StructureContext& context, PTM& ptm, size_t particleCount, bool collectDefGradient,
              int structureCheckFlags, const int* particleTypes){
    ptm.setCalculateDefGradient(collectDefGradient);
    ptm.setRmsdCutoff(std::numeric_limits<double>::infinity());
    ptm.setInputCrystalStructure(context.inputCrystalType);
    ptm.setStructureCheckFlags(structureCheckFlags);
    if(particleTypes){
        ptm.setParticleTypes(particleTypes);
        ptm.setIdentifyOrdering(true);
    }
    return ptm.prepare(context.positions->constDataPoint3(), particleCount, context.simCell);
}

}

void computeMaximumNeighborDistanceFromPTM(StructureAnalysis& analysis){
    StructureContext& context = analysis.context();
    const size_t N = context.atomCount();
    if(N == 0){
        context.maximumNeighborDistance = 0.0;
        return;
    }
    if(context.maximumNeighborDistance > 0.0 &&
       context.neighborCounts &&
       context.neighborOffsets &&
       context.neighborIndices){
        return;
    }

    const auto* positions = context.positions->constDataPoint3();
    const auto& inverseMatrix = context.simCell.inverseMatrix();
    const auto& directMatrix = context.simCell.matrix();
    const int* counts = context.neighborCounts->constDataInt();
    const int* offsets = context.neighborOffsets->constDataInt();
    const int* indices = context.neighborIndices->constDataInt();

    double maxDistance = tbb::parallel_reduce(tbb::blocked_range<size_t>(0, N), 0.0,
        [&](const tbb::blocked_range<size_t>& range, double maxSoFar) -> double {
            for(size_t i = range.begin(); i < range.end(); ++i){
                const int neighborCount = counts[i];
                double localMaxDistance = 0.0;
                const int start = offsets[i];

                for(int j = 0; j < neighborCount; ++j){
                    int neighbor = indices[start + j];

                    Vector3 delta = positions[neighbor] - positions[i];
                    double f[3];
                    for(int d = 0; d < 3; ++d){
                        f[d] = inverseMatrix.prodrow(delta, d);
                        f[d] -= std::round(f[d]);
                    }

                    Vector3 minimumImage;
                    minimumImage = directMatrix.column(0) * f[0];
                    minimumImage += directMatrix.column(1) * f[1];
                    minimumImage += directMatrix.column(2) * f[2];
                    double distance = minimumImage.length();

                    if(distance > localMaxDistance){
                        localMaxDistance = distance;
                    }
                }

                if(localMaxDistance > maxSoFar){
                    maxSoFar = localMaxDistance;
                }
            }

            return maxSoFar;
        },
        [](double a, double b) -> double { return std::max(a, b); }
    );

    context.maximumNeighborDistance = maxDistance;
}

void determineLocalStructuresWithPTM(
    StructureAnalysis& analysis,
    double rmsdCutoff,
    std::shared_ptr<std::vector<PtmLocalAtomState>> atomStates,
    const TemplateMatcher* templates,
    int structureCheckFlags,
    const int* particleTypes,
    PtmRmsdCutoffReport* rmsdCutoffReport
) {
    PolyhedralTemplateMatchingLog log;
    StructureContext& context = analysis.context();
    const size_t N = context.atomCount();
    if(!N){
        return;
    }
    analysis.setCrystalInfoProvider(PtmStructureAnalysisDetail::ptmCrystalInfoProvider());

    PTM ptm;
    const bool collectPerAtomState = static_cast<bool>(atomStates);
    const bool reorderDiamondShells =
        context.inputCrystalType == LATTICE_CUBIC_DIAMOND ||
        context.inputCrystalType == LATTICE_HEX_DIAMOND;

    ProgressSteps steps({
        {"Finding nearest neighbors", 1.0},
        {"Ordering neighbors", 2.0},
        {"Matching templates", 5.0},
        {"Reordering diamond neighbor shells", 2.0, reorderDiamondShells},
        {"Building neighbor lists", 0.5},
    });
    if(!PtmStructureAnalysisDetail::setupPTM(context, ptm, N, collectPerAtomState, structureCheckFlags, particleTypes)){
        throw std::runtime_error("Error trying to initialize PTM.");
    }
    log.dump(ptm);
    steps.next();

    auto* neighborCountsData = context.neighborCounts->dataInt();
    auto* structureTypesData = context.structureTypes->dataInt();
    auto* allowedSymmetryMasksData = context.atomAllowedSymmetryMasks->dataInt64();
    std::fill(neighborCountsData,
              neighborCountsData + context.neighborCounts->size(), 0);
    std::fill(structureTypesData,
              structureTypesData + context.structureTypes->size(), LATTICE_OTHER);
    std::fill(
        allowedSymmetryMasksData,
        allowedSymmetryMasksData + context.atomAllowedSymmetryMasks->size(),
        0
    );
    context.maximumNeighborDistance = 0.0;

    if(atomStates){
        atomStates->assign(N, PtmLocalAtomState{});
    }

    std::vector<uint64_t> cached(N, 0ull);
    std::vector<uint64_t> correspondenceCodes(N, 0ull);
    std::vector<int> localCounts(N, 0);
    PtmDiamondShells diamondShells;
    // Diamond: the 16 neighbours that PTM matched, in CNA canonical order, so that an atom PTM recognises keeps its
    // neighbour shell when the CNA ordering below fails, instead of being set to Other.
    std::vector<std::array<int, 16>> ptmDiamondNeighbors;
    std::vector<unsigned char> ptmDiamondShellValid;
    std::vector<std::array<int, 16>> cubicSlotMaps, hexSlotMaps;
    if(reorderDiamondShells){
        ensureCoordinationStructuresInitialized();
        cubicSlotMaps = PtmStructureAnalysisDetail::ptmDiamondSlotMaps(StructureType::CUBIC_DIAMOND);
        hexSlotMaps = PtmStructureAnalysisDetail::ptmDiamondSlotMaps(StructureType::HEX_DIAMOND);
        ptmDiamondNeighbors.resize(N);
        for(auto& row : ptmDiamondNeighbors){
            row.fill(-1);
        }
        ptmDiamondShellValid.assign(N, 0);
    }

    tbb::enumerable_thread_specific<PTM::Kernel> kernels([&ptm]{ return PTM::Kernel(ptm); });
    static constexpr int kRmsdHistogramBins = 2000;
    static constexpr double kRmsdHistogramBinWidth = 0.001;
    struct RejectedRmsdTally{
        std::size_t count = 0;
        double smallest = std::numeric_limits<double>::infinity();
        std::array<std::size_t, kRmsdHistogramBins + 1> histogram{};
    };
    tbb::enumerable_thread_specific<RejectedRmsdTally> rejectedRmsdTallies;

    ProgressReporter orderingProgress("  Ordering neighbors", N);
    tbb::parallel_for(tbb::blocked_range<size_t>(0, N), [&](const auto& range){
        PTM::Kernel& kernel = kernels.local();
        for(size_t i = range.begin(); i < range.end(); ++i){
            kernel.cacheNeighbors(i, &cached[i]);
        }
        orderingProgress.advance(range.size());
    });
    log.dump(PtmNeighborOrder{ptm, context.inputCrystalType});
    steps.next();

    ProgressReporter matchingProgress("  Matching templates", N);
    tbb::parallel_for(tbb::blocked_range<size_t>(0, N), [&](const auto& range){
        PTM::Kernel& kernel = kernels.local();
        double env[PTM_MAX_INPUT_POINTS][3];

        RejectedRmsdTally& rejectedRmsd = rejectedRmsdTallies.local();

        for(size_t i = range.begin(); i < range.end(); ++i){
            StructureType type = kernel.identifyStructure(i, cached);

            const bool builtinMatched = (type != StructureType::OTHER && kernel.rmsd() <= rmsdCutoff);
            if(type != StructureType::OTHER && !builtinMatched){
                const double rejected = kernel.rmsd();
                ++rejectedRmsd.count;
                rejectedRmsd.smallest = std::min(rejectedRmsd.smallest, rejected);
                const int bin = static_cast<int>(rejected / kRmsdHistogramBinWidth);
                ++rejectedRmsd.histogram[
                    static_cast<std::size_t>(std::clamp(bin, 0, kRmsdHistogramBins))
                ];
            }
            double bestRmsd = builtinMatched ? kernel.rmsd() : std::numeric_limits<double>::infinity();
            
            int definedType = -1;
            TemplateMatch templateMatch;
            if(templates && !templates->empty()){
                const int envNbrs = std::min(ptm.cachedNeighborCount(i), PTM_MAX_INPUT_POINTS - 1);
                env[0][0] = env[0][1] = env[0][2] = 0.0;
                for(int n = 0; n < envNbrs; n++){
                    const Vector3 delta = ptm.cachedNeighborDelta(i, n);
                    env[n + 1][0] = delta.x();
                    env[n + 1][1] = delta.y();
                    env[n + 1][2] = delta.z();
                }

                int candidateType = -1;
                TemplateMatch match = templates->matchBest(env, envNbrs + 1, &candidateType);
                if(match.topologicalMatch && candidateType >= 0 && match.rmsd <= rmsdCutoff && match.rmsd < bestRmsd){
                    definedType = candidateType;
                    templateMatch = match;
                    bestRmsd = match.rmsd; 
                }
            }

            if(definedType > 0){
                structureTypesData[i] = definedType;
                localCounts[i] = 0;
                neighborCountsData[i] = 0;
                correspondenceCodes[i] = 0;

                if(atomStates){
                    auto& atomState = (*atomStates)[i];
                    atomState.orientation = templateMatch.orientation.normalized();
                    atomState.rmsd = templateMatch.rmsd;
                    atomState.deformationGradient = Matrix3::Identity();
                    atomState.interatomicDistance = (templateMatch.scale != 0.0) ? 1.0 / templateMatch.scale : 0.0;
                    atomState.correspondencesCode = 0;
                    atomState.orderingType = static_cast<int>(PTM::OrderingType::ORDERING_NONE);
                    atomState.bestTemplateIndex = 0;
                    atomState.valid = true;
                }

                continue;
            }

            if(!builtinMatched) continue;

            structureTypesData[i] = type;
            allowedSymmetryMasksData[i] = static_cast<std::int64_t>(
                AnalysisSymmetryUtils::fullSymmetryMask(
                    PtmStructureAnalysisDetail::ptmCrystalInfoProvider()->symmetryPermutationCount(type)
                )
            );

            const int neighborCount = kernel.numTemplateNeighbors();
            localCounts[i] = neighborCount;
            neighborCountsData[i] = neighborCount;
            correspondenceCodes[i] = kernel.correspondencesCode();

            if(reorderDiamondShells && neighborCount == 16 &&
               (type == StructureType::CUBIC_DIAMOND || type == StructureType::HEX_DIAMOND)){
                const auto& maps = (type == StructureType::CUBIC_DIAMOND) ? cubicSlotMaps : hexSlotMaps;
                const int t = kernel.bestTemplateIndex();
                const ptm_atomicenv_t& matched = kernel.environment();
                if(t >= 0 && t < static_cast<int>(maps.size()) && matched.num == 17){
                    auto& row = ptmDiamondNeighbors[i];
                    for(int k = 0; k < 16; ++k){
                        row[static_cast<std::size_t>(maps[static_cast<std::size_t>(t)][static_cast<std::size_t>(k)])] =
                            static_cast<int>(matched.atom_indices[k + 1]);
                    }
                    ptmDiamondShellValid[i] = 1;
                }
            }

            if(atomStates){
                auto& atomState = (*atomStates)[i];
                atomState.orientation = kernel.orientation().normalized();
                atomState.rmsd = kernel.rmsd();
                atomState.deformationGradient = kernel.deformationGradient();
                atomState.interatomicDistance = kernel.interatomicDistance();
                atomState.correspondencesCode = kernel.correspondencesCode();
                atomState.orderingType = static_cast<int>(kernel.orderingType());
                atomState.bestTemplateIndex = kernel.bestTemplateIndex();
                atomState.valid = true;
            }
        }
        matchingProgress.advance(range.size());
    });
    steps.next();

    PtmRmsdCutoffReport discarded;
    discarded.atoms = N;
    discarded.rmsdCutoff = rmsdCutoff;
    {
        RejectedRmsdTally rejected;
        for(const auto& local : rejectedRmsdTallies){
            rejected.count += local.count;
            rejected.smallest = std::min(rejected.smallest, local.smallest);
            for(std::size_t bin = 0; bin < rejected.histogram.size(); ++bin){
                rejected.histogram[bin] += local.histogram[bin];
            }
        }

        if(rejected.count > 0){
            const std::size_t medianRank = rejected.count / 2;
            std::size_t seen = 0;
            std::size_t medianBin = 0;
            for(std::size_t bin = 0; bin < rejected.histogram.size(); ++bin){
                seen += rejected.histogram[bin];
                if(seen > medianRank){
                    medianBin = bin;
                    break;
                }
            }
            discarded.rejectedAtoms = rejected.count;
            discarded.medianRejectedRmsd = (static_cast<double>(medianBin) + 0.5) * kRmsdHistogramBinWidth;
            discarded.smallestRejectedRmsd = rejected.smallest;
        }
    }
    log.dump(discarded);
    if(rmsdCutoffReport){
        *rmsdCutoffReport = discarded;
    }

    if(reorderDiamondShells){
        ProgressReporter diamondProgress("  Reordering diamond neighbor shells", N);
        ProgressSteps diamondSteps({
            {"Indexing the atoms for the CNA ordering", 1.0},
            {"Reordering diamond neighbor shells", 2.0},
        });
        ensureCoordinationStructuresInitialized();
        diamondShells.neighbors.resize(N);
        diamondShells.valid.assign(N, 0);
        for(auto& row : diamondShells.neighbors){
            row.fill(-1);
        }

        auto cnaOrderedStructureTypes = std::make_shared<ParticleProperty>(N, DataType::Int, 1, 0, true);
        CoordinationStructures diamondCoordinationStructures(
            cnaOrderedStructureTypes.get(),
            context.inputCrystalType,
            true,
            context.simCell
        );
        NearestNeighborFinder diamondOrderingFinder(MAX_NEIGHBORS);
        if(!diamondOrderingFinder.prepare(context.positions, context.simCell)){
            throw std::runtime_error("Error trying to prepare PTM diamond ordering finder.");
        }
        diamondSteps.next();

        tbb::parallel_for(tbb::blocked_range<size_t>(0, N), [&](const auto& range){
            for(size_t i = range.begin(); i < range.end(); ++i){
                const int structureType = structureTypesData[i];
                if(
                    structureType != StructureType::CUBIC_DIAMOND &&
                    structureType != StructureType::HEX_DIAMOND
                ){
                    continue;
                }
                if(localCounts[i] != 16){
                    continue;
                }

                int cnaOrderedCount = 0;
                std::array<int, MAX_NEIGHBORS> cnaOrdered;
                cnaOrdered.fill(-1);
                if(diamondCoordinationStructures.determineLocalStructure(
                    diamondOrderingFinder,
                    static_cast<int>(i),
                    &cnaOrderedCount,
                    cnaOrdered.data()
                ) > 0.0){
                    const int cnaOrderedType = cnaOrderedStructureTypes->getInt(i);
                    if(
                        cnaOrderedCount == 16 &&
                        (cnaOrderedType == StructureType::CUBIC_DIAMOND || cnaOrderedType == StructureType::HEX_DIAMOND)
                    ){
                        if(cnaOrderedType != structureType){
                            structureTypesData[i] = cnaOrderedType;
                        }
                        diamondShells.neighbors[i] = cnaOrdered;
                        diamondShells.valid[i] = 1;
                        continue;
                    }
                }
                // The CNA ordering failed (a distorted environment that PTM still matches): use the PTM order.
                if(ptmDiamondShellValid[i]){
                    std::copy(ptmDiamondNeighbors[i].begin(), ptmDiamondNeighbors[i].end(), diamondShells.neighbors[i].begin());
                    diamondShells.valid[i] = 1;
                }
            }
            diamondProgress.advance(range.size());
        });

        for(size_t i = 0; i < N; ++i){
            const int structureType = structureTypesData[i];
            if(
                structureType != StructureType::CUBIC_DIAMOND &&
                structureType != StructureType::HEX_DIAMOND
            ){
                continue;
            }

            if(diamondShells.valid[i]){
                ++diamondShells.keptAtoms;
                continue;
            }

            ++diamondShells.demotedAtoms;
            structureTypesData[i] = LATTICE_OTHER;
            neighborCountsData[i] = 0;
            localCounts[i] = 0;
        }
        log.dump(diamondShells);
    }
    steps.next();

    ProgressReporter neighborListProgress("  Building neighbor lists", N);
    auto* offsets = context.neighborOffsets->dataInt();
    offsets[0] = 0;
    for(size_t i = 0; i < N; ++i){
        offsets[i + 1] = offsets[i] + localCounts[i];
    }

    const size_t totalNeighbors = static_cast<size_t>(offsets[N]);
    context.neighborIndices = std::make_shared<ParticleProperty>(totalNeighbors, DataType::Int, 1, 0, false);
    auto* indices = context.neighborIndices->dataInt();
    const auto* positions = context.positions->constDataPoint3();
    const SimulationCell& simCell = context.simCell;

    context.maximumNeighborDistance = tbb::parallel_reduce(
        tbb::blocked_range<size_t>(0, N),
        0.0,
        [&](const tbb::blocked_range<size_t>& range, double maxSoFar) -> double {
            std::array<int8_t, PTM_MAX_INPUT_POINTS> correspondences{};
            std::array<int, MAX_NEIGHBORS> resolvedNeighbors{};

            for(size_t i = range.begin(); i < range.end(); ++i){
                const int count = localCounts[i];
                if(count == 0){
                    continue;
                }

                const int start = offsets[i];
                const int structureType = structureTypesData[i];
                double localMaxDistance = 0.0;

                if(
                    (structureType == StructureType::CUBIC_DIAMOND || structureType == StructureType::HEX_DIAMOND) &&
                    count == 16 &&
                    diamondShells.valid.size() == N &&
                    diamondShells.valid[i]
                ){
                    for(int s = 0; s < count; ++s){
                        const int neighborIndex = diamondShells.neighbors[i][static_cast<std::size_t>(s)];
                        indices[start + s] = neighborIndex;
                        if(neighborIndex >= 0){
                            const double distance = simCell.wrapVector(
                                positions[static_cast<size_t>(neighborIndex)] - positions[i]
                            ).length();
                            if(distance > localMaxDistance){
                                localMaxDistance = distance;
                            }
                        }
                    }
                }else{
                    resolvedNeighbors.fill(-1);
                    bool assignedAllCanonicalSlots = true;
                    std::array<unsigned char, MAX_NEIGHBORS> slotAssigned{};
                    slotAssigned.fill(0);

                    int decodedTemplateIndex = 0;
                    ptm_decode_correspondences(
                        PTM::toPtmStructureType(static_cast<StructureType>(structureType)),
                        correspondenceCodes[i],
                        correspondences.data(),
                        &decodedTemplateIndex
                    );

                    for(int templateSlot = 0; templateSlot < count; ++templateSlot){
                        const int canonicalSlot = PtmStructureAnalysisDetail::ptmTemplateToCanonicalNeighborSlot(
                            structureType,
                            templateSlot
                        );
                        const int mappedIndex = correspondences[static_cast<std::size_t>(templateSlot + 1)] - 1;
                        const int neighborIndex = ptm.cachedNeighborIndex(i, mappedIndex);
                        if(canonicalSlot < 0 ||
                           canonicalSlot >= count ||
                           slotAssigned[static_cast<std::size_t>(canonicalSlot)] ||
                           neighborIndex < 0){
                            assignedAllCanonicalSlots = false;
                            break;
                        }
                        resolvedNeighbors[static_cast<std::size_t>(canonicalSlot)] = neighborIndex;
                        slotAssigned[static_cast<std::size_t>(canonicalSlot)] = 1;
                    }

                    if(!assignedAllCanonicalSlots){
                        for(int s = 0; s < count; ++s){
                            const int mappedIndex = correspondences[static_cast<std::size_t>(s + 1)] - 1;
                            resolvedNeighbors[static_cast<std::size_t>(s)] = ptm.cachedNeighborIndex(i, mappedIndex);
                        }
                    }

                    for(int s = 0; s < count; ++s){
                        const int neighborIndex = resolvedNeighbors[static_cast<std::size_t>(s)];
                        indices[start + s] = neighborIndex;
                        if(neighborIndex >= 0){
                            const double distance = simCell.wrapVector(
                                positions[static_cast<size_t>(neighborIndex)] - positions[i]
                            ).length();
                            if(distance > localMaxDistance){
                                localMaxDistance = distance;
                            }
                        }
                    }
                }

                if(localMaxDistance > maxSoFar){
                    maxSoFar = localMaxDistance;
                }
            }

            neighborListProgress.advance(range.size());
            return maxSoFar;
        },
        [](double left, double right) -> double {
            return std::max(left, right);
        }
    );
    log.dump(context);
}

}
