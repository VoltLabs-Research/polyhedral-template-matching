#pragma once

#include <volt/structures/crystal_structure_types.h>
#include <volt/analysis/nearest_neighbor_finder.h> 
#include <volt/core/simulation_cell.h>
#include <volt/math/matrix3.h>
#include <volt/math/quaternion.h>
#include <ptm_functions.h>

#include <vector>
#include <algorithm>
#include <cstdint>
#include <utility>

extern "C" {
    typedef struct ptm_local_handle* ptm_local_handle_t;
}

namespace Volt{

class PTM : public NearestNeighborFinder{
public:
    enum class OrderingType{
        ORDERING_NONE = 0,
        ORDERING_PURE = 1,
        ORDERING_L10 = 2,
        ORDERING_L12_A = 3,
        ORDERING_L12_B = 4,
        ORDERING_B2 = 5,
        ORDERING_ZINCBLENDE_WURTZITE = 6,
        ORDERING_BORON_NITRIDE = 7,
        NUM_ORDERING_TYPES
    };

    static const char* orderingTypeName(OrderingType ordering){
        switch(ordering){
            case OrderingType::ORDERING_NONE:
                return "NONE";
            case OrderingType::ORDERING_PURE:
                return "PURE";
            case OrderingType::ORDERING_L10:
                return "L10";
            case OrderingType::ORDERING_L12_A:
                return "L12_A";
            case OrderingType::ORDERING_L12_B:
                return "L12_B";
            case OrderingType::ORDERING_B2:
                return "B2";
            case OrderingType::ORDERING_ZINCBLENDE_WURTZITE:
                return "ZINCBLENDE_WURTZITE";
            case OrderingType::ORDERING_BORON_NITRIDE:
                return "BORON_NITRIDE";
            case OrderingType::NUM_ORDERING_TYPES:
                break;
        }
        return "UNKNOWN";
    }

    static const char* orderingTypeName(int ordering){
        return (0 <= ordering && ordering < static_cast<int>(OrderingType::NUM_ORDERING_TYPES))
            ? orderingTypeName(static_cast<OrderingType>(ordering))
            : "UNKNOWN";
    }

    static constexpr int MAX_INPUT_NEIGHBORS = 18;
    static constexpr int MAX_OUTPUT_NEIGHBORS = 18;

    static StructureType ptmToStructureType(int type);
    static int toPtmStructureType(StructureType type);
    static int supportedPtmCheckFlags();

    PTM();

    void setRmsdCutoff(double cutoff){
        _rmsdCutoff = cutoff;
    }

    void setInputCrystalStructure(LatticeStructureType structureType){
        _inputCrystalStructure = structureType;
    }

    // Templates searched when --ptm_structures is empty: only the input crystal and the
    // structure its planar defects are made of (stacking faults and twins of FCC are HCP and
    // the reverse; the same for cubic and hexagonal diamond), as in OVITO's DXA.
    // Every other template turns distorted crystal atoms (thermal noise, dislocation cores)
    // into one-atom clusters of a foreign lattice whose transitions break the Burgers
    // circuits: a heated BCC Fe loop came out in 9-24 segments with the old one-shell
    // default (SC|FCC|HCP|ICO|BCC) and in 1 segment with BCC alone.
    static int defaultCheckFlagsForLattice(LatticeStructureType inputStructure){
        switch(inputStructure){
            case LATTICE_SC:
                return PTM_CHECK_SC;
            case LATTICE_FCC:
            case LATTICE_HCP:
                return PTM_CHECK_FCC | PTM_CHECK_HCP;
            case LATTICE_BCC:
                return PTM_CHECK_BCC;
            case LATTICE_CUBIC_DIAMOND:
            case LATTICE_HEX_DIAMOND:
                return PTM_CHECK_DCUB | PTM_CHECK_DHEX;
            default:
                break;
        }
        return PTM_CHECK_ALL;
    }

    void setStructureCheckFlags(int flags){
        _structureCheckFlags = flags;
    }

    int ptmCheckFlags() const{
        return _structureCheckFlags != 0
            ? _structureCheckFlags
            : defaultCheckFlagsForLattice(_inputCrystalStructure);
    }

    double rmsdCutoff() const{
        return _rmsdCutoff;
    }

    static constexpr bool isCubicLike(StructureType structureType){
        return structureType == StructureType::SC ||
            structureType == StructureType::FCC ||
            structureType == StructureType::BCC ||
            structureType == StructureType::CUBIC_DIAMOND;
    }

    static constexpr bool isHexagonalLike(StructureType structureType){
        return structureType == StructureType::HCP ||
            structureType == StructureType::HEX_DIAMOND;
    }

    static const double (*getTemplate(StructureType structureType, int templateIndex))[3]{
		if(structureType == StructureType::OTHER){
			return nullptr;
		}

		int ptmType = toPtmStructureType(structureType);
		const ptm::refdata_t* ref = ptm::refdata[ptmType];
		return ref->points[templateIndex];
	}

    static double calculateInterfacialDisorientation(
        StructureType structureTypeA,
        StructureType structureTypeB,
        const Quaternion& qa,
        const Quaternion& qb,
        Quaternion &output
    ){
        double disorientation = std::numeric_limits<double>::infinity();
        double orientA[4] = { qa.w(), qa.x(), qa.y(), qa.z() };
        double orientB[4] = { qb.w(), qb.x(), qb.y(), qb.z() };

        if(structureTypeA == StructureType::FCC || structureTypeA == StructureType::CUBIC_DIAMOND){
            disorientation = static_cast<double>(ptm::quat_disorientation_hexagonal_to_cubic(orientA, orientB));
        }else{
            disorientation = static_cast<double>(ptm::quat_disorientation_cubic_to_hexagonal(orientA, orientB));
        }

        output.w() = orientB[0];
        output.x() = orientB[1];
        output.y() = orientB[2];
        output.z() = orientB[3];
        return disorientation * (180 / PI);
    }

    template <typename QuaternionType1, typename QuaternionType2>
    static double calculateDisorientation(
        StructureType structureTypeA, 
        StructureType structureTypeB, 
        const QuaternionType1 &qa, 
        const QuaternionType2& qb
    ){
        double disorientation = std::numeric_limits<double>::max();
        if(structureTypeA != structureTypeB){
            return disorientation;
        }

        double orientA[4] = { qa.w(), qa.x(), qa.y(), qa.z() };
        double orientB[4] = { qb.w(), qb.x(), qb.y(), qb.z() };

        if(isCubicLike(structureTypeA)){
            disorientation = static_cast<double>(ptm::quat_disorientation_cubic(orientA, orientB));
        }else if(isHexagonalLike(structureTypeA)){
            disorientation = static_cast<double>(ptm::quat_disorientation_hcp_conventional(orientA, orientB));
        }else{
            return disorientation;
        }

        return disorientation * double(180 / PI);
    }

    void setCalculateDefGradient(bool calculateDefGradient){
        _calculateDefGradient = calculateDefGradient;
    }

    bool calculateDefGradient() const{
        return _calculateDefGradient;
    }

    void setIdentifyOrdering(bool identifyOrdering){
        _identifyOrdering = identifyOrdering;
    }

    void setParticleTypes(const int* particleTypes){
        _particleTypes = particleTypes;
    }

    bool prepare(const Point3* positions, size_t particle_count, const SimulationCell& cell);

    int cachedNeighborCount(size_t particleIndex) const{
        return particleIndex < _cachedNeighborCounts.size()
            ? static_cast<int>(_cachedNeighborCounts[particleIndex])
            : 0;
    }

    int cachedNeighborIndex(size_t particleIndex, int neighborIndex) const{
        if(particleIndex >= _cachedNeighborCounts.size() || neighborIndex < 0){
            return -1;
        }
        const int count = static_cast<int>(_cachedNeighborCounts[particleIndex]);
        if(neighborIndex >= count){
            return -1;
        }
        return _cachedNeighborIndices[
            particleIndex * static_cast<size_t>(MAX_INPUT_NEIGHBORS) + static_cast<size_t>(neighborIndex)
        ];
    }

    Vector3 cachedNeighborDelta(size_t particleIndex, int neighborIndex) const{
        const int neighborAtomIndex = cachedNeighborIndex(particleIndex, neighborIndex);
        if(neighborAtomIndex < 0 || !_sourcePositions || particleIndex >= _particleCount){
            return Vector3::Zero();
        }
        return simCell.wrapVector(
            _sourcePositions[static_cast<size_t>(neighborAtomIndex)] - _sourcePositions[particleIndex]
        );
    }

    size_t particleCount() const{
        return _particleCount;
    }

    class Kernel{
    public:
        Kernel(const PTM& algorithm);
        ~Kernel();

        Kernel(const Kernel&) = delete;
        Kernel& operator=(const Kernel&) = delete;

        Kernel(Kernel&& other) noexcept;
        Kernel& operator=(Kernel&&) = delete;

        StructureType identifyStructure(size_t particleIndex, const std::vector<uint64_t>& cachedNeighbors, Quaternion* qtarget = nullptr);
        int cacheNeighbors(size_t particleIndex, uint64_t* res);

        StructureType structureType() const{
            return _structureType;
        }

        double rmsd() const{
            return _rmsd;
        }

        const Matrix3& deformationGradient() const{
            return _F;
        }

        uint64_t correspondencesCode() const { return _corrCode; }

        double interatomicDistance() const{
            return _interatomicDistance;
        }

        OrderingType orderingType() const{
            return static_cast<OrderingType>(_orderingType);
        }

        Quaternion orientation() const;
        int bestTemplateIndex() const{
            return _bestTemplateIndex;
        }

        // Neighbourhood of the last matched atom in template order (atom_indices[1..num-1]).
        const ptm_atomicenv_t& environment() const{
            return _env;
        }

        int numTemplateNeighbors() const;
        int getNearestNeighborIndex(int index) const;
        int getTemplateNeighborIndex(int index) const;

    private:
        const PTM& _algorithm;
        ptm_local_handle_t _handle;
        size_t _particleIndex = 0;
        double _rmsd;
        uint64_t _corrCode = 0;
        double _scale;
        double _interatomicDistance;
        double _quaternion[4];
        Matrix3 _F;
        StructureType _structureType;
        int32_t _orderingType;
        int _bestTemplateIndex;
        const double (*_bestTemplate)[3];
        ptm_atomicenv_t _env;
    };

private:
    friend class Kernel;

    // What ptm_index() hands getNeighbors() for one atom.
    struct ptmnbrdata_t{
        const PTM* neighFinder;
        const int* particleTypes;
        const std::vector<uint64_t>* cachedNeighbors;
    };

    // The atom's neighbors in the order PTM cached them, as ptm_index() asks for them.
    static int getNeighbors(void* vdata, size_t, size_t atomIndex, int numRequested, ptm_atomicenv_t* env);

    size_t _particleCount = 0;
    const int* _particleTypes = nullptr;
    const Point3* _sourcePositions = nullptr;
    LatticeStructureType _inputCrystalStructure = LATTICE_OTHER;
    int _structureCheckFlags = 0;
    std::vector<std::uint8_t> _cachedNeighborCounts;
    std::vector<int> _cachedNeighborIndices;

    bool _identifyOrdering = false;
    bool _calculateDefGradient = false;
    double _rmsdCutoff = 0.1;
};

}
