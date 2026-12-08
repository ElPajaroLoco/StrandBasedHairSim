#pragma once

#include <vector>
#include <cmath>
#include <cstdint>
#include <cstddef>

struct CellCoord {
    int x, y, z;
};

struct ParticleRef {
    int strandIdx; // Índice del mechón
    int localIdx;  // Índice de la partícula dentro del mechón
};

class GlobalSpatialHash {
public:
    // Se inicializa una sola vez pasando todos los mechones
    void init(const std::vector<t_mechon>& mechones, float cellSize);

    // Paso 11a: Mete las partículas de todos los mechones en la misma tabla
    void build(const std::vector<t_mechon>& mechones, bool ignorarVirtuales = true);

    // Paso 11b: Busca vecinos globales para la partícula (mechonIdx, localIdx)
    void queryNeighbors(const std::vector<t_mechon>& mechones,
                        int mechonIdx,
                        int localIdx,
                        float radius,
                        std::vector<int>& outGlobalNeighbors,
                        bool ignorarVirtuales = true) const;

    // Helpers para convertir entre índice global y (mechón, partícula)
    inline int toGlobalIndex(int mechonIdx, int localIdx) const {
        return strandOffsets_[mechonIdx] + localIdx;
    }

    inline const ParticleRef& toRef(int globalIdx) const {
        return refs_[globalIdx];
    }

    inline int totalParticles() const {
        return static_cast<int>(refs_.size());
    }

private:
    float invCellSize_ = 1.0f;
    std::size_t tableSize_ = 1;
    std::vector<int> strandOffsets_;
    std::vector<ParticleRef> refs_;
    std::vector<int> head_;
    std::vector<int> next_;
    std::vector<CellCoord> cellCoords_;

    inline int coordToCell(float coord) const {
        return static_cast<int>(std::floor(coord * invCellSize_));
    }

    inline CellCoord toCell(const Vec3& p) const {
        return { coordToCell(p.x), coordToCell(p.y), coordToCell(p.z) };
    }

    inline std::size_t hashCoords(int gx, int gy, int gz) const {
        uint32_t h = (static_cast<uint32_t>(gx) * 73856093u) ^
                     (static_cast<uint32_t>(gy) * 19349663u) ^
                     (static_cast<uint32_t>(gz) * 83492791u);
        return static_cast<std::size_t>(h) % tableSize_;
    }
};
