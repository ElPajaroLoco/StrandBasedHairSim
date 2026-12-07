#include <vector>
#include <cmath>
#include <cstdint>
#include <algorithm>

struct Vec3 {
    float x, y, z;
};

struct CellCoord {
    int x, y, z;
};

class SpatialHashGrid {
public:
    // Recomendado: cellSize = 1.5f * h, tableSize ~= 2 * numParticulas
    SpatialHashGrid(float cellSize, size_t maxParticles, size_t tableSize = 0)
        : invCellSize_(1.0f / cellSize),
          tableSize_(tableSize > 0 ? tableSize : std::max<size_t>(1, maxParticles * 2)),
          head_(tableSize_, -1),
          next_(maxParticles, -1),
          cellCoords_(maxParticles) {}

    // Paso 11a: Reconstruye la tabla en O(N) sin reservar memoria
    void build(const std::vector<Vec3>& positions) {
        if (next_.size() < positions.size()) {
            next_.resize(positions.size(), -1);
            cellCoords_.resize(positions.size());
        }

        // 1. Vaciar todas las cubetas
        std::fill(head_.begin(), head_.end(), -1);

        // 2. Insertar cada partícula en la cabeza de su cubeta
        for (int i = 0; i < static_cast<int>(positions.size()); ++i) {
            CellCoord c = toCell(positions[i]);
            cellCoords_[i] = c;

            size_t bucket = hashCoords(c.x, c.y, c.z);
            next_[i] = head_[bucket];
            head_[bucket] = i;
        }
    }

    // Paso 11b: Obtiene los vecinos N_i dentro del radio h (sin incluir a particleIdx)
    void queryNeighbors(const std::vector<Vec3>& positions,
                        int particleIdx,
                        float radius,
                        std::vector<int>& outNeighbors) const {
        outNeighbors.clear();

        const Vec3& p = positions[particleIdx];
        const float radiusSq = radius * radius;

        // Rango exacto de celdas cubiertas por la esfera de radio h
        int minX = coordToCell(p.x - radius);
        int maxX = coordToCell(p.x + radius);
        int minY = coordToCell(p.y - radius);
        int maxY = coordToCell(p.y + radius);
        int minZ = coordToCell(p.z - radius);
        int maxZ = coordToCell(p.z + radius);

        for (int gx = minX; gx <= maxX; ++gx) {
            for (int gy = minY; gy <= maxY; ++gy) {
                for (int gz = minZ; gz <= maxZ; ++gz) {
                    size_t bucket = hashCoords(gx, gy, gz);

                    for (int j = head_[bucket]; j != -1; j = next_[j]) {
                        if (j == particleIdx) continue;

                        // Evita falsos vecinos por colisión de hash y duplicados
                        // si dos celdas del rango caen en la misma cubeta
                        const CellCoord& cj = cellCoords_[j];
                        if (cj.x != gx || cj.y != gy || cj.z != gz) continue;

                        float dx = p.x - positions[j].x;
                        float dy = p.y - positions[j].y;
                        float dz = p.z - positions[j].z;
                        float distSq = dx * dx + dy * dy + dz * dz;

                        if (distSq < radiusSq) {
                            outNeighbors.push_back(j);
                        }
                    }
                }
            }
        }
    }

private:
    float invCellSize_;
    size_t tableSize_;
    std::vector<int> head_;            // Primera partícula de cada cubeta (-1 si vacía)
    std::vector<int> next_;            // Siguiente partícula en la misma cubeta
    std::vector<CellCoord> cellCoords_;// Celda real de cada partícula

    inline int coordToCell(float coord) const {
        return static_cast<int>(std::floor(coord * invCellSize_));
    }

    inline CellCoord toCell(const Vec3& p) const {
        return { coordToCell(p.x), coordToCell(p.y), coordToCell(p.z) };
    }

    inline size_t hashCoords(int gx, int gy, int gz) const {
        uint32_t h = (static_cast<uint32_t>(gx) * 73856093u) ^
                     (static_cast<uint32_t>(gy) * 19349663u) ^
                     (static_cast<uint32_t>(gz) * 83492791u);
        return static_cast<size_t>(h) % tableSize_;
    }
};
