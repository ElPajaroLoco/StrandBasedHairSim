#include "pelo.h"
#include "glm/ext/scalar_constants.hpp"
#include "glm/matrix.hpp"
#include <cmath>
#include <cstdlib>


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

Mat3 transponerDosVectores(const Vec3 &a) {
    Mat3 res;

    res[0][0] = a[0] * a[0];
    res[0][1] = a[0] * a[1];
    res[0][2] = a[0] * a[2];
    res[1][0] = a[1] * a[0];
    res[1][1] = a[1] * a[1];
    res[1][2] = a[1] * a[2];
    res[2][0] = a[2] * a[0];
    res[2][1] = a[2] * a[1];
    res[2][2] = a[2] * a[2];

   return res;
}

Mat3 inversaMat3(const Mat3& m) {
    float det =
        m[0][0] * (m[1][1] * m[2][2] - m[2][1] * m[1][2]) -
        m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
        m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);

    float invDet = 1.0f / det;

    Mat3 inv;
    inv[0][0] =  (m[1][1] * m[2][2] - m[2][1] * m[1][2]) * invDet;
    inv[0][1] = -(m[0][1] * m[2][2] - m[0][2] * m[2][1]) * invDet;
    inv[0][2] =  (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * invDet;

    inv[1][0] = -(m[1][0] * m[2][2] - m[1][2] * m[2][0]) * invDet;
    inv[1][1] =  (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * invDet;
    inv[1][2] = -(m[0][0] * m[1][2] - m[1][0] * m[0][2]) * invDet;

    inv[2][0] =  (m[1][0] * m[2][1] - m[2][0] * m[1][1]) * invDet;
    inv[2][1] = -(m[0][0] * m[2][1] - m[2][0] * m[0][1]) * invDet;
    inv[2][2] =  (m[0][0] * m[1][1] - m[1][0] * m[0][1]) * invDet;
    return inv;
}

//Sobrcarga de operadores para multiplicar una matriz por un escalar
Mat3 operator*(const Mat3 &mat, const float &a) {
    Mat3 res;
    for (int i = 0; i < 9; ++i) {
        res[i] = mat[i] * a;
    }
    return res;
}


void simulacion(std::vector<t_mechon> &mechon, const int &numMechones, const int &particulasPorMechon, const float &dt ) {

    for (int i = 0; i < mechon.size(); ++i) {
        strandDynamicsIntegration(dt, mechon[i]);
        paso10(mechon[i], dt);
        //paso12(mechon[i], dt);
    }
}

void paso12(t_mechon &mechon, const float &d) {

    // Inicialización (una sola vez al crear la escena)
    float r0 = 0.005f;          // Radio de partícula (ajusta según tu escala)
    float h  = 3.0f * r0;       // Radio de soporte del kernel
    float cellSize = 1.5f * h;  // Tamaño de celda del paper

    SpatialHashGrid grid(cellSize, mechon.particulas.size());
    std::vector<std::vector<int>> neighbors(mechon.particulas.size());

    // --- En cada frame (Paso 11) ---
    grid.build(mechon.getPositions());

    for (int i = 0; i < static_cast<int>(mechon.particulas.size()); ++i) {
        grid.queryNeighbors(mechon.getPositions(), i, h, neighbors[i]);
    }
}

float W(const float &r, const float &h) {
    if (r >= 0 && r <= h) {
        return (315 * std::pow((h * h - r * r), 3)) / (64 * glm::pi<float>() * std::pow(h, 9));
    }
    else return 0;
}

Vec3 gradientW(const Vec3 &r, const float &h) {
    float modR = std::sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
    if (modR >= 0 && modR <= h && modR > 1e-6f) {
        return  (float)(-45 * std::pow((h - modR), 2) / glm::pi<float>() * std::pow(h, 6)) * (r / modR);
    }
    else return Vec3(0,0,0);
}

void paso10(t_mechon &mechon, const float &dt) {

    std::vector<Vec3> Xanterior(mechon.particulas.size());

    for (int i = 0; i < mechon.particulas.size(); ++i) {
        Xanterior[i] = mechon.particulas[i].X;
    }

    for (int i = 0; i < mechon.particulas.size()-1; ++i) {
        Vec3 r = mechon.particulas[i+1].X - mechon.particulas[i].X;
        float d = std::sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);

        if (d <= 1e-6f) continue;

        if (std::abs(d - mechon.muelles[i].longitudReposo)/mechon.muelles[i].longitudReposo <= EOFFSET) continue;

        if (mechon.particulas[i].nu - mechon.particulas[i+1].nu == 0) continue;

        float C, lambda;

        C = d - mechon.muelles[i].longitudReposo;
        lambda = -C / (mechon.particulas[i].nu + mechon.particulas[i+1].nu);

        Vec3 despUni = (lambda * r) / d;

        mechon.particulas[i].X -= mechon.particulas[i].nu * despUni;
        mechon.particulas[i+1].X += mechon.particulas[i+1].nu * despUni;
    }

    for (int i = 1; i < mechon.particulas.size()-1; ++i) {
        mechon.particulas[i].V += (mechon.particulas[i].X - Xanterior[i]) / dt;
    }
}

void strandDynamicsIntegration(const float &dt, t_mechon &mechon) {
    auto& A = mechon.A;

    A.limpiar();

    for (int i = 0; i < mechon.particulas.size(); ++i) {
        A(i,i) = (1.0f + dt * mechon.particulas[i].nu * AMORTIGUAMIENTO_AIRE) * matrixIdentidad();

        for (int j = 0; j < 3; ++j) {
            //mechon.b[i] = mechon.particulas[i].V[j] + (fuerzas[j] * mechon.particulas[i].nu * dt);
            mechon.b[i] = mechon.particulas[i].V[j] + (Vec3(0,0,0) * mechon.particulas[i].nu * dt);
        }
    }

    for (int i = 0; i < mechon.muelles.size(); ++i) {
        int idxI = mechon.muelles[i].idxI;
        int idxF = mechon.muelles[i].idxF;

        Vec3 r = mechon.particulas[idxF].X - mechon.particulas[idxI].X;

        float d = std::sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
        if (d < 1e-6f) continue;

        r /= d;

        Vec3 S = mechon.muelles[i].K * (d - mechon.muelles[i].longitudReposo) * r;

        mechon.b[idxI] += dt * mechon.particulas[idxI].nu * S;
        mechon.b[idxF] -= dt * mechon.particulas[idxF].nu * S;

        Mat3 D = transponerDosVectores(r); //Uso de & para forzar a usar punteros y no copiar la matriz entera

        Mat3 k = dt*dt*mechon.muelles[i].K * D;

        int diff = idxF - idxI;
        if (std::abs(diff) > 3) {
            //assert(std::abs(diff) <= 3); en modo debug
            continue;
        }

        Mat3 kI = k * mechon.particulas[idxI].nu;
        A(idxI, idxI) += kI;
        A(idxI, idxF) -= kI;

        Mat3 kF = k * mechon.particulas[idxF].nu;
        A(idxF, idxF) += kF;
        A(idxF, idxI) -= kF;
    }

    int m = static_cast<int>(mechon.particulas.size());
    std::vector<Vec3> v(m), x(m);

    //1
    for (int i = 0; i < m; ++i) {
        int jMin = std::max(0, i - 3);

        //2
        for (int j = jMin; j <= i; ++j) {
            Mat3 Lij = A(i,j);
            for (int k = jMin; k < j; ++k) {
                Lij -= A(i, k) * A(k, j);
            }
            A(i, j) = Lij;
        }

        Mat3 invLii = inversaMat3(A(i, i));

        //3
        int jMax = std::min(m - 1, i + 3);
        for (int j = i + 1; j <= jMax; ++j) {
            Mat3 Uij = A(i, j);
            int kMin = std::max(0, j - 3);
            for (int k = kMin; k < i; ++k) {
                Uij -= A(i, k) * A(k, j);
            }
            A(i, j) = invLii * Uij;
        }

        Vec3 vp = mechon.b[i];
        for (int j = jMin; j < i; ++j) {
            vp -= A(i, j) * v[j];
        }
        v[i] = invLii * vp;
    }

    //C
    for (int i = m - 1; i >= 0; --i) {
        Vec3 vi = v[i];
        int jMax = std::min(m - 1, i + 3);
        for (int j = i + 1; j <= jMax; ++j) {
            vi -= A(i, j) * v[j];
        }
        mechon.particulas[i].V = vi;
        mechon.particulas[i].X += dt * vi;
    }
}
