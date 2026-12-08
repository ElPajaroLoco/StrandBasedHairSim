#include "pelo.h"
#include "glm/ext/scalar_constants.hpp"
#include "glm/matrix.hpp"
#include <cmath>
#include <cstdlib>
#include <vector>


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

void simulacion(std::vector<t_mechon> &mechon, const int &numMechones, const int &particulasPorMechon, const float &dt, GlobalSpatialHash &grid) {
    float r0 = 0.005f;          // Radio de partícula (ajusta según tu escala)
    float h  = 3.0f * r0;

    for (int i = 0; i < mechon.size(); ++i) {
        strandDynamicsIntegration(dt, mechon[i]);
        paso10(mechon[i], dt);
    }

    std::vector<std::vector<int>> neighbors(grid.totalParticles());
    grid.build(mechon);
    for (int s = 0; s < static_cast<int>(mechon.size()); ++s) {
        for (int p = 0; p < static_cast<int>(mechon[s].particulas.size()); ++p) {
            int gid = grid.toGlobalIndex(s, p);
            grid.queryNeighbors(mechon, s, p, h, neighbors[gid]);
        }
    }

    paso12(mechon, dt, grid, neighbors, dt);

    paso13(mechon, neighbors, grid);

}

void paso13(std::vector<t_mechon> &mechon, const std::vector<std::vector<int>> &neighbors, GlobalSpatialHash &grid) {
    float r0 = 0.005f;          // Radio de partícula (ajusta según tu escala)
    float h  = 3.0f * r0;
    float C; //Viscosidad

    std::vector<std::vector<Vec3>> velocidades(mechon.size(), std::vector<Vec3> (mechon[0].particulas.size()));

    for (int i = 0; i < mechon.size(); ++i) {
        for (int j = 1; j < mechon[0].particulas.size(); ++j) {
            Vec3 sum(0,0,0);
            for (auto &nodo : neighbors[i]) {
                t_particula nodoJ = mechon[grid.toRef(nodo).strandIdx].particulas[grid.toRef(nodo).localIdx];

                Vec3 dist = mechon[i].particulas[j].X - nodoJ.X;


                float r = std::sqrt(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]);

                sum += (nodoJ.V - mechon[i].particulas[j].V) * W(r, h);

            }
            velocidades[i][j] = mechon[i].particulas[j].V + C * sum;
        }
    }

    for (int i = 0; i < mechon.size(); ++i) {
        for (int j = 1; j < mechon[0].particulas.size(); ++j) {
            mechon[i].particulas[j].V = velocidades[i][j];
        }
    }

}

void paso12(std::vector<t_mechon> &mechon, const float &d, GlobalSpatialHash &grid, const std::vector<std::vector<int>> &neighbors, const float &dt) {
    float r0 = 0.005f;

    float h  = 3.0f * r0;

    for (int k = 0; k < 5; ++k) {
        for (int i = 0; i < mechon.size(); ++i) {
            for (int j = 0; j < mechon[0].particulas.size(); ++j) {
                float sumC = 0.0f;
                Vec3 sumG(0,0,0);
                float sumS = 0.0f;

                for (auto &nodo : neighbors[i]) {
                    t_particula nodoJ = mechon[grid.toRef(nodo).strandIdx].particulas[grid.toRef(nodo).localIdx];

                    Vec3 dist = mechon[i].particulas[j].X - nodoJ.X;
                    sumC += W(std::sqrt(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]), h);

                    Vec3 aux = gradientW(dist, h);
                    sumG += aux;

                    Vec3 aux2 = -(float)std::pow(r0,3) * aux;
                    sumS += (aux2[0] * aux2[0] + aux2[1] * aux2[1] + aux2[2] * aux2[2]);
                }

                float Ci = std::pow(r0,3) * sumC - 1;
                Vec3 Gi = (float)std::pow(r0,3) * sumG;
                float Sgrad = (Gi[0] * Gi[0] + Gi[1] * Gi[1] + Gi[2] * Gi[2]) + sumS;

                float ep;
                if (Ci < 0) ep = 100;
                else ep = 10;

                mechon[i].particulas[j].lambda = - (Ci/(Sgrad + ep));
            }
        }
    }

    float Kcorr = 0.001;
    int n = 4;
    float q = 0.2 * h;

    for (int i = 0; i < mechon.size(); ++i) {
        for (int j = 1; j < mechon[0].particulas.size(); ++j) {
            Vec3 sum(0,0,0);
            for (auto &nodo : neighbors[i]) {
                t_particula nodoJ = mechon[grid.toRef(nodo).strandIdx].particulas[grid.toRef(nodo).localIdx];

                Vec3 dist = mechon[i].particulas[j].X - nodoJ.X;


                float Scorr = -Kcorr * std::pow((W(std::sqrt(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]), h)/W(q, h)), n);

                sum += (mechon[i].particulas[j].lambda + nodoJ.lambda + Scorr) * gradientW(dist, h);
            }

            Vec3 gradX = (float)std::pow(r0,3) * sum;
            mechon[i].particulas[j].X += gradX;
        }
    }

    for (int i = 0; i < mechon.size(); ++i) {
        paso10(mechon[i], dt);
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

void GlobalSpatialHash::init(const std::vector<t_mechon>& mechones, float cellSize) {
    invCellSize_ = 1.0f / cellSize;
    strandOffsets_.resize(mechones.size());
    refs_.clear();

    int totalParticles = 0;
    for (int s = 0; s < static_cast<int>(mechones.size()); ++s) {
        strandOffsets_[s] = totalParticles;
        const auto& parts = mechones[s].particulas;
        for (int p = 0; p < static_cast<int>(parts.size()); ++p) {
            refs_.push_back({s, p});
            totalParticles++;
        }
    }

    tableSize_ = std::max<std::size_t>(1, static_cast<std::size_t>(totalParticles) * 2);
    head_.assign(tableSize_, -1);
    next_.assign(totalParticles, -1);
    cellCoords_.resize(totalParticles);
}

void GlobalSpatialHash::build(const std::vector<t_mechon>& mechones, bool ignorarVirtuales) {
    std::fill(head_.begin(), head_.end(), -1);

    int gid = 0;
    for (int s = 0; s < static_cast<int>(mechones.size()); ++s) {
        const auto& parts = mechones[s].particulas;
        for (int p = 0; p < static_cast<int>(parts.size()); ++p, ++gid) {
            if (ignorarVirtuales && parts[p].virt) continue;

            CellCoord c = toCell(parts[p].X);
            cellCoords_[gid] = c;

            std::size_t bucket = hashCoords(c.x, c.y, c.z);
            next_[gid] = head_[bucket];
            head_[bucket] = gid;
        }
    }
}

void GlobalSpatialHash::queryNeighbors(const std::vector<t_mechon>& mechones,
                                       int mechonIdx,
                                       int localIdx,
                                       float radius,
                                       std::vector<int>& outGlobalNeighbors,
                                       bool ignorarVirtuales) const {
    outGlobalNeighbors.clear();

    const t_particula& self = mechones[mechonIdx].particulas[localIdx];
    if (ignorarVirtuales && self.virt) return;

    const int selfGid = toGlobalIndex(mechonIdx, localIdx);
    const Vec3& p = self.X;
    const float radiusSq = radius * radius;

    int minX = coordToCell(p.x - radius), maxX = coordToCell(p.x + radius);
    int minY = coordToCell(p.y - radius), maxY = coordToCell(p.y + radius);
    int minZ = coordToCell(p.z - radius), maxZ = coordToCell(p.z + radius);

    for (int gx = minX; gx <= maxX; ++gx) {
        for (int gy = minY; gy <= maxY; ++gy) {
            for (int gz = minZ; gz <= maxZ; ++gz) {
                std::size_t bucket = hashCoords(gx, gy, gz);

                for (int j = head_[bucket]; j != -1; j = next_[j]) {
                    if (j == selfGid) continue;

                    const CellCoord& cj = cellCoords_[j];
                    if (cj.x != gx || cj.y != gy || cj.z != gz) continue;

                    const ParticleRef& refJ = refs_[j];
                    const t_particula& partJ = mechones[refJ.strandIdx].particulas[refJ.localIdx];
                    if (ignorarVirtuales && partJ.virt) continue;

                    const Vec3& pj = partJ.X;
                    float dx = p.x - pj.x;
                    float dy = p.y - pj.y;
                    float dz = p.z - pj.z;

                    if (dx * dx + dy * dy + dz * dz < radiusSq) {
                        outGlobalNeighbors.push_back(j);
                    }
                }
            }
        }
    }
}
