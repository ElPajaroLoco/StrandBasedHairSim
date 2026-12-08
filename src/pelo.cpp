#include "pelo.h"
#include "glm/geometric.hpp"
#include <algorithm>
#include <utility>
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

/*
Mat3 operator*(const Mat3 &mat, const float &a) {
    Mat3 res;
    for (int i = 0; i < 9; ++i) {
        res[i] = mat[i] * a;
    }
    return res;
    }*/

Mat3 inversaMat3(const Mat3& m) {
    float det =
        m[0][0] * (m[1][1] * m[2][2] - m[2][1] * m[1][2]) -
        m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
        m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);

    if (std::abs(det) < 1e-12f) return matrixIdentidad();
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

void simulacion(std::vector<t_mechon> &mechon, const int &numMechones, const int &particulasPorMechon,
                const float &dt, GlobalSpatialHash &grid, const Vec3 &fuerzaViento) {
    (void)numMechones;
    (void)particulasPorMechon;

    float r0 = 0.005f;
    float h  = 3.0f * r0;

    // Pasos 1 al 10: Bucle anidado (MaxNestedIteration = 4)
    const int maxNested = 4;
    float subDt = dt / static_cast<float>(maxNested);

    for (size_t i = 0; i < mechon.size(); ++i) {
        for (int step = 0; step < maxNested; ++step) {
            strandDynamicsIntegration(subDt, mechon[i], fuerzaViento);
        }
        paso10(mechon[i], dt);
    }

    // Paso 11: Búsqueda espacial de vecinas
    std::vector<std::vector<int>> neighbors(grid.totalParticles());
    grid.build(mechon);
    for (int s = 0; s < static_cast<int>(mechon.size()); ++s) {
        for (int p = 0; p < static_cast<int>(mechon[s].particulas.size()); ++p) {
            int gid = grid.toGlobalIndex(s, p);
            grid.queryNeighbors(mechon, s, p, h, neighbors[gid]);
        }
    }

    // Guardar posiciones antes del Paso 12 para actualizar velocidades al terminar el volumen
    std::vector<std::vector<Vec3>> xAntesVol(mechon.size());
    for (size_t s = 0; s < mechon.size(); ++s) {
        xAntesVol[s] = mechon[s].getPositions();
    }

    // Paso 12: Preservación de volumen
    paso12(mechon, dt, grid, neighbors, dt);

    // Actualizar velocidades tras el control de volumen
    for (size_t s = 0; s < mechon.size(); ++s) {
        for (size_t p = 0; p < mechon[s].particulas.size(); ++p) {
            if (mechon[s].particulas[p].nu > 0.0f) {
                mechon[s].particulas[p].V += (mechon[s].particulas[p].X - xAntesVol[s][p]) / dt;
            }
        }
    }

    // Paso 13: Viscosidad XSPH
    paso13(mechon, neighbors, grid);


}

void paso13(std::vector<t_mechon> &mechon, const std::vector<std::vector<int>> &neighbors, GlobalSpatialHash &grid) {
    float r0 = 0.005f;
    float h  = 3.0f * r0;
    float C  = 0.05f;

    std::vector<std::vector<Vec3>> velocidades(mechon.size());
    for (size_t i = 0; i < mechon.size(); ++i) {
        velocidades[i].resize(mechon[i].particulas.size());
    }

    for (size_t i = 0; i < mechon.size(); ++i) {
        for (size_t j = 0; j < mechon[i].particulas.size(); ++j) {
            velocidades[i][j] = mechon[i].particulas[j].V;
            if (mechon[i].particulas[j].nu == 0.0f) continue;

            int gid = grid.toGlobalIndex(static_cast<int>(i), static_cast<int>(j));
            Vec3 sum(0.0f);

            for (int nodo : neighbors[gid]) {
                const auto& ref = grid.toRef(nodo);
                const t_particula& nodoJ = mechon[ref.strandIdx].particulas[ref.localIdx];
                Vec3 dist = mechon[i].particulas[j].X - nodoJ.X;
                float r = glm::length(dist);

                sum += (nodoJ.V - mechon[i].particulas[j].V) * W(r, h);
            }
            velocidades[i][j] = mechon[i].particulas[j].V + C * sum;
        }
    }

    for (size_t i = 0; i < mechon.size(); ++i) {
        for (size_t j = 0; j < mechon[i].particulas.size(); ++j) {
            mechon[i].particulas[j].V = velocidades[i][j];
        }
    }
}

void paso12(std::vector<t_mechon> &mechon, const float &d, GlobalSpatialHash &grid,
            const std::vector<std::vector<int>> &neighbors, const float &dt) {
    (void)d;
    float r0 = 0.005f;
    float h  = 3.0f * r0;
    float Kcorr = 0.001f;
    int n = 4;
    float wDq = W(0.2f * h, h);

    for (int k = 0; k < 5; ++k) {
        // Fase 1: Calcular lambda
        for (size_t i = 0; i < mechon.size(); ++i) {
            for (size_t j = 0; j < mechon[i].particulas.size(); ++j) {
                int gid = grid.toGlobalIndex(static_cast<int>(i), static_cast<int>(j));

                float sumC = W(0.0f, h);
                Vec3 sumG(0.0f);
                float sumS = 0.0f;

                for (int nodo : neighbors[gid]) {
                    const auto& ref = grid.toRef(nodo);
                    const t_particula& nodoJ = mechon[ref.strandIdx].particulas[ref.localIdx];

                    Vec3 dist = mechon[i].particulas[j].X - nodoJ.X;
                    float distLen = glm::length(dist);
                    sumC += W(distLen, h);

                    Vec3 aux = gradientW(dist, h);
                    sumG += aux;

                    Vec3 aux2 = -(float)std::pow(r0, 3) * aux;
                    sumS += glm::dot(aux2, aux2);
                }

                float Ci = std::pow(r0, 3) * sumC - 1.0f;
                Vec3 Gi = (float)std::pow(r0, 3) * sumG;
                float Sgrad = glm::dot(Gi, Gi) + sumS;
                float ep = (Ci < 0.0f) ? 100.0f : 10.0f;

                mechon[i].particulas[j].lambda = -(Ci / (Sgrad + ep));
            }
        }

        // Fase 2: Calcular desplazamientos en búfer temporal
        std::vector<std::vector<Vec3>> deltaX(mechon.size());
        for (size_t i = 0; i < mechon.size(); ++i) {
            deltaX[i].assign(mechon[i].particulas.size(), Vec3(0.0f));
            for (size_t j = 0; j < mechon[i].particulas.size(); ++j) {
                if (mechon[i].particulas[j].nu == 0.0f) continue;

                int gid = grid.toGlobalIndex(static_cast<int>(i), static_cast<int>(j));
                Vec3 sum(0.0f);

                for (int nodo : neighbors[gid]) {
                    const auto& ref = grid.toRef(nodo);
                    const t_particula& nodoJ = mechon[ref.strandIdx].particulas[ref.localIdx];

                    Vec3 dist = mechon[i].particulas[j].X - nodoJ.X;
                    float distLen = glm::length(dist);
                    float ratio = (wDq > 1e-12f) ? (W(distLen, h) / wDq) : 0.0f;
                    float Scorr = -Kcorr * std::pow(ratio, n);

                    sum += (mechon[i].particulas[j].lambda + nodoJ.lambda + Scorr) * gradientW(dist, h);
                }
                deltaX[i][j] = (float)std::pow(r0, 3) * sum;
            }
        }

        // Aplicar desplazamientos y restaurar inextensibilidad en cada iteración k
        for (size_t i = 0; i < mechon.size(); ++i) {
            for (size_t j = 0; j < mechon[i].particulas.size(); ++j) {
                mechon[i].particulas[j].X += deltaX[i][j];
            }
            paso10(mechon[i], dt);
        }
    }
}

/*
void paso14(std::vector<t_mechon> &mechon, GlobalSpatialHash &grid) {

    std::vector<int> buffer(mechon.size())

    for (int Sa = 0; Sa < mechon.size()-1; ++Sa) {
        for (int i = 0; i < mechon[Sa].particulas.size() - 2; ++i) {

        }
    }
    }*/

void paso14_19(std::vector<t_mechon> &mechon, const std::vector<t_colisionador> &colisionadores, const float &dt) {
    const float r0 = 0.005f;
    const int iterColision = 3;

    // Guardar posiciones previas para actualizar velocidades al final
    std::vector<std::vector<Vec3>> xAntesCol(mechon.size());
    for (size_t s = 0; s < mechon.size(); ++s) {
        xAntesCol[s] = mechon[s].getPositions();
    }

    for (int iter = 0; iter < iterColision; ++iter) {
        for (const auto& col : colisionadores) {
            if (!col.activo) continue;
            float radioSeguro = col.radio + r0;

            for (size_t s = 0; s < mechon.size(); ++s) {
                auto& parts = mechon[s].particulas;

                // Pasos 14-16: Colisión partícula - esfera + fricción
                for (size_t i = 0; i < parts.size(); ++i) {
                    if (parts[i].nu == 0.0f) continue;

                    Vec3 diff = parts[i].X - col.centro;
                    float dist = glm::length(diff);

                    if (dist < radioSeguro) {
                        Vec3 n = (dist > 1e-6f) ? (diff / dist) : Vec3(0.0f, 1.0f, 0.0f);
                        Vec3 xProy = col.centro + n * radioSeguro;
                        Vec3 corr = xProy - parts[i].X;

                        // Fricción tangencial relativa al desplazamiento del colisionador
                        Vec3 despRel = (parts[i].X + corr - xAntesCol[s][i]) - (col.velocidad * dt);
                        Vec3 despTan = despRel - glm::dot(despRel, n) * n;
                        float pen = radioSeguro - dist;
                        float factorFric = std::min(1.0f, col.friccion * pen / (glm::length(despTan) + 1e-6f));

                        parts[i].X += corr - factorFric * despTan;
                    }
                }

                // Pasos 17-19: Colisión segmento - esfera (evita que la esfera se cuele entre dos nodos)
                for (size_t i = 0; i < parts.size() - 1; ++i) {
                    float w0 = parts[i].nu;
                    float w1 = parts[i + 1].nu;
                    if (w0 + w1 == 0.0f) continue;

                    Vec3 seg = parts[i + 1].X - parts[i].X;
                    float segLenSq = glm::dot(seg, seg);
                    if (segLenSq < 1e-10f) continue;

                    float t = glm::clamp(glm::dot(col.centro - parts[i].X, seg) / segLenSq, 0.0f, 1.0f);
                    Vec3 puntoCercano = parts[i].X + t * seg;

                    Vec3 diff = puntoCercano - col.centro;
                    float dist = glm::length(diff);

                    if (dist < radioSeguro) {
                        Vec3 n = (dist > 1e-6f) ? (diff / dist) : Vec3(0.0f, 1.0f, 0.0f);
                        float pen = radioSeguro - dist;

                        float b0 = 1.0f - t;
                        float b1 = t;
                        float denom = w0 * b0 * b0 + w1 * b1 * b1;
                        if (denom < 1e-8f) continue;

                        Vec3 deltaP = (pen / denom) * n;
                        parts[i].X     += (w0 * b0) * deltaP;
                        parts[i + 1].X += (w1 * b1) * deltaP;
                    }
                }
            }
        }
    }

    // Actualizar velocidades con la corrección de colisión y restaurar inextensibilidad
    for (size_t s = 0; s < mechon.size(); ++s) {
        for (size_t i = 0; i < mechon[s].particulas.size(); ++i) {
            if (mechon[s].particulas[i].nu > 0.0f) {
                mechon[s].particulas[i].V += (mechon[s].particulas[i].X - xAntesCol[s][i]) / dt;
            }
        }
        paso10(mechon[s], dt);
    }
}

aux14 distanciaSegmento(const Vec3 &x1, const Vec3 &x2, const Vec3 &x3, const Vec3 &x4) {
    Vec3 d1 = x2 - x1;
    Vec3 d2 = x4 - x3;
    Vec3 r = x1 - x3;

    float a = glm::dot(d1, d1);
    float b = glm::dot(d1, d2);
    float c = glm::dot(d1, r);
    float e = glm::dot(d2, d2);
    float f = glm::dot(d1, r);

    float denom = a * e - b * b;

    float s;

    if (denom > 1e-12f) s = (float)std::clamp((b * f - c * e) / denom, 0.0f, 1.0f);
    else s = 0;

    float tnom = b * s + f;
    float t;

    if (tnom < 1e-12f) {
        t = 0;
        s = (float)std::clamp(-c/a, 0.0f, 1.0f);
    }
    else if (tnom > e){
        t = 1;
        s = (float)std::clamp((b-c)/a, 0.0f, 1.0f);
    }
    else t = tnom / e;

    Vec3 Ca = x1 + s * d1;
    Vec3 Cb = x3 + t * d2;
    Vec3 n = Ca - Cb;
    float d = glm::length(n);

    return aux14{s,t,d,n};
}

Vec3 gradientW(const Vec3 &r, const float &h) {
    float modR = glm::length(r);
    if (modR > 1e-6f && modR <= h) {
        float factor = (-45.0f * (h - modR) * (h - modR)) / (glm::pi<float>() * std::pow(h, 6));
        return factor * (r / modR);
    }
    return Vec3(0.0f);
}

float W(const float &r, const float &h) {
    if (r >= 0 && r <= h) {
        return (315 * std::pow((h * h - r * r), 3)) / (64 * glm::pi<float>() * std::pow(h, 9));
    }
    else return 0;
}

void paso10(t_mechon &mechon, const float &dt) {
    std::vector<Vec3> Xanterior(mechon.particulas.size());

    for (size_t i = 0; i < mechon.particulas.size(); ++i) {
        Xanterior[i] = mechon.particulas[i].X;
    }

    for (int iter = 0; iter < 5; ++iter) {
        for (size_t i = 0; i < mechon.particulas.size() - 1; ++i) {
            Vec3 r = mechon.particulas[i + 1].X - mechon.particulas[i].X;
            float d = std::sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);

            if (d <= 1e-6f) continue;

            float lReposo = mechon.muelles[i].longitudReposo;
            if (std::abs(d - lReposo) / lReposo <= EOFFSET) continue;

            float wSum = mechon.particulas[i].nu + mechon.particulas[i + 1].nu;
            if (wSum == 0.0f) continue;

            float C = d - lReposo;
            float lambda = -C / wSum;
            Vec3 despUni = (lambda * r) / d;

            mechon.particulas[i].X     -= mechon.particulas[i].nu * despUni;
            mechon.particulas[i + 1].X += mechon.particulas[i + 1].nu * despUni;
        }
    }

    for (size_t i = 1; i < mechon.particulas.size(); ++i) {
        if (mechon.particulas[i].nu > 0.0f) {
            mechon.particulas[i].V += (mechon.particulas[i].X - Xanterior[i]) / dt;
        }
    }
}

void strandDynamicsIntegration(const float &dt, t_mechon &mechon, const Vec3 &fuerzaViento) {
    auto& A = mechon.A;

    A.limpiar();

    for (size_t i = 0; i < mechon.particulas.size(); ++i) {
        A(i, i) = (1.0f + dt * mechon.particulas[i].nu * AMORTIGUAMIENTO_AIRE) * matrixIdentidad();

        Vec3 fExterna = Vec3(0.0f, -9.81f, 0.0f) + fuerzaViento;
        mechon.b[i] = mechon.particulas[i].V + (fExterna * mechon.particulas[i].nu * dt);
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
