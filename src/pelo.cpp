#include "pelo.h"
#include "glm/geometric.hpp"
#include <algorithm>
#include <vector>
#include <tracy/Tracy.hpp>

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

void simulacion(std::vector<t_mechon> &mechon,
                const int &numMechones,
                const int &particulasPorMechon,
                const float &dt,
                GlobalSpatialHash &grid,
                const Vec3 &fuerzaViento,
                const std::vector<t_colisionador> &colisionadores,
                CollisionBuffer &buffer) {
    (void)numMechones;
    (void)particulasPorMechon;
{
    ZoneScopedN("Simulacion")
    const float r0 = PARTICLE_RADIUS;
    const float h  = KERNEL_H;

    // Pasos 1 al 10: Integración implícita (MaxNestedIteration = 4) + inextensibilidad
    const int maxNested = 4;
    float subDt = dt / static_cast<float>(maxNested);

    for (size_t i = 0; i < mechon.size(); ++i) {
        for (int step = 0; step < maxNested; ++step) {
            strandDynamicsIntegration(subDt, mechon[i], fuerzaViento);
        }
        paso10(mechon[i], dt, true);
    }

    // Paso 11: Búsqueda espacial de vecinas
    std::vector<std::vector<int>> neighbors(grid.totalParticles());
    grid.build(mechon);
{
    ZoneScopedN("Paso11")
    for (int s = 0; s < static_cast<int>(mechon.size()); ++s) {
        for (int p = 0; p < static_cast<int>(mechon[s].particulas.size()); ++p) {
            int gid = grid.toGlobalIndex(s, p);
            grid.queryNeighbors(mechon, s, p, h, neighbors[gid]);
        }
    }
}
    // Guardar posiciones antes del Paso 12 para actualizar velocidades al terminar el volumen
    std::vector<std::vector<Vec3>> xAntesVol(mechon.size());
    for (size_t s = 0; s < mechon.size(); ++s) {
        xAntesVol[s] = mechon[s].getPositions();
    }

    // Paso 12: Preservación de volumen
    paso12(mechon, dt, grid, neighbors, dt);

    for (size_t s = 0; s < mechon.size(); ++s) {
        for (size_t p = 0; p < mechon[s].particulas.size(); ++p) {
            if (mechon[s].particulas[p].nu > 0.0f) {
                mechon[s].particulas[p].V += (mechon[s].particulas[p].X - xAntesVol[s][p]) / dt;
            }
        }
    }

    // Paso 13: Viscosidad XSPH
    paso13(mechon, neighbors, grid);

    // Pasos 14 al 19: Auto-colisiones pelo-pelo + colisiones con cabeza y objetos sólidos
    paso14_19(mechon, grid, colisionadores, buffer, dt);
}
}

void paso14_19(std::vector<t_mechon> &mechon,
               GlobalSpatialHash &grid,
               const std::vector<t_colisionador> &colisionadores,
               CollisionBuffer &buffer,
               const float &dt) {
{
    ZoneScopedN("Pasos14-19")
    const float r0 = PARTICLE_RADIUS;
    const float h = KERNEL_H;
    const float muPelo = 0.25f;
    const int numMechones = static_cast<int>(mechon.size());
    std::vector<std::vector<Vec3>> vPrev(numMechones);
    std::vector<std::vector<Vec3>> xAntesSol(numMechones);

    grid.build(mechon, true);

    if (static_cast<int>(buffer.size()) != numMechones) {
        buffer.resize(numMechones);
        for (int s = 0; s < numMechones; ++s) {
            buffer[s].assign(mechon[s].particulas.size(), {});
            for (auto& b : buffer[s]) b.reserve(MAX_COLS);
        }
    }

    std::vector<int> vecinos1, vecinos2;
{
    ZoneScopedN("Paso14B1")
    // Paso 14 (BLOQUE 1): Auto-colisión segmento-segmento pelo-pelo (solo reales)
    for (int sA = 0; sA < numMechones; ++sA) {
        int numPartA = static_cast<int>(mechon[sA].particulas.size());

        for (int i = 0; i < numPartA; ++i) {
            if (mechon[sA].particulas[i].virt) continue;
            int iNext = mechon[sA].particulas[i].sigReal;
            if (iNext < 0) continue;

            t_particula& p1 = mechon[sA].particulas[i];
            t_particula& p2 = mechon[sA].particulas[iNext];
            auto& parejas = buffer[sA][i];

            // Paso 14.A — Podar parejas antiguas del búfer
            for (int idx = static_cast<int>(parejas.size()) - 1; idx >= 0; --idx) {
                int sB = parejas[idx].sB;
                int j  = parejas[idx].j;
                int jNext = mechon[sB].particulas[j].sigReal;

                float s, t, d;
                Vec3 n;
                distanciaSegmentos(p1.X, p2.X, mechon[sB].particulas[j].X, mechon[sB].particulas[jNext].X, s, t, n, d);

                if (d >= h) {
                    parejas[idx] = parejas.back();
                    parejas.pop_back();
                }
            }

            // Paso 14.B — Añadir nuevos segmentos reales cercanos desde la rejilla espacial
            if (static_cast<int>(parejas.size()) < MAX_COLS) {
                grid.queryNeighbors(mechon, sA, i, h, vecinos1, true);
                grid.queryNeighbors(mechon, sA, iNext, h, vecinos2, true);
                vecinos1.insert(vecinos1.end(), vecinos2.begin(), vecinos2.end());

                auto intentarAgregar = [&](int sB, int j) {
                    if (static_cast<int>(parejas.size()) >= MAX_COLS) return;
                    if (sB <= sA || j < 0) return;
                    int jNext = mechon[sB].particulas[j].sigReal;
                    if (jNext < 0) return;

                    for (const auto& par : parejas) {
                        if (par.sB == sB && par.j == j) return;
                    }

                    float s, t, d;
                    Vec3 n;
                    distanciaSegmentos(p1.X, p2.X, mechon[sB].particulas[j].X, mechon[sB].particulas[jNext].X, s, t, n, d);

                    if (d < h) {
                        parejas.push_back({sB, j});
                    }
                };

                for (int gidB : vecinos1) {
                    if (static_cast<int>(parejas.size()) >= MAX_COLS) break;
                    const ParticleRef& refB = grid.toRef(gidB);
                    int sB = refB.strandIdx;
                    int j  = refB.localIdx;

                    intentarAgregar(sB, j);
                    intentarAgregar(sB, mechon[sB].particulas[j].prevReal);
                }
            }

            // Paso 14.C — Resolver penetración en posición y fricción pelo-pelo
            for (const auto& par : parejas) {
                t_particula& p3 = mechon[par.sB].particulas[par.j];
                int jNext = p3.sigReal;
                if (jNext < 0) continue;
                t_particula& p4 = mechon[par.sB].particulas[jNext];

                float s, t, d;
                Vec3 n;
                distanciaSegmentos(p1.X, p2.X, p3.X, p4.X, s, t, n, d);

                if (d >= 2.0f * r0) continue;

                float pen = 2.0f * r0 - d;
                Vec3 nHat;
                if (d >= 1e-6f) {
                    nHat = n / d;
                } else {
                    Vec3 segA = p2.X - p1.X;
                    Vec3 ref = (std::abs(segA.x) < 0.9f) ? Vec3(1.0f, 0.0f, 0.0f) : Vec3(0.0f, 1.0f, 0.0f);
                    Vec3 perp = glm::cross(segA, ref);
                    float perpLen = glm::length(perp);
                    nHat = (perpLen > 1e-6f) ? (perp / perpLen) : Vec3(0.0f, 1.0f, 0.0f);
                }

                float b1 = 1.0f - s, b2 = s;
                float b3 = 1.0f - t, b4 = t;

                float w1 = p1.nu * b1 * b1;
                float w2 = p2.nu * b2 * b2;
                float w3 = p3.nu * b3 * b3;
                float w4 = p4.nu * b4 * b4;
                float wt = w1 + w2 + w3 + w4;
                if (wt <= 1e-12f) continue;

                Vec3 dx1 = +(p1.nu * b1 / wt) * pen * nHat;
                Vec3 dx2 = +(p2.nu * b2 / wt) * pen * nHat;
                Vec3 dx3 = -(p3.nu * b3 / wt) * pen * nHat;
                Vec3 dx4 = -(p4.nu * b4 / wt) * pen * nHat;

                p1.X += dx1;  p1.V += dx1 / dt;
                p2.X += dx2;  p2.V += dx2 / dt;
                p3.X += dx3;  p3.V += dx3 / dt;
                p4.X += dx4;  p4.V += dx4 / dt;

                // Fricción tangencial (Coulomb)
                Vec3 vA = b1 * p1.V + b2 * p2.V;
                Vec3 vB = b3 * p3.V + b4 * p4.V;
                Vec3 vRel = vA - vB;
                Vec3 vt = vRel - glm::dot(vRel, nHat) * nHat;
                float vtLen = glm::length(vt);

                if (vtLen >= 1e-8f) {
                    float dvFric = std::min(vtLen, muPelo * (pen / dt));
                    Vec3 dvRel = -dvFric * (vt / vtLen);

                    p1.V += (p1.nu * b1 / wt) * dvRel;
                    p2.V += (p2.nu * b2 / wt) * dvRel;
                    p3.V -= (p3.nu * b3 / wt) * dvRel;
                    p4.V -= (p4.nu * b4 / wt) * dvRel;
                }
            }
        }
    }
}
{
    ZoneScopedN("Paso14B2")
    // Paso 14 (BLOQUE 2): Guardar velocidades y posiciones previas

    for (int s = 0; s < numMechones; ++s) {
        size_t nPart = mechon[s].particulas.size();
        vPrev[s].resize(nPart);
        xAntesSol[s].resize(nPart);
        for (size_t p = 0; p < nPart; ++p) {
            vPrev[s][p] = mechon[s].particulas[p].V;
            xAntesSol[s][p] = mechon[s].particulas[p].X;
        }
    }
}
{
    ZoneScopedN("Pasos15-19")
    // Pasos 15 al 19: Colisiones pelo-sólido (cabeza y esfera móvil) + fricción
    const int iterSolidos = 3;
    for (int iter = 0; iter < iterSolidos; ++iter) {
        for (int s = 0; s < numMechones; ++s) {
            paso10(mechon[s], dt, false);
        }

        for (const auto& col : colisionadores) {
            if (!col.activo) continue;
            float radioSeguro = col.radio + r0;

            for (int s = 0; s < numMechones; ++s) {
                auto& parts = mechon[s].particulas;

                // Pasos 15-16: Colisión partícula - esfera + fricción
                for (size_t i = 0; i < parts.size(); ++i) {
                    if (parts[i].nu == 0.0f) continue;

                    Vec3 diff = parts[i].X - col.centro;
                    float dist = glm::length(diff);

                    if (dist < radioSeguro) {
                        Vec3 n = (dist > 1e-6f) ? (diff / dist) : Vec3(0.0f, 1.0f, 0.0f);
                        Vec3 xProy = col.centro + n * radioSeguro;
                        Vec3 corr = xProy - parts[i].X;

                        Vec3 despRel = (parts[i].X + corr - xAntesSol[s][i]) - (col.velocidad * dt);
                        Vec3 despTan = despRel - glm::dot(despRel, n) * n;
                        float pen = radioSeguro - dist;
                        float factorFric = std::min(1.0f, col.friccion * pen / (glm::length(despTan) + 1e-6f));

                        parts[i].X += corr - factorFric * despTan;
                    }
                }

                // Pasos 17-19: Colisión segmento real - esfera
                for (size_t i = 0; i < parts.size(); ++i) {
                    if (parts[i].virt) continue;
                    int iNext = parts[i].sigReal;
                    if (iNext < 0) continue;

                    float w0 = parts[i].nu;
                    float w1 = parts[iNext].nu;
                    if (w0 + w1 == 0.0f) continue;

                    Vec3 seg = parts[iNext].X - parts[i].X;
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
                        parts[iNext].X += (w1 * b1) * deltaP;
                    }
                }
            }
        }
    }
}
{
    ZoneScopedN("ActualizarVelocidades")
    // Actualizar velocidades y anular componente entrante hacia sólidos
    for (int s = 0; s < numMechones; ++s) {
        auto& parts = mechon[s].particulas;
        for (size_t i = 0; i < parts.size(); ++i) {
            if (parts[i].nu == 0.0f) continue;

            parts[i].V = vPrev[s][i] + (parts[i].X - xAntesSol[s][i]) / dt;

            for (const auto& col : colisionadores) {
                if (!col.activo) continue;

                Vec3 diff = parts[i].X - col.centro;
                float dist = glm::length(diff);
                if (dist < col.radio + r0 + 1e-4f && dist > 1e-6f) {
                    Vec3 n = diff / dist;
                    float vRelN = glm::dot(parts[i].V - col.velocidad, n);
                    if (vRelN < 0.0f) {
                        parts[i].V -= vRelN * n;
                    }
                }
            }
        }
    }
}
}
}

void paso13(std::vector<t_mechon> &mechon, const std::vector<std::vector<int>> &neighbors, GlobalSpatialHash &grid) {
    {
        ZoneScopedN("Paso13")
        const float r0 = PARTICLE_RADIUS;
        const float h  = KERNEL_H;
        float C  = 0.05f;
        float vol = r0 * r0 * r0;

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
                velocidades[i][j] = mechon[i].particulas[j].V + C * vol * sum;
            }
        }

        for (size_t i = 0; i < mechon.size(); ++i) {
            for (size_t j = 0; j < mechon[i].particulas.size(); ++j) {
                mechon[i].particulas[j].V = velocidades[i][j];
            }
        }
    }
}

void paso12(std::vector<t_mechon> &mechon, const float &d, GlobalSpatialHash &grid,
            const std::vector<std::vector<int>> &neighbors, const float &dt) {
    (void)d;

    {
        ZoneScopedN("Paso12")
        const float r0 = PARTICLE_RADIUS;
        const float h  = KERNEL_H;
        float vol   = r0 * r0 * r0;
        float Kcorr = 1e-5f;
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
                        if (ref.strandIdx == static_cast<int>(i) &&
                                                std::abs(ref.localIdx - static_cast<int>(j)) <= 2) continue;
                        const t_particula& nodoJ = mechon[ref.strandIdx].particulas[ref.localIdx];

                        Vec3 dist = mechon[i].particulas[j].X - nodoJ.X;
                        float distLen = glm::length(dist);
                        sumC += W(distLen, h);

                        Vec3 aux = gradientW(dist, h);
                        sumG += aux;

                        Vec3 aux2 = -(float)std::pow(r0, 3) * aux;
                        sumS += glm::dot(aux2, aux2);
                    }

                    float Ci = vol * sumC - 1.0f;
                    if (Ci > 0.0f) {
                        Vec3 Gi = vol * sumG;
                        float Sgrad = glm::dot(Gi, Gi) + sumS;
                        float ep = 1000.0f;
                        mechon[i].particulas[j].lambda = -(Ci / (Sgrad + ep));
                    } else {
                        mechon[i].particulas[j].lambda = 0.0f;
                    }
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
                        if (ref.strandIdx == static_cast<int>(i) &&
                                                std::abs(ref.localIdx - static_cast<int>(j)) <= 2) continue;
                        const t_particula& nodoJ = mechon[ref.strandIdx].particulas[ref.localIdx];

                        Vec3 dist = mechon[i].particulas[j].X - nodoJ.X;
                        float distLen = glm::length(dist);
                        float lamI = mechon[i].particulas[j].lambda;
                        float lamJ = nodoJ.lambda;
                        if (lamI == 0.0f && lamJ == 0.0f) continue;
                        float ratio = (wDq > 1e-12f) ? (W(distLen, h) / wDq) : 0.0f;
                        float Scorr = -Kcorr * std::pow(ratio, n);
                        sum += (lamI + lamJ + Scorr) * gradientW(dist, h);
                    }
                    deltaX[i][j] = (float)std::pow(r0, 3) * sum;
                }
            }

            // Aplicar desplazamientos y restaurar inextensibilidad en cada iteración k
            for (size_t i = 0; i < mechon.size(); ++i) {
                for (size_t j = 0; j < mechon[i].particulas.size(); ++j) {
                    mechon[i].particulas[j].X += deltaX[i][j];
                }
                paso10(mechon[i], dt, false);
            }
        }
    }
}

void distanciaSegmentos(const Vec3 &x1, const Vec3 &x2, const Vec3 &x3, const Vec3 &x4, float &s, float &t, Vec3 &n, float &d) {
    Vec3 d1 = x2 - x1;
    Vec3 d2 = x4 - x3;
    Vec3 r  = x1 - x3;

    float a = glm::dot(d1, d1);
    float b = glm::dot(d1, d2);
    float c = glm::dot(d1, r);
    float e = glm::dot(d2, d2);
    float f = glm::dot(d2, r);

    if (a <= 1e-12f && e <= 1e-12f) {
        s = t = 0.0f;
    } else if (a <= 1e-12f) {
        s = 0.0f;
        t = std::clamp(f / e, 0.0f, 1.0f);
    } else if (e <= 1e-12f) {
        t = 0.0f;
        s = std::clamp(-c / a, 0.0f, 1.0f);
    } else {
        float denom = a * e - b * b;
        s = (denom > 1e-12f) ? std::clamp((b * f - c * e) / denom, 0.0f, 1.0f) : 0.0f;

        float tnom = b * s + f;
        if (tnom < 0.0f) {
            t = 0.0f;
            s = std::clamp(-c / a, 0.0f, 1.0f);
        } else if (tnom > e) {
            t = 1.0f;
            s = std::clamp((b - c) / a, 0.0f, 1.0f);
        } else {
            t = tnom / e;
        }
    }

    Vec3 Ca = x1 + s * d1;
    Vec3 Cb = x3 + t * d2;
    n = Ca - Cb;
    d = glm::length(n);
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

void paso10(t_mechon &mechon, const float &dt, const bool &actualizarVel) {
    {
        ZoneScopedN("Paso10");
        std::vector<Vec3> Xanterior(mechon.particulas.size());
        for (size_t i = 0; i < mechon.particulas.size(); ++i) {
            Xanterior[i] = mechon.particulas[i].X;
        }

        for (int iter = 0; iter < 8; ++iter) {
            // 1. Muelles de borde consecutivos (mantiene unidas las partículas virtuales)
            for (size_t i = 0; i < mechon.particulas.size() - 1; ++i) {
                Vec3 r = mechon.particulas[i + 1].X - mechon.particulas[i].X;
                float d = glm::length(r);
                if (d <= 1e-6f) continue;

                float lReposo = mechon.muelles[i].longitudReposo;
                if (std::abs(d - lReposo) / lReposo <= EOFFSET) continue;

                float wSum = mechon.particulas[i].nu + mechon.particulas[i + 1].nu;
                if (wSum == 0.0f) continue;

                float C = d - lReposo;
                Vec3 despUni = (-C / wSum) * (r / d);

                mechon.particulas[i].X     -= mechon.particulas[i].nu * despUni;
                mechon.particulas[i + 1].X += mechon.particulas[i + 1].nu * despUni;
            }

            // 2. Proyección directa entre partículas reales consecutivas (evita estiramiento/plegado)
            for (size_t i = 0; i < mechon.particulas.size(); ++i) {
                int j = mechon.particulas[i].sigReal;
                if (j < 0 || j == static_cast<int>(i) + 1) continue;

                Vec3 r = mechon.particulas[j].X - mechon.particulas[i].X;
                float d = glm::length(r);
                if (d <= 1e-6f) continue;

                float lReposo = mechon.longitudSegmentoReal;
                if (std::abs(d - lReposo) / lReposo <= EOFFSET) continue;

                float wSum = mechon.particulas[i].nu + mechon.particulas[j].nu;
                if (wSum == 0.0f) continue;

                float C = d - lReposo;
                Vec3 despUni = (-C / wSum) * (r / d);

                mechon.particulas[i].X -= mechon.particulas[i].nu * despUni;
                mechon.particulas[j].X += mechon.particulas[j].nu * despUni;
            }
        }

        if (actualizarVel) {
            for (size_t i = 1; i < mechon.particulas.size(); ++i) {
                if (mechon.particulas[i].nu > 0.0f) {
                    mechon.particulas[i].V += (mechon.particulas[i].X - Xanterior[i]) / dt;
                }
            }
        }
    }
}

void strandDynamicsIntegration(const float &dt, t_mechon &mechon, const Vec3 &fuerzaViento) {
    {
        ZoneScopedN("StrandDynamicsItegration")
        auto& A = mechon.A;

        A.limpiar();

        for (size_t i = 0; i < mechon.particulas.size(); ++i) {
            if (mechon.particulas[i].nu > 0.0f) {
                A(i, i) = (1.0f + dt * AMORTIGUAMIENTO_AIRE) * matrixIdentidad();
                Vec3 aExterna = Vec3(0.0f, -9.81f, 0.0f) + fuerzaViento;
                mechon.b[i] = mechon.particulas[i].V + aExterna * dt;
            } else {
                A(i, i) = matrixIdentidad();
                mechon.b[i] = Vec3(0.0f);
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
        {
            ZoneScopedN("LU")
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
    }
}

void GlobalSpatialHash::init(const t_melena& melena, float cellSize) {
    invCellSize_ = 1.0f / cellSize;
    numMechones_ = melena.numMechones;
    totalParticles_ = melena.totalParticulas;

    // Potencia de 2 >= 2 * totalParticles_ para sustituir '%' por '& tableMask_'
    const std::size_t minSize = std::max<std::size_t>(2, static_cast<std::size_t>(totalParticles_) * 2);
    tableSize_ = 1;
    while (tableSize_ < minSize) tableSize_ <<= 1;
    tableMask_ = tableSize_ - 1;

    cellCount_.resize(tableSize_);
    cellStart_.resize(tableSize_ + 1);
    writeCursor_.resize(tableSize_);

    particleBucket_.resize(totalParticles_);
    particleKey_.resize(totalParticles_);

    sortedGid_.resize(totalParticles_);
    sortedKey_.resize(totalParticles_);
    sortedPosX_.resize(totalParticles_);
    sortedPosY_.resize(totalParticles_);
    sortedPosZ_.resize(totalParticles_);
}

void GlobalSpatialHash::build(const t_melena& melena, float cellSize, bool ignorarVirtuales) {
    invCellSize_ = 1.0f / cellSize;
    build(melena, ignorarVirtuales);
}

void GlobalSpatialHash::build(const t_melena& melena, bool ignorarVirtuales) {
    ZoneScopedN("BuildGSH");

    std::fill(cellCount_.begin(), cellCount_.end(), 0);

    const float* px = melena.posX.data();
    const float* py = melena.posY.data();
    const float* pz = melena.posZ.data();
    const uint8_t* virt = melena.virt.data();

    // Paso 1: Calcular celda, clave 64-bit, hash e histograma (lectura lineal 100% secuencial)
    for (int gid = 0; gid < totalParticles_; ++gid) {
        if (ignorarVirtuales && virt[gid]) {
            particleBucket_[gid] = -1;
            continue;
        }

        const int gx = coordToCell(px[gid]);
        const int gy = coordToCell(py[gid]);
        const int gz = coordToCell(pz[gid]);

        const int bucket = static_cast<int>(hashCoords(gx, gy, gz));
        particleBucket_[gid] = bucket;
        particleKey_[gid] = packCellKey(gx, gy, gz);
        cellCount_[bucket]++;
    }

    // Paso 2: Exclusive Prefix Sum -> inicio de cada bucket
    int offset = 0;
    for (std::size_t b = 0; b < tableSize_; ++b) {
        cellStart_[b] = offset;
        writeCursor_[b] = offset;
        offset += cellCount_[b];
    }
    cellStart_[tableSize_] = offset;

    // Paso 3: Scatter -> dejar cada bucket contiguo en memoria (SoA)
    for (int gid = 0; gid < totalParticles_; ++gid) {
        const int bucket = particleBucket_[gid];
        if (bucket < 0) continue;

        const int dst = writeCursor_[bucket]++;
        sortedGid_[dst]  = gid;
        sortedKey_[dst]  = particleKey_[gid];
        sortedPosX_[dst] = px[gid];
        sortedPosY_[dst] = py[gid];
        sortedPosZ_[dst] = pz[gid];
    }
}

void GlobalSpatialHash::queryNeighbors(const t_melena& melena,
                                       int selfGid,
                                       float radius,
                                       std::vector<int>& outGlobalNeighbors,
                                       bool ignorarVirtuales) const {
    ZoneScopedN("QueryNeighbors");
    outGlobalNeighbors.clear();

    if (ignorarVirtuales && melena.virt[selfGid]) return;

    const float px = melena.posX[selfGid];
    const float py = melena.posY[selfGid];
    const float pz = melena.posZ[selfGid];
    const float radiusSq = radius * radius;

    const int minX = coordToCell(px - radius), maxX = coordToCell(px + radius);
    const int minY = coordToCell(py - radius), maxY = coordToCell(py + radius);
    const int minZ = coordToCell(pz - radius), maxZ = coordToCell(pz + radius);

    const int* cellStart = cellStart_.data();
    const int* sortedGid = sortedGid_.data();
    const uint64_t* sortedKey = sortedKey_.data();
    const float* sx = sortedPosX_.data();
    const float* sy = sortedPosY_.data();
    const float* sz = sortedPosZ_.data();

    for (int gx = minX; gx <= maxX; ++gx) {
        const uint32_t hx = static_cast<uint32_t>(gx) * 73856093u;
        const uint64_t kx = (static_cast<uint64_t>(gx + CELL_KEY_BIAS) & CELL_KEY_MASK) << 42;

        for (int gy = minY; gy <= maxY; ++gy) {
            const uint32_t hxy = hx ^ (static_cast<uint32_t>(gy) * 19349663u);
            const uint64_t kxy = kx | ((static_cast<uint64_t>(gy + CELL_KEY_BIAS) & CELL_KEY_MASK) << 21);

            for (int gz = minZ; gz <= maxZ; ++gz) {
                const std::size_t bucket =
                    static_cast<std::size_t>(hxy ^ (static_cast<uint32_t>(gz) * 83492791u)) & tableMask_;

                const int start = cellStart[bucket];
                const int end   = cellStart[bucket + 1];
                if (start == end) continue; // Bucket vacío: evita calcular clave y entrar al bucle

                const uint64_t targetKey =
                    kxy | (static_cast<uint64_t>(gz + CELL_KEY_BIAS) & CELL_KEY_MASK);

                // Recorrido 100% secuencial en memoria, sin pointer chasing
                for (int k = start; k < end; ++k) {
                    if (sortedKey[k] != targetKey) continue;

                    const float dx = px - sx[k];
                    const float dy = py - sy[k];
                    const float dz = pz - sz[k];

                    if (dx * dx + dy * dy + dz * dz < radiusSq) {
                        const int j = sortedGid[k];
                        if (j != selfGid) {
                            outGlobalNeighbors.push_back(j);
                        }
                    }
                }
            }
        }
    }
}
