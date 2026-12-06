#include "pelo.h"
#include "glm/matrix.hpp"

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

void simulacion(std::vector<t_mechon> &mechon) {

}

void strandDynamicsIntegration(float dt, t_mechon mechon) {
    Vec3 f; //No sabemos que es esto. Es la suma de las fuerzas

    auto& A = mechon.A;

    A.limpiar();

    for (int i = 0; i < mechon.particulas.size(); ++i) {
        A(i,i) = (1.0f + dt * mechon.particulas[i].nu * AMORTIGUAMIENTO_AIRE) * matrixIdentidad();

        for (int j = 0; j < 3; ++j) {
            mechon.b[i][j] = mechon.particulas[i].V[j] + mechon.particulas[i].nu * dt * f[j];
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
    std::vector<Vec3> v(m);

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
        v[i] = vi;
    }
}
