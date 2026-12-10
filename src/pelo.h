#ifndef PELO_H
#define PELO_H

#include <array>
#include <cmath>
#include <vector>
#include <glad/glad.h>
#include <GLFW/glfw3.h>
#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/gtc/type_ptr.hpp>
#include <cstdint>
#include <cstddef>
#include <cassert>

#define AMORTIGUAMIENTO_AIRE 1.5f
#define MAX_COLS 16
#define EOFFSET 0.005f
#define PARTICLE_RADIUS 0.004f
#define KERNEL_H (3.0f * PARTICLE_RADIUS)

using Vec3 = glm::vec3;
using Mat3 = glm::mat3;
using Mat4 = glm::mat4;

struct MatrizHeptadiagonal {
    std::vector<std::array<Mat3, 7>> filas;

    void resize(int m) {
        filas.resize(m);
    }

    int size() const { //Const indica que no modifica nada de la estructura, evita modificaciones accidentales
        return static_cast<int>(filas.size()); //Static cast hace el casteo en compilación
    }

    void limpiar() {
        for (auto& fila : filas) {
            fila.fill(Mat3(0.0f));
        }
    }

    // Acceso directo A(fila, col) Usado para reordenar la matriz y aprovechar las matrices de 0
    Mat3& operator()(int fila, int col) {
        int offset = col - fila;
        assert(fila >= 0 && fila < size()); //assert solo se activa en debug, asi evitamos comapraciones en ejecucion
        assert(offset >= -3 && offset <= 3);
        return filas[fila][3 + offset];
    }

    const Mat3& operator()(int fila, int col) const {
        int offset = col - fila;
        assert(fila >= 0 && fila < size());
        assert(offset >= -3 && offset <= 3);
        return filas[fila][3 + offset];
    }
};

constexpr Mat3 matrixIdentidad() { //Constexpr evalúa una funcion o expresion en tiempo de compilación y la calcula al compilar (A veces hace milagros)
    return Mat3(1,0,0,0,1,0,0,0,1);
}

struct aux14 {
    float s, t, d;
    Vec3 n;
};

struct t_parejaColision {
    int sB;
    int j;
};

using CollisionBuffer = std::vector<std::vector<std::vector<t_parejaColision>>>;

struct t_colisionador {
    bool activo = true;
    Vec3 centro = Vec3(0.0f);
    Vec3 velocidad = Vec3(0.0f);
    float radio = 0.1f;
    float friccion = 0.35f;
};

//Sobrcarga de operadores para multiplicar una matriz por un escalar
//Mat3 operator*(const Mat3 &mat, const float &a);

Mat3 transponerDosVectores(const Vec3 &a);
//
// //Estructura de una partícula
// struct t_particula {
//     //Posicion de la particula
//     Vec3 X;
//     //Velocidad de la particula
//     Vec3 V;
//     //0 si esta pegada al cuero cabelludo, 1/m si la raiz esta pegada a la cabeza, int en otro caso
//     float nu;
//     //Indica si la particula es virtual
//     bool virt = false;
//     //Lambda
//     float lambda = 0.0f;
//     //Índices de la partícula real anterior y siguiente en el mismo mechón (-1 si no existe)
//     int prevReal = -1;
//     int sigReal = -1;
// };
//
// //Estructura de un muelle
// struct t_muelle {
//     //indices inicial y final
//     int idxI, idxF;
//     //longitud en reposo (l = ||xj - xi||)
//     float longitudReposo;
//     //constante de elasticidad
//     float K;
// };
//
// //Estructura de un mechón (pelo)
// struct t_mechon {
//     //num_particulas
//     //int m;
//     // Longitud en reposo entre dos partículas reales consecutivas
//     float longitudSegmentoReal = 0.015f;
//     //Lista de particulas
//     std::vector<t_particula> particulas;
//     //Lista de muelles
//     std::vector<t_muelle> muelles;
//     //Vector b
//     std::vector<Vec3> b;
//     //Matriz heptadiagonal (A en el papaer)
//     MatrizHeptadiagonal A;
//
//
//
//     std::vector<Vec3> getPositions() {
//         std::vector<Vec3> sol(particulas.size());
//
//         for (int i = 0; i < particulas.size(); ++i) {
//             sol[i] = particulas[i].X;
//         }
//         return sol;
//     }
// };

struct t_melena {
    int numMechones;
    int totalParticulas;
    int particulasPorMechon;

    std::vector<float> longitudSegmentoReal; // tamaño numMechones

    // Arrays globales de partículas (tamaño totalParticulas)
    std::vector<float> posX, posY, posZ;
    std::vector<float> velX, velY, velZ;
    std::vector<float> nu;
    std::vector<float> lambda;
    std::vector<uint8_t> virt;    // Mejor uint8_t que std::vector<bool> (que es bitset)
    std::vector<int> strandId;    // A qué mechón pertenece cada gid
    std::vector<int> prevReal;    // Ya en índice GLOBAL (-1 si no existe)
    std::vector<int> sigReal;     // Ya en índice GLOBAL (-1 si no existe)

    // Muelles aplanados (con offset por mechón)
    std::vector<int> muelleOffset;
    std::vector<int> muelleIdxI, muelleIdxF; // Índices globales o locales
    std::vector<float> muelleLReposo;
    std::vector<float> muelleK;

    // Sistema lineal de strandDynamicsIntegration (tamaño totalParticulas)
    std::vector<float> bX, bY, bZ;
    // Matriz heptadiagonal plana: 7 bloques Mat3 (o 63 floats SoA) por partícula
    std::vector<Mat3> A; // tamaño totalParticulas * 7
};

struct CellCoord {
    int x, y, z;
};

struct ParticleRef {
    int strandIdx; // Índice del mechón
    int localIdx;  // Índice de la partícula dentro del mechón
};

//Hash map de proximidad espacial
class GlobalSpatialHash {
public:
    void init(const t_melena& melena, float cellSize);

    void build(const t_melena& melena, float cellSize, bool ignorarVirtuales = true);
    void build(const t_melena& melena, bool ignorarVirtuales = true);

    // Consulta directa por índice global gid (la más rápida con t_melena)
    void queryNeighbors(const t_melena& melena,
                        int selfGid,
                        float radius,
                        std::vector<int>& outGlobalNeighbors,
                        bool ignorarVirtuales = true) const;

    // Sobrecarga de conveniencia si aún pasas (mechonIdx, localIdx)
    inline void queryNeighbors(const t_melena& melena,
                               int mechonIdx,
                               int localIdx,
                               float radius,
                               std::vector<int>& outGlobalNeighbors,
                               bool ignorarVirtuales = true) const {
        queryNeighbors(melena, toGlobalIndex(mechonIdx, localIdx), radius, outGlobalNeighbors, ignorarVirtuales);
    }

    // Indexación transpuesta: gid = localIdx * numMechones + mechonIdx
    inline int toGlobalIndex(int mechonIdx, int localIdx) const {
        return localIdx * numMechones_ + mechonIdx;
    }

    inline int totalParticles() const {
        return totalParticles_;
    }

private:
    static constexpr int CELL_KEY_BIAS = 1 << 20;
    static constexpr uint64_t CELL_KEY_MASK = 0x1FFFFFull; // 21 bits por eje (±1 millón de celdas)

    float invCellSize_ = 1.0f;
    int numMechones_ = 0;
    int totalParticles_ = 0;
    std::size_t tableSize_ = 2;
    std::size_t tableMask_ = 1;

    // Estructuras de Counting Sort (tamaño tableSize_ / tableSize_ + 1)
    std::vector<int> cellCount_;
    std::vector<int> cellStart_;   // Bucket b ocupa [cellStart_[b], cellStart_[b + 1])
    std::vector<int> writeCursor_;

    // Buffers intermedios de build() (tamaño totalParticles_)
    std::vector<int> particleBucket_;
    std::vector<uint64_t> particleKey_;

    // Datos ordenados contiguamente por bucket en SoA (tamaño totalParticles_)
    std::vector<int> sortedGid_;
    std::vector<uint64_t> sortedKey_;
    std::vector<float> sortedPosX_;
    std::vector<float> sortedPosY_;
    std::vector<float> sortedPosZ_;

    inline int coordToCell(float coord) const {
        const float scaled = coord * invCellSize_;
        const int xi = static_cast<int>(scaled);
        return (scaled < static_cast<float>(xi)) ? (xi - 1) : xi;
    }

    inline std::size_t hashCoords(int gx, int gy, int gz) const {
        const uint32_t h = (static_cast<uint32_t>(gx) * 73856093u) ^
                           (static_cast<uint32_t>(gy) * 19349663u) ^
                           (static_cast<uint32_t>(gz) * 83492791u);
        return static_cast<std::size_t>(h) & tableMask_;
    }

    inline static uint64_t packCellKey(int gx, int gy, int gz) {
        return ((static_cast<uint64_t>(gx + CELL_KEY_BIAS) & CELL_KEY_MASK) << 42) |
               ((static_cast<uint64_t>(gy + CELL_KEY_BIAS) & CELL_KEY_MASK) << 21) |
                (static_cast<uint64_t>(gz + CELL_KEY_BIAS) & CELL_KEY_MASK);
    }
};

//Simulación principal del pelo
void simulacion(std::vector<t_mechon> &mechon,
                const int &numMechones,
                const int &particulasPorMechon,
                const float &dt,
                GlobalSpatialHash &grid,
                const Vec3 &fuerzaViento,
                const std::vector<t_colisionador> &colisionadores,
                CollisionBuffer &buffer);

void paso14_19(std::vector<t_mechon> &mechon,
               GlobalSpatialHash &grid,
               const std::vector<t_colisionador> &colisionadores,
               CollisionBuffer &buffer,
               const float &dt);

void strandDynamicsIntegration(const float &dt, t_mechon &mechon, const Vec3 &fuerzaViento);

void paso10(t_mechon &mechon, const float &dt, const bool &actualizarVel);

void paso12(std::vector<t_mechon> &mechon, const float &d, GlobalSpatialHash &grid, const std::vector<std::vector<int>> &neighbors, const float &dt);

void paso13(std::vector<t_mechon> &mechon, const std::vector<std::vector<int>> &neighbors, GlobalSpatialHash &grid);

float W(const float &r, const float &h);

Vec3 gradientW(const Vec3 &r, const float &h);

void distanciaSegmentos(const Vec3 &x1, const Vec3 &x2, const Vec3 &x3, const Vec3 &x4, float &s, float &t, Vec3 &n, float &d);
#endif
