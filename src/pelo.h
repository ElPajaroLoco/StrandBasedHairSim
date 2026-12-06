#ifndef PELO_H
#define PELO_H

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include <iostream>
#include <glad/glad.h>
#include <GLFW/glfw3.h>
#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/gtc/type_ptr.hpp>

//Offet para la particula virtual
#define Doffset 12

using Vec3 = glm::vec3;
using Mat3 = glm::mat3;
using Mat4 = glm::mat4;

struct MatrizHeptadiagonal {
    std::vector<std::array<Mat3, 7>> filas;

    void resize(int m) {
        filas.resize(m);
    }

    int size() const {
        return static_cast<int>(filas.size());
    }

    void limpiar() {
        for (auto& fila : filas) {
            fila.fill(Mat3(0.0f));
        }
    }

    // Acceso directo A(fila, col)
    Mat3& operator()(int fila, int col) {
        int offset = col - fila;
        assert(fila >= 0 && fila < size());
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

struct t_particula {
    //Posicion de la particula
    Vec3 X;
    //Velocidad de la particula
    Vec3 V;
    //Distancia a la siguiente particula
    Vec3 e;
    //Perpendicular de e. u = ex(1,0,0) o u = ex(0,1,0)
    Vec3 u;
    //U unitario
    Vec3 uUnitario;
    //0 si esta pegada al cuero cabelludo, 1/m si la raiz esta pegada a la cabeza, int en otro caso
    float nu;
    //Indicca si la particula es virtual
    bool virt;
};


struct t_matriz7 {
    //Para cada particula guarda 7 bloques desde el -3 al +3
    std::array<Mat3, 7> bloques;
    //Vector b del sistema A * v = b
    std::vector<Vec3> b;
};

struct t_muelle {
    //indices inicial y final
    int idxI, idxF;
    //longitud en reposo (l = ||xj - xi||)
    float longitudReposo;
    //constante de elasticidad
    float K;
};

struct t_mechon {
    //num_particulas
    int m;
    //Lista de particulas
    std::vector<t_particula> particulas;
    //Lista de muelles
    std::vector<t_muelle> muelles;

    std::vector<Vec3> b;

    MatrizHeptadiagonal A;
};

#define AMORTIGUAMIENTO_AIRE 10


void simulacion(std::vector<t_mechon> &mechon);

constexpr Mat3 matrixIdentidad() {
    return Mat3(1,0,0,0,1,0,0,0,1);
}

Mat3 transponerDosVectores(Vec3 a);

void strandDynamicsIntegration(float dt, t_mechon mechon);

#endif
