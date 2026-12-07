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

#define AMORTIGUAMIENTO_AIRE 0.5f

#define EOFFSET 0.005f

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

//Para borrar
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
    //Vector b
    std::vector<Vec3> b;
    //Matriz heptadiagonal (A en el papaer)
    MatrizHeptadiagonal A;



    std::vector<Vec3> getPositions() {
        std::vector<Vec3> sol(m);

        for (int i = 0; i < m; ++i) {
            sol[i] = particulas[i].X;
        }
        return sol;
    }
};


void simulacion(std::vector<t_mechon> &mechon, const int &numMechones, const int &particulasPorMechon, const float &dt);

constexpr Mat3 matrixIdentidad() { //Constexpr evalúa una funcion o expresion en tiempo de compilación y la calcula al compilar (A veces hace milagros)
    return Mat3(1,0,0,0,1,0,0,0,1);
}

Mat3 transponerDosVectores(const Vec3 &a);

void paso10(t_mechon &mechon, const float &dt);

void paso12(t_mechon &mechon, const float &d);

float W(const float &r, const float &h);

Vec3 gradientW(const Vec3 &r, const float &h);

void strandDynamicsIntegration(const float &dt, t_mechon &mechon);

#endif
