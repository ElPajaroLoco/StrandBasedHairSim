#include "pelo.h"
#include <tracy/Tracy.hpp>
#include <tracy/TracyOpenGL.hpp>
#include <string>
#include <iostream>

struct t_viento {
    bool activo = false;
    float anguloRad = 0.0f;
    Vec3 direccion = Vec3(1.0f, 0.0f, 0.0f);
    float intensidad = 5.0f;

    Vec3 obtenerVector() const {
        return activo ? (direccion * intensidad) : Vec3(0.0f);
    }
};

struct t_esferaColision {
    bool activo = true;
    bool movimientoAuto = false;
    Vec3 centro = Vec3(0.65f, 0.05f, 0.0f);
    Vec3 velocidad = Vec3(0.0f);
    float radio = 0.14f;
    float friccion = 0.35f;
};

struct SimConfig {
    int numMechones = 200;
    int particulasPorMechon = 50;  // Más nodos -> melena de ~0.46 m con segmentos cortos
    float longitudSegmento = 0.015f;
    int subdivRender = 3;          // Subsegmentos Catmull-Rom entre cada par de partículas reales
};

struct HairSystem {
    SimConfig config;
    t_melena melena;

    // Inicialización (una sola vez al crear la escena)
    float r0 = PARTICLE_RADIUS;  // Radio de partícula (ajusta según tu escala)
    float h  = KERNEL_H;         // Radio de soporte del kernel
    float cellSize = 1.5f * h;   // Tamaño de celda del paper

    GlobalSpatialHash grid;

    CollisionBuffer collisionBuffer;

    t_esferaColision cabeza;
    t_esferaColision objetoColision;
    t_viento viento;

    // Buffers planos para subir a GPU
    std::vector<Vec3> renderLinePositions;
    std::vector<unsigned int> renderLineIndices;
    std::vector<Vec3> renderVirtualPositions;

    static Vec3 calcularPerpendicularU(const Vec3& e) {
        Vec3 ref = (std::abs(e.x) < 0.9f) ? Vec3(1.0f, 0.0f, 0.0f) : Vec3(0.0f, 1.0f, 0.0f);
        return glm::cross(e, ref);
    }

    void init() {
        // Cabeza (fija)
        cabeza.activo = true;
        cabeza.centro = Vec3(0.0f, 0.25f, 0.0f);
        cabeza.radio = 0.35f;
        cabeza.velocidad = Vec3(0.0f);

        // Objeto movil para colisionar con el pelo
        objetoColision.activo = true;
        objetoColision.movimientoAuto = false;
        objetoColision.centro = Vec3(0.65f, 0.05f, 0.0f);
        objetoColision.radio = 0.14f;
        objetoColision.velocidad = Vec3(0.0f);

        // Viento inicial
        viento.activo = false;
        viento.anguloRad = 0.0f;
        viento.direccion = Vec3(1.0f, 0.0f, 0.0f);
        viento.intensidad = 5.0f;

        collisionBuffer.clear();

        // Buffer temporal local para no depender de t_particula ni t_mechon
        struct TempParticula {
            Vec3 X;
            float nu;
            uint8_t virt;
        };

        const int numMechones = config.numMechones;
        const int N = config.particulasPorMechon;
        const float dOffset = 0.25f * config.longitudSegmento;

        std::vector<std::vector<TempParticula>> tempMechones(numMechones);

        for (int idxM = 0; idxM < numMechones; ++idxM) {
            float uDist = (idxM + 0.5f) / static_cast<float>(numMechones);
            float phi = std::acos(1.0f - 0.65f * uDist);
            float theta = idxM * 2.39996323f;

            Vec3 normal = glm::normalize(Vec3(
                std::sin(phi) * std::cos(theta),
                std::cos(phi),
                std::sin(phi) * std::sin(theta)
            ));

            // Nace fuera del radio seguro y sale hacia fuera sin atravesar la esfera
            Vec3 root = cabeza.centro + normal * (cabeza.radio + r0);
            Vec3 down(0.0f, -1.0f, 0.0f);
            Vec3 surfTan = down - glm::dot(down, normal) * normal;
            Vec3 tangent = (glm::length(surfTan) > 1e-4f)
                ? glm::normalize(glm::normalize(surfTan) + 0.35f * normal)
                : normal;

            // 1. Generar partículas reales iniciales
            std::vector<TempParticula> reales(N);
            for (int i = 0; i < N; ++i) {
                reales[i].X = root + tangent * (i * config.longitudSegmento);
                reales[i].nu = (i == 0) ? 0.0f : 10000.0f;
                reales[i].virt = 0;
            }

            // 2. Insertar partículas virtuales en tramos rectos
            auto& parts = tempMechones[idxM];
            parts.reserve(2 * N);
            for (int k = 0; k < N; ++k) {
                parts.push_back(reales[k]);

                if (k < N - 2) {
                    Vec3 eK  = reales[k + 1].X - reales[k].X;
                    Vec3 eK1 = reales[k + 2].X - reales[k + 1].X;

                    if (glm::length(glm::cross(eK, eK1)) < 1e-5f) {
                        Vec3 uVec = calcularPerpendicularU(eK);
                        float uLen = glm::length(uVec);
                        Vec3 uUnit = (uLen > 1e-6f) ? (uVec / uLen) : Vec3(0.0f, 1.0f, 0.0f);

                        TempParticula pVirt;
                        pVirt.X = 0.5f * (reales[k].X + reales[k + 1].X) + dOffset * uUnit;
                        pVirt.nu = 10000.0f;
                        pVirt.virt = 1;
                        parts.push_back(pVirt);
                    }
                }
            }
        }

        // Reservar t_melena con disposición por nivel / transpuesta: gid = p * numMechones + s
        const int M = (numMechones > 0) ? static_cast<int>(tempMechones[0].size()) : 0;
        const int totalParticulas = numMechones * M;

        melena.numMechones = numMechones;
        melena.particulasPorMechon = M;
        melena.totalParticulas = totalParticulas;

        melena.longitudSegmentoReal.assign(numMechones, config.longitudSegmento);

        melena.posX.assign(totalParticulas, 0.0f);
        melena.posY.assign(totalParticulas, 0.0f);
        melena.posZ.assign(totalParticulas, 0.0f);
        melena.velX.assign(totalParticulas, 0.0f);
        melena.velY.assign(totalParticulas, 0.0f);
        melena.velZ.assign(totalParticulas, 0.0f);
        melena.nu.assign(totalParticulas, 0.0f);
        melena.lambda.assign(totalParticulas, 0.0f);
        melena.virt.assign(totalParticulas, 0);
        melena.strandId.assign(totalParticulas, 0);
        melena.prevReal.assign(totalParticulas, -1);
        melena.sigReal.assign(totalParticulas, -1);

        melena.bX.assign(totalParticulas, 0.0f);
        melena.bY.assign(totalParticulas, 0.0f);
        melena.bZ.assign(totalParticulas, 0.0f);
        melena.A.assign(totalParticulas * 7, Mat3(0.0f));

        melena.muelleOffset.assign(numMechones + 1, 0);
        melena.muelleIdxI.clear();
        melena.muelleIdxF.clear();
        melena.muelleLReposo.clear();
        melena.muelleK.clear();

        auto gid = [numMechones](int p, int s) -> int {
            return p * numMechones + s;
        };

        const float kBorde   = 20000.0f * 0.0001f; // 2.0f
        const float kFlexion = 10000.0f * 0.0001f; // 1.0f
        const float kTorsion = 10000.0f * 0.0001f; // 1.0f

        for (int idxM = 0; idxM < numMechones; ++idxM) {
            const auto& parts = tempMechones[idxM];
            assert(static_cast<int>(parts.size()) == M);

            // Volcar partículas en orden transpuesto y enlazar reales consecutivas en índice GLOBAL
            int ultimoRealGid = -1;
            for (int p = 0; p < M; ++p) {
                int g = gid(p, idxM);
                melena.posX[g] = parts[p].X.x;
                melena.posY[g] = parts[p].X.y;
                melena.posZ[g] = parts[p].X.z;
                melena.nu[g] = parts[p].nu;
                melena.virt[g] = parts[p].virt;
                melena.strandId[g] = idxM;

                if (!parts[p].virt) {
                    if (ultimoRealGid >= 0) {
                        melena.sigReal[ultimoRealGid] = g;
                        melena.prevReal[g] = ultimoRealGid;
                    }
                    ultimoRealGid = g;
                }
            }

            // 3. Conectar muelles de Borde, Flexión y Torsión sin duplicados (índices locales 0..M-1)
            const int inicioMuelles = static_cast<int>(melena.muelleIdxI.size());
            melena.muelleOffset[idxM] = inicioMuelles;

            auto agregarMuelle = [&](int idxI, int idxF, float kVal) {
                if (idxI < 0 || idxF >= M) return;
                for (size_t m = inicioMuelles; m < melena.muelleIdxI.size(); ++m) {
                    if ((melena.muelleIdxI[m] == idxI && melena.muelleIdxF[m] == idxF) ||
                        (melena.muelleIdxI[m] == idxF && melena.muelleIdxF[m] == idxI)) {
                        melena.muelleK[m] += kVal;
                        return;
                    }
                }
                melena.muelleIdxI.push_back(idxI);
                melena.muelleIdxF.push_back(idxF);
                melena.muelleLReposo.push_back(glm::length(parts[idxF].X - parts[idxI].X));
                melena.muelleK.push_back(kVal);
            };

            for (int i = 0; i < M - 1; ++i) agregarMuelle(i, i + 1, kBorde);
            for (int i = 0; i < M - 2; ++i) agregarMuelle(i, i + 2, kFlexion);
            for (int i = 0; i < M - 3; ++i) agregarMuelle(i, i + 3, kTorsion);

            melena.muelleOffset[idxM + 1] = static_cast<int>(melena.muelleIdxI.size());
        }

        grid.init(melena, 1.5f * h);
        syncRenderBuffers();
    }

    static Vec3 catmullRom(const Vec3& p0, const Vec3& p1, const Vec3& p2, const Vec3& p3, float t) {
        float t2 = t * t;
        float t3 = t2 * t;
        return 0.5f * (
            (2.0f * p1) +
            (-p0 + p2) * t +
            (2.0f * p0 - 5.0f * p1 + 4.0f * p2 - p3) * t2 +
            (-p0 + 3.0f * p1 - 3.0f * p2 + p3) * t3
        );
    }

    // Separa particulas reales y virtuales, suavizando las hebras con Catmull-Rom
    void syncRenderBuffers() {
        renderLinePositions.clear();
        renderLineIndices.clear();
        renderVirtualPositions.clear();

        int subdiv = std::max(1, config.subdivRender);
        std::vector<Vec3> reales;
        reales.reserve(melena.particulasPorMechon);

        for (int s = 0; s < melena.numMechones; ++s) {
            reales.clear();
            for (int p = 0; p < melena.particulasPorMechon; ++p) {
                int g = p * melena.numMechones + s;
                Vec3 pos(melena.posX[g], melena.posY[g], melena.posZ[g]);
                if (melena.virt[g]) {
                    renderVirtualPositions.push_back(pos);
                } else {
                    reales.push_back(pos);
                }
            }

            size_t n = reales.size();
            if (n < 2) continue;

            unsigned int prevIdx = static_cast<unsigned int>(renderLinePositions.size());
            renderLinePositions.push_back(reales[0]);

            for (size_t i = 0; i + 1 < n; ++i) {
                const Vec3& p0 = (i > 0) ? reales[i - 1] : reales[0];
                const Vec3& p1 = reales[i];
                const Vec3& p2 = reales[i + 1];
                const Vec3& p3 = (i + 2 < n) ? reales[i + 2] : reales[n - 1];

                for (int step = 1; step <= subdiv; ++step) {
                    float t = static_cast<float>(step) / static_cast<float>(subdiv);
                    Vec3 pos = (step == subdiv) ? p2 : catmullRom(p0, p1, p2, p3, t);

                    unsigned int currIdx = static_cast<unsigned int>(renderLinePositions.size());
                    renderLinePositions.push_back(pos);
                    renderLineIndices.push_back(prevIdx);
                    renderLineIndices.push_back(currIdx);
                    prevIdx = currIdx;
                }
            }
        }
    }

    void stepSimulation(float dt, float time) {
        (void)time;
        std::vector<t_colisionador> cols;
        cols.push_back({ cabeza.activo, cabeza.centro, cabeza.velocidad, cabeza.radio, 0.4f });
        cols.push_back({ objetoColision.activo, objetoColision.centro, objetoColision.velocidad, objetoColision.radio, 0.35f });

        simulacion(melena, dt, grid, viento.obtenerVector(), cols, collisionBuffer);
    }
};
struct OrbitCamera {
    float yaw = 0.0f;
    float pitch = 0.25f;
    float distance = 1.8f;
    Vec3 target = Vec3(0.0f, 0.1f, 0.0f);

    Mat4 getView() const {
        Vec3 pos;
        pos.x = target.x + distance * std::cos(pitch) * std::sin(yaw);
        pos.y = target.y + distance * std::sin(pitch);
        pos.z = target.z + distance * std::cos(pitch) * std::cos(yaw);
        return glm::lookAt(pos, target, Vec3(0.0f, 1.0f, 0.0f));
    }
};

static OrbitCamera gCamera;
static bool gDragging = false;
static double gLastX = 0.0, gLastY = 0.0;
static bool gShowVirtualParticles = false;
static bool gPaused = false;
static HairSystem* gHairSystem = nullptr;

static void keyCallback(GLFWwindow* window, int key, int scancode, int action, int mods) {
    (void)scancode; (void)mods;
    if (action != GLFW_PRESS) return;
    if (key == GLFW_KEY_ESCAPE) glfwSetWindowShouldClose(window, true);
    if (key == GLFW_KEY_V) gShowVirtualParticles = !gShowVirtualParticles;
    if (key == GLFW_KEY_SPACE) gPaused = !gPaused;

    if (!gHairSystem) return;
    if (key == GLFW_KEY_T) gHairSystem->viento.activo = !gHairSystem->viento.activo;
    if (key == GLFW_KEY_C) gHairSystem->objetoColision.activo = !gHairSystem->objetoColision.activo;
    if (key == GLFW_KEY_M) gHairSystem->objetoColision.movimientoAuto = !gHairSystem->objetoColision.movimientoAuto;
}

static void processContinuousInput(GLFWwindow* window, HairSystem& sys, float dt, float time) {
    Vec3 prevCentro = sys.objetoColision.centro;

    if (sys.objetoColision.activo) {
        if (sys.objetoColision.movimientoAuto) {
            sys.objetoColision.centro.x = 0.55f * std::cos(time * 1.4f);
            sys.objetoColision.centro.y = 0.05f + 0.15f * std::sin(time * 2.0f);
            sys.objetoColision.centro.z = 0.45f * std::sin(time * 1.4f);
        } else {
            const float speed = 0.8f;
            if (glfwGetKey(window, GLFW_KEY_W) == GLFW_PRESS) sys.objetoColision.centro.z -= speed * dt;
            if (glfwGetKey(window, GLFW_KEY_S) == GLFW_PRESS) sys.objetoColision.centro.z += speed * dt;
            if (glfwGetKey(window, GLFW_KEY_A) == GLFW_PRESS) sys.objetoColision.centro.x -= speed * dt;
            if (glfwGetKey(window, GLFW_KEY_D) == GLFW_PRESS) sys.objetoColision.centro.x += speed * dt;
            if (glfwGetKey(window, GLFW_KEY_E) == GLFW_PRESS) sys.objetoColision.centro.y += speed * dt;
            if (glfwGetKey(window, GLFW_KEY_Q) == GLFW_PRESS) sys.objetoColision.centro.y -= speed * dt;
        }
    }

    sys.objetoColision.velocidad = (dt > 1e-6f)
        ? (sys.objetoColision.centro - prevCentro) / dt
        : Vec3(0.0f);

    const float rotSpeed = 1.8f;
    const float forceRate = 6.0f;
    if (glfwGetKey(window, GLFW_KEY_LEFT) == GLFW_PRESS)  sys.viento.anguloRad -= rotSpeed * dt;
    if (glfwGetKey(window, GLFW_KEY_RIGHT) == GLFW_PRESS) sys.viento.anguloRad += rotSpeed * dt;
    if (glfwGetKey(window, GLFW_KEY_UP) == GLFW_PRESS)    sys.viento.intensidad = glm::clamp(sys.viento.intensidad + forceRate * dt, 0.0f, 30.0f);
    if (glfwGetKey(window, GLFW_KEY_DOWN) == GLFW_PRESS)  sys.viento.intensidad = glm::clamp(sys.viento.intensidad - forceRate * dt, 0.0f, 30.0f);

    sys.viento.direccion = Vec3(std::cos(sys.viento.anguloRad), 0.0f, std::sin(sys.viento.anguloRad));
}

static void buildWindArrow(const t_viento& viento, std::array<Vec3, 6>& outVerts) {
    Vec3 origin(-0.75f, 0.55f, 0.0f);
    float length = 0.12f + 0.02f * viento.intensidad;
    Vec3 dir = viento.direccion;
    Vec3 tip = origin + dir * length;

    Vec3 side(-dir.z, 0.0f, dir.x);
    float headLen = 0.06f;
    float headWidth = 0.035f;

    outVerts[0] = origin;
    outVerts[1] = tip;
    outVerts[2] = tip;
    outVerts[3] = tip - dir * headLen + side * headWidth;
    outVerts[4] = tip;
    outVerts[5] = tip - dir * headLen - side * headWidth;
}

static void mouseButtonCallback(GLFWwindow* window, int button, int action, int mods) {
    (void)mods;
    if (button == GLFW_MOUSE_BUTTON_LEFT) {
        gDragging = (action == GLFW_PRESS);
        glfwGetCursorPos(window, &gLastX, &gLastY);
    }
}

static void cursorPosCallback(GLFWwindow* window, double xpos, double ypos) {
    (void)window;
    if (!gDragging) return;
    float dx = static_cast<float>(xpos - gLastX);
    float dy = static_cast<float>(ypos - gLastY);
    gLastX = xpos;
    gLastY = ypos;

    gCamera.yaw -= dx * 0.006f;
    gCamera.pitch = glm::clamp(gCamera.pitch + dy * 0.006f, -1.45f, 1.45f);
}

static void scrollCallback(GLFWwindow* window, double xoffset, double yoffset) {
    (void)window; (void)xoffset;
    gCamera.distance = glm::clamp(gCamera.distance - static_cast<float>(yoffset) * 0.12f, 0.4f, 5.0f);
}

static GLuint compileShader(GLenum type, const char* src) {
    GLuint shader = glCreateShader(type);
    glShaderSource(shader, 1, &src, nullptr);
    glCompileShader(shader);
    int success = 0;
    glGetShaderiv(shader, GL_COMPILE_STATUS, &success);
    if (!success) {
        char log[1024];
        glGetShaderInfoLog(shader, 1024, nullptr, log);
        std::cerr << "Error compilando shader:\n" << log << "\n";
    }
    return shader;
}

static GLuint createBasicProgram() {
    const char* vsSrc = R"(
        #version 430 core
        layout(location = 0) in vec3 aPos;
        uniform mat4 uMVP;
        uniform float uPointSize;
        void main() {
            gl_Position = uMVP * vec4(aPos, 1.0);
            gl_PointSize = uPointSize;
        }
    )";

    const char* fsSrc = R"(
        #version 430 core
        out vec4 FragColor;
        uniform vec3 uColor;
        void main() {
            FragColor = vec4(uColor, 1.0);
        }
    )";

    GLuint vs = compileShader(GL_VERTEX_SHADER, vsSrc);
    GLuint fs = compileShader(GL_FRAGMENT_SHADER, fsSrc);
    GLuint prog = glCreateProgram();
    glAttachShader(prog, vs);
    glAttachShader(prog, fs);
    glLinkProgram(prog);
    glDeleteShader(vs);
    glDeleteShader(fs);
    return prog;
}

static void buildSphereMesh(float radius, int sectors, int stacks,
                            std::vector<Vec3>& verts, std::vector<unsigned int>& indices) {
    verts.clear();
    indices.clear();
    const float PI = 3.14159265359f;

    for (int i = 0; i <= stacks; ++i) {
        float v = static_cast<float>(i) / stacks;
        float phi = v * PI;
        for (int j = 0; j <= sectors; ++j) {
            float u = static_cast<float>(j) / sectors;
            float theta = u * 2.0f * PI;

            verts.push_back(Vec3(
                radius * std::sin(phi) * std::cos(theta),
                radius * std::cos(phi),
                radius * std::sin(phi) * std::sin(theta)
            ));
        }
    }

    for (int i = 0; i < stacks; ++i) {
        for (int j = 0; j < sectors; ++j) {
            int k1 = i * (sectors + 1) + j;
            int k2 = k1 + sectors + 1;
            indices.push_back(k1);
            indices.push_back(k2);
            indices.push_back(k1 + 1);

            indices.push_back(k1 + 1);
            indices.push_back(k2);
            indices.push_back(k2 + 1);
        }
    }
}

int main() {
    if (!glfwInit()) {
        std::cerr << "Error inicializando GLFW\n";
        return -1;
    }

    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 4);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);

    GLFWwindow* window = glfwCreateWindow(1280, 720, "Hair Sim Visualizer", nullptr, nullptr);
    if (!window) {
        std::cerr << "Error creando ventana GLFW\n";
        glfwTerminate();
        return -1;
    }

    glfwMakeContextCurrent(window);
    glfwSwapInterval(0);
    glfwSetKeyCallback(window, keyCallback);
    glfwSetMouseButtonCallback(window, mouseButtonCallback);
    glfwSetCursorPosCallback(window, cursorPosCallback);
    glfwSetScrollCallback(window, scrollCallback);

    if (!gladLoadGLLoader((GLADloadproc)glfwGetProcAddress)) {
        std::cerr << "Error cargando GLAD\n";
        return -1;
    }
    TracyGpuContext;

    glEnable(GL_DEPTH_TEST);
    glEnable(GL_PROGRAM_POINT_SIZE);

    HairSystem hairSystem;
    hairSystem.init();
    gHairSystem = &hairSystem;

    GLuint prog = createBasicProgram();
    GLint locMVP = glGetUniformLocation(prog, "uMVP");
    GLint locColor = glGetUniformLocation(prog, "uColor");
    GLint locPointSize = glGetUniformLocation(prog, "uPointSize");

    // 1. Buffers de hebras
    GLuint hairVAO = 0, hairVBO = 0, hairEBO = 0;
    glGenVertexArrays(1, &hairVAO);
    glGenBuffers(1, &hairVBO);
    glGenBuffers(1, &hairEBO);

    size_t hairVBOCapacity = hairSystem.renderLinePositions.size();
    size_t hairEBOCapacity = hairSystem.renderLineIndices.size();

    glBindVertexArray(hairVAO);
    glBindBuffer(GL_ARRAY_BUFFER, hairVBO);
    glBufferData(GL_ARRAY_BUFFER,
                 hairVBOCapacity * sizeof(Vec3),
                 hairSystem.renderLinePositions.data(),
                 GL_DYNAMIC_DRAW);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(Vec3), (void*)0);
    glEnableVertexAttribArray(0);

    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, hairEBO);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER,
                 hairEBOCapacity * sizeof(unsigned int),
                 hairSystem.renderLineIndices.data(),
                 GL_DYNAMIC_DRAW);
    glBindVertexArray(0);

    // 2. Buffers de particulas virtuales
    GLuint virtVAO = 0, virtVBO = 0;
    glGenVertexArrays(1, &virtVAO);
    glGenBuffers(1, &virtVBO);
    size_t virtVBOCapacity = 0;

    glBindVertexArray(virtVAO);
    glBindBuffer(GL_ARRAY_BUFFER, virtVBO);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(Vec3), (void*)0);
    glEnableVertexAttribArray(0);
    glBindVertexArray(0);

    // 3. Malla de esfera unitaria (cabeza y objeto colisionador)
    std::vector<Vec3> sphereVerts;
    std::vector<unsigned int> sphereIndices;
    buildSphereMesh(1.0f, 24, 16, sphereVerts, sphereIndices);

    GLuint sphereVAO = 0, sphereVBO = 0, sphereEBO = 0;
    glGenVertexArrays(1, &sphereVAO);
    glGenBuffers(1, &sphereVBO);
    glGenBuffers(1, &sphereEBO);

    glBindVertexArray(sphereVAO);
    glBindBuffer(GL_ARRAY_BUFFER, sphereVBO);
    glBufferData(GL_ARRAY_BUFFER, sphereVerts.size() * sizeof(Vec3), sphereVerts.data(), GL_STATIC_DRAW);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(Vec3), (void*)0);
    glEnableVertexAttribArray(0);

    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, sphereEBO);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, sphereIndices.size() * sizeof(unsigned int), sphereIndices.data(), GL_STATIC_DRAW);
    glBindVertexArray(0);

    // 4. Buffer de flecha indicadora de viento
    std::array<Vec3, 6> windVerts{};
    GLuint windVAO = 0, windVBO = 0;
    glGenVertexArrays(1, &windVAO);
    glGenBuffers(1, &windVBO);

    glBindVertexArray(windVAO);
    glBindBuffer(GL_ARRAY_BUFFER, windVBO);
    glBufferData(GL_ARRAY_BUFFER, windVerts.size() * sizeof(Vec3), windVerts.data(), GL_DYNAMIC_DRAW);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(Vec3), (void*)0);
    glEnableVertexAttribArray(0);
    glBindVertexArray(0);

    double lastTime = glfwGetTime();
    double fpsTimer = lastTime;
    int frameCount = 0;
    float simAccumulator = 0.0f;
    const float fixedDt = 1.0f / 60.0f;

    while (!glfwWindowShouldClose(window)) {
        ZoneScopedN("MainLoop");
        glfwPollEvents();

        double now = glfwGetTime();
        float dt = static_cast<float>(now - lastTime);
        lastTime = now;
        dt = glm::clamp(dt, 1e-4f, 0.05f);

        processContinuousInput(window, hairSystem, dt, static_cast<float>(now));
        {
            ZoneScopedN("UploadAndDraw");
            TracyGpuZone("OpenGL Render");
        if (!gPaused) {
            simAccumulator += dt;
            int subSteps = 0;
            while (simAccumulator >= fixedDt && subSteps < 3) {
                hairSystem.stepSimulation(fixedDt, static_cast<float>(now));
                simAccumulator -= fixedDt;
                subSteps++;
            }
            if (subSteps > 0) {
                hairSystem.syncRenderBuffers();
            }
        }

        // Subir posiciones e indices de hebras (realoja si cambia la cantidad de particulas)
        if (!hairSystem.renderLinePositions.empty()) {
            glBindBuffer(GL_ARRAY_BUFFER, hairVBO);
            if (hairSystem.renderLinePositions.size() > hairVBOCapacity) {
                hairVBOCapacity = hairSystem.renderLinePositions.size();
                glBufferData(GL_ARRAY_BUFFER,
                             hairVBOCapacity * sizeof(Vec3),
                             hairSystem.renderLinePositions.data(),
                             GL_DYNAMIC_DRAW);
            } else {
                glBufferSubData(GL_ARRAY_BUFFER,
                                0,
                                hairSystem.renderLinePositions.size() * sizeof(Vec3),
                                hairSystem.renderLinePositions.data());
            }
        }

        if (!hairSystem.renderLineIndices.empty()) {
            glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, hairEBO);
            if (hairSystem.renderLineIndices.size() > hairEBOCapacity) {
                hairEBOCapacity = hairSystem.renderLineIndices.size();
                glBufferData(GL_ELEMENT_ARRAY_BUFFER,
                             hairEBOCapacity * sizeof(unsigned int),
                             hairSystem.renderLineIndices.data(),
                             GL_DYNAMIC_DRAW);
            } else {
                glBufferSubData(GL_ELEMENT_ARRAY_BUFFER,
                                0,
                                hairSystem.renderLineIndices.size() * sizeof(unsigned int),
                                hairSystem.renderLineIndices.data());
            }
        }

        // Subir particulas virtuales si existen
        if (gShowVirtualParticles && !hairSystem.renderVirtualPositions.empty()) {
            glBindBuffer(GL_ARRAY_BUFFER, virtVBO);
            if (hairSystem.renderVirtualPositions.size() > virtVBOCapacity) {
                virtVBOCapacity = hairSystem.renderVirtualPositions.size();
                glBufferData(GL_ARRAY_BUFFER,
                             virtVBOCapacity * sizeof(Vec3),
                             hairSystem.renderVirtualPositions.data(),
                             GL_DYNAMIC_DRAW);
            } else {
                glBufferSubData(GL_ARRAY_BUFFER,
                                0,
                                hairSystem.renderVirtualPositions.size() * sizeof(Vec3),
                                hairSystem.renderVirtualPositions.data());
            }
        }

        // Actualizar flecha de viento
        if (hairSystem.viento.activo) {
            buildWindArrow(hairSystem.viento, windVerts);
            glBindBuffer(GL_ARRAY_BUFFER, windVBO);
            glBufferSubData(GL_ARRAY_BUFFER, 0, windVerts.size() * sizeof(Vec3), windVerts.data());
        }
        glBindBuffer(GL_ARRAY_BUFFER, 0);

        int width = 1280, height = 720;
        glfwGetFramebufferSize(window, &width, &height);
        glViewport(0, 0, width, height);

        glClearColor(0.10f, 0.11f, 0.14f, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

        float aspect = (height > 0) ? static_cast<float>(width) / static_cast<float>(height) : 16.0f / 9.0f;
        Mat4 proj = glm::perspective(glm::radians(45.0f), aspect, 0.05f, 100.0f);
        Mat4 view = gCamera.getView();

        glUseProgram(prog);
        glUniform1f(locPointSize, 4.0f);

        // 1. Cabeza
        Mat4 headModel = glm::scale(glm::translate(Mat4(1.0f), hairSystem.cabeza.centro),
                                    Vec3(hairSystem.cabeza.radio));
        Mat4 headMVP = proj * view * headModel;
        glUniformMatrix4fv(locMVP, 1, GL_FALSE, glm::value_ptr(headMVP));
        glUniform3f(locColor, 0.35f, 0.38f, 0.45f);
        glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
        glBindVertexArray(sphereVAO);
        glDrawElements(GL_TRIANGLES, static_cast<GLsizei>(sphereIndices.size()), GL_UNSIGNED_INT, 0);

        // 2. Objeto colisionador movil (rojo)
        if (hairSystem.objetoColision.activo) {
            Mat4 colModel = glm::scale(glm::translate(Mat4(1.0f), hairSystem.objetoColision.centro),
                                       Vec3(hairSystem.objetoColision.radio));
            Mat4 colMVP = proj * view * colModel;
            glUniformMatrix4fv(locMVP, 1, GL_FALSE, glm::value_ptr(colMVP));
            glUniform3f(locColor, 0.90f, 0.32f, 0.28f);
            glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
            glBindVertexArray(sphereVAO);
            glDrawElements(GL_TRIANGLES, static_cast<GLsizei>(sphereIndices.size()), GL_UNSIGNED_INT, 0);
        }

        // 3. Mechones (particulas reales)
        Mat4 worldMVP = proj * view;
        glUniformMatrix4fv(locMVP, 1, GL_FALSE, glm::value_ptr(worldMVP));
        glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);

        if (!hairSystem.renderLineIndices.empty()) {
            glUniform3f(locColor, 0.92f, 0.78f, 0.52f);
            glBindVertexArray(hairVAO);
            glDrawElements(GL_LINES, static_cast<GLsizei>(hairSystem.renderLineIndices.size()), GL_UNSIGNED_INT, 0);
        }

        // 4. Particulas virtuales (cian)
        if (gShowVirtualParticles && !hairSystem.renderVirtualPositions.empty()) {
            glUniform3f(locColor, 0.25f, 0.85f, 0.95f);
            glBindVertexArray(virtVAO);
            glDrawArrays(GL_POINTS, 0, static_cast<GLsizei>(hairSystem.renderVirtualPositions.size()));
        }

        // 5. Flecha indicadora de viento (verde)
        if (hairSystem.viento.activo) {
            glUniform3f(locColor, 0.30f, 0.92f, 0.45f);
            glBindVertexArray(windVAO);
            glDrawArrays(GL_LINES, 0, static_cast<GLsizei>(windVerts.size()));
        }
        }

        glBindVertexArray(0);

        // Contador de FPS y estado en la barra de titulo
        frameCount++;
        double elapsed = now - fpsTimer;
        if (elapsed >= 0.25) {
            float fps = static_cast<float>(frameCount / elapsed);
            float ms = static_cast<float>((elapsed / frameCount) * 1000.0);
            std::string windStr = hairSystem.viento.activo
                ? ("ON (" + std::to_string(static_cast<int>(hairSystem.viento.intensidad)) + ")")
                : "OFF";

            std::string title = "Hair Sim | FPS: " + std::to_string(static_cast<int>(std::round(fps))) +
                                " (" + std::to_string(ms).substr(0, 5) + " ms) | Viento: " + windStr +
                                " | Colisionador: " + (hairSystem.objetoColision.activo ? "ON" : "OFF") +
                                (gPaused ? " [PAUSA]" : "");
            glfwSetWindowTitle(window, title.c_str());
            frameCount = 0;
            fpsTimer = now;
        }

        glfwSwapBuffers(window);
        TracyGpuCollect;
        FrameMark;
    }

    glDeleteVertexArrays(1, &hairVAO);
    glDeleteBuffers(1, &hairVBO);
    glDeleteBuffers(1, &hairEBO);
    glDeleteVertexArrays(1, &virtVAO);
    glDeleteBuffers(1, &virtVBO);
    glDeleteVertexArrays(1, &sphereVAO);
    glDeleteBuffers(1, &sphereVBO);
    glDeleteBuffers(1, &sphereEBO);
    glDeleteVertexArrays(1, &windVAO);
    glDeleteBuffers(1, &windVBO);
    glDeleteProgram(prog);

    glfwDestroyWindow(window);
    glfwTerminate();
    return 0;
}
