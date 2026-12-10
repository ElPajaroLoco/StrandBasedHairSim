cmake_minimum_required(VERSION 3.16)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
project(HairSimVisualizer LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(FetchContent)

# Opciones configurables desde línea de comandos
option(TRACY_ENABLE "Activar Tracy Profiler" ON)
option(TRACY_ON_DEMAND "Solo capturar cuando la GUI se conecte" ON)
option(PORTABLE_AVX2 "Usar -mavx2 -mfma en lugar de -march=native (ideal para cruzar AMD -> Intel)" OFF)

# 1. Tracy Profiler
FetchContent_Declare(
    tracy
    GIT_REPOSITORY https://github.com/wolfpld/tracy.git
    GIT_TAG v0.15.0
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(tracy)

# 2. GLFW
FetchContent_Declare(
    glfw
    GIT_REPOSITORY https://github.com/glfw/glfw.git
    GIT_TAG 3.4
)
set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(glfw)

# 3. GLM
FetchContent_Declare(
    glm
    GIT_REPOSITORY https://github.com/g-truc/glm.git
    GIT_TAG 1.0.1
)
FetchContent_MakeAvailable(glm)

# 4. Librería GLAD local
add_library(glad STATIC external/glad/src/glad.c)
target_include_directories(glad PUBLIC external/glad/include)

# 5. OpenGL multiplataforma (Windows y Linux)
find_package(OpenGL REQUIRED)

# 6. Ejecutable principal
add_executable(${PROJECT_NAME}
    src/main.cpp
    src/pelo.cpp
)

target_link_libraries(${PROJECT_NAME} PRIVATE
    glfw
    glm::glm
    glad
    OpenGL::GL
    Tracy::TracyClient
)

# Librerías específicas de cada sistema operativo
if(UNIX AND NOT APPLE)
    target_link_libraries(${PROJECT_NAME} PRIVATE dl pthread)
elseif(MINGW)
    target_link_libraries(${PROJECT_NAME} PRIVATE ws2_32 dbghelp)
endif()

# Optimizaciones de compilación en Release y RelWithDebInfo
if(MSVC)
    target_compile_options(${PROJECT_NAME} PRIVATE
        $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>>:/O2 /arch:AVX2>
    )
else()
    if(PORTABLE_AVX2)
        target_compile_options(${PROJECT_NAME} PRIVATE
            $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>>:-O3 -mavx2 -mfma>
        )
    else()
        target_compile_options(${PROJECT_NAME} PRIVATE
            $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>>:-O3 -march=native>
        )
    endif()
endif()

# Desactivar asserts y código de depuración en Release y RelWithDebInfo
target_compile_definitions(${PROJECT_NAME} PRIVATE
    $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>>:NDEBUG>
)
