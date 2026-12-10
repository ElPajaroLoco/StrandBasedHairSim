# Buscar OpenGL de forma multiplataforma (Windows y Linux)
find_package(OpenGL REQUIRED)

target_link_libraries(${PROJECT_NAME} PRIVATE
    glfw
    glm::glm
    glad
    OpenGL::GL
    Tracy::TracyClient
)

if(UNIX AND NOT APPLE)
    target_link_libraries(${PROJECT_NAME} PRIVATE dl pthread)
elseif(MINGW)
    target_link_libraries(${PROJECT_NAME} PRIVATE ws2_32 dbghelp)
endif()

# Opción para compilar portable entre distintas CPUs (ej. compilar en AMD para ejecutar en Intel)
option(PORTABLE_AVX2 "Usar -mavx2 en lugar de -march=native" OFF)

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
