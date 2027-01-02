foreach(target IN ITEMS ${MAIN_BINARY} ${MEX_LIB} ${PY_LIB})
    if(TARGET ${target})
        target_sources(${target} PRIVATE
            ${CMAKE_CURRENT_LIST_DIR}/population.cpp
            ${CMAKE_CURRENT_LIST_DIR}/populationJSON.cpp
            ${CMAKE_CURRENT_LIST_DIR}/populationBinary.cpp)
        target_include_directories(${target} PUBLIC include/IO/population)
    endif()
endforeach()
# nvcc does not get the OpenMP flag from OpenMP::OpenMP_CXX: without this the readers and writers run on one thread in GPU builds.
if(CUDAToolkit_FOUND AND USE_GPU AND OpenMP_CXX_FOUND)
    set_property(SOURCE
        ${CMAKE_CURRENT_LIST_DIR}/population.cpp
        ${CMAKE_CURRENT_LIST_DIR}/populationJSON.cpp
        ${CMAKE_CURRENT_LIST_DIR}/populationBinary.cpp
        ${CMAKE_SOURCE_DIR}/src/IO/outputs/agentStatOutput.cpp
        ${CMAKE_SOURCE_DIR}/src/runtime/agentsListRuntime.cpp
        APPEND PROPERTY COMPILE_OPTIONS "-Xcompiler=${OpenMP_CXX_FLAGS}")
endif()
