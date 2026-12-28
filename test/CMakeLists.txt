option(ENABLE_GTEST_TESTING "Enable GoogleTest/RapidCheck-based C++ tests" OFF)
option(ENABLE_DISEASE_EMERGENT_TEST "Enable slow end-to-end emergent disease verification suite (requires inputRealExample/agents1.json & locations0.json)" OFF)

if(NOT (CUDAToolkit_FOUND AND USE_GPU))
    add_test(
        NAME deterministic_cpu_reference
        COMMAND
            ${CMAKE_CURRENT_SOURCE_DIR}/run_determinism_reference.sh
            $<TARGET_FILE:${MAIN_BINARY}>
            ${CMAKE_CURRENT_SOURCE_DIR}/reference
    )
endif()

if(CUDAToolkit_FOUND AND USE_GPU AND NOT GPU_ATOMICS)
    add_test(
        NAME deterministic_gpu_smoke
        COMMAND
            ${CMAKE_CURRENT_SOURCE_DIR}/run_determinism_smoke.sh
            $<TARGET_FILE:${MAIN_BINARY}>
    )
endif()

# Closure-rule reader unit tests (plain C++, no GoogleTest needed); see test/npi/README.md.
add_executable(npiReaderTests
    ${CMAKE_CURRENT_SOURCE_DIR}/npi/readerTests.cpp
    ${PROJECT_SOURCE_DIR}/src/IO/dataProviders/closureRulesReader.cpp)
target_include_directories(npiReaderTests PRIVATE
    ${PROJECT_SOURCE_DIR}/include/IO/dataProviders
    ${PROJECT_SOURCE_DIR}/include/IO/inputFormats
    ${PROJECT_SOURCE_DIR}/include/tools
    ${PROJECT_SOURCE_DIR}/rapidjson/include)
add_test(NAME npi_reader COMMAND npiReaderTests)
set_tests_properties(npi_reader PROPERTIES LABELS "npi")

# Calendar dates in the inputs (plain C++, header only).
add_executable(calendarTests ${CMAKE_CURRENT_SOURCE_DIR}/dates/calendarTests.cpp)
target_include_directories(calendarTests PRIVATE ${PROJECT_SOURCE_DIR}/include/tools)
add_test(NAME dates_unit COMMAND calendarTests)
add_test(NAME dates_equal_days
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/dates/run_dates.py $<TARGET_FILE:${MAIN_BINARY}>)
set_tests_properties(dates_unit dates_equal_days PROPERTIES LABELS "dates")

# Input-validation unit & CLI tests (plain C++, no GoogleTest needed; GATV port notes).
add_executable(inputValidationTests
    ${CMAKE_CURRENT_SOURCE_DIR}/input_validation/inputValidationTests.cpp
    ${PROJECT_SOURCE_DIR}/src/tools/smallTools.cpp
    ${PROJECT_SOURCE_DIR}/src/tools/randomGenerator.cpp
    ${PROJECT_SOURCE_DIR}/src/tools/timing.cpp)
target_include_directories(inputValidationTests PRIVATE
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/include/agentData
    ${PROJECT_SOURCE_DIR}/include/IO
    ${PROJECT_SOURCE_DIR}/include/IO/dataProviders
    ${PROJECT_SOURCE_DIR}/include/IO/inputFormats
    ${PROJECT_SOURCE_DIR}/include/IO/outputs
    ${PROJECT_SOURCE_DIR}/include/policies
    ${PROJECT_SOURCE_DIR}/include/tools
    ${PROJECT_SOURCE_DIR}/include/tools/progressionMatrices
    ${PROJECT_SOURCE_DIR}/cxxopts/include
    ${PROJECT_SOURCE_DIR}/rapidjson/include)
if(CUDAToolkit_FOUND AND USE_GPU)
    target_include_directories(inputValidationTests SYSTEM PRIVATE ${CUDA_HEADER_DIRS})
    target_link_libraries(inputValidationTests PRIVATE OpenMP::OpenMP_CXX CUDA::cudart CUDA::curand)
    set_target_properties(inputValidationTests PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
    set_source_files_properties(
        ${CMAKE_CURRENT_SOURCE_DIR}/input_validation/inputValidationTests.cpp
        ${PROJECT_SOURCE_DIR}/src/tools/randomGenerator.cpp
        PROPERTIES LANGUAGE CUDA)
else()
    target_include_directories(inputValidationTests PRIVATE ${PROJECT_SOURCE_DIR}/thrust)
    target_link_libraries(inputValidationTests PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME input_validation COMMAND inputValidationTests ${PROJECT_SOURCE_DIR})
add_test(
    NAME input_validation_cli
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/input_validation/run_bad_inputs.sh $<TARGET_FILE:${MAIN_BINARY}>)

# Generator input validation and the population-provenance startup check.
add_test(
    NAME disease_generator
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/disease/run_generator_checks.sh $<TARGET_FILE:${MAIN_BINARY}>)
set_tests_properties(disease_generator PROPERTIES LABELS "disease")

# Disease-model unit tests (plain C++, no GoogleTest needed).
add_executable(diseaseUnitTests
    ${CMAKE_CURRENT_SOURCE_DIR}/disease/diseaseUnitTests.cpp
    ${PROJECT_SOURCE_DIR}/src/agentData/agentMeta.cpp
    ${PROJECT_SOURCE_DIR}/src/IO/dataProviders/progressionType.cpp
    ${PROJECT_SOURCE_DIR}/src/tools/progressionMatrices/basicLengthAbstract.cpp
    ${PROJECT_SOURCE_DIR}/src/tools/progressionMatrices/multiBadMatrix.cpp
    ${PROJECT_SOURCE_DIR}/src/tools/randomGenerator.cpp
    ${PROJECT_SOURCE_DIR}/src/tools/smallTools.cpp
    ${PROJECT_SOURCE_DIR}/src/tools/timing.cpp)
target_include_directories(diseaseUnitTests PRIVATE
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/include/agentData
    ${PROJECT_SOURCE_DIR}/include/IO
    ${PROJECT_SOURCE_DIR}/include/IO/dataProviders
    ${PROJECT_SOURCE_DIR}/include/IO/inputFormats
    ${PROJECT_SOURCE_DIR}/include/IO/outputs
    ${PROJECT_SOURCE_DIR}/include/policies
    ${PROJECT_SOURCE_DIR}/include/tools
    ${PROJECT_SOURCE_DIR}/include/tools/progressionMatrices
    ${PROJECT_SOURCE_DIR}/cxxopts/include
    ${PROJECT_SOURCE_DIR}/rapidjson/include)
if(CUDAToolkit_FOUND AND USE_GPU)
    target_include_directories(diseaseUnitTests SYSTEM PRIVATE ${CUDA_HEADER_DIRS})
    target_link_libraries(diseaseUnitTests PRIVATE OpenMP::OpenMP_CXX CUDA::cudart CUDA::curand)
    set_target_properties(diseaseUnitTests PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
    set_source_files_properties(
        ${PROJECT_SOURCE_DIR}/src/tools/randomGenerator.cpp
        ${PROJECT_SOURCE_DIR}/src/tools/progressionMatrices/multiBadMatrix.cpp
        ${PROJECT_SOURCE_DIR}/src/tools/progressionMatrices/basicLengthAbstract.cpp
        PROPERTIES LANGUAGE CUDA)
else()
    target_include_directories(diseaseUnitTests PRIVATE ${PROJECT_SOURCE_DIR}/thrust)
    target_link_libraries(diseaseUnitTests PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME disease_unit COMMAND diseaseUnitTests ${PROJECT_SOURCE_DIR})
set_tests_properties(disease_unit PROPERTIES LABELS "disease")

# Golden-output regression for closure rules (interventions); see test/npi/README.md.
# GPU builds need GPU_ATOMICS=OFF (the atomic reductions are not reproducible).
# Stored GPU references are tied to the GPU architecture/CUDA toolkit used to generate them, so npi_repro_gpu
# verifies portable GPU bit-reproducibility across all architectures, while npi_golden_gpu checks the stored
# references explicitly (-L gpu_ref or -R npi_golden_gpu).
if(CUDAToolkit_FOUND AND USE_GPU)
    if(NOT GPU_ATOMICS)
        add_test(
            NAME npi_repro_gpu
            COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/npi/run_golden.sh $<TARGET_FILE:${MAIN_BINARY}> gpu
                    --repro --only "norules|hu_default|hu_jun6")
        set_tests_properties(npi_repro_gpu PROPERTIES LABELS "npi")
        add_test(
            NAME npi_golden_gpu
            COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/npi/run_golden.sh $<TARGET_FILE:${MAIN_BINARY}> gpu)
        set_tests_properties(npi_golden_gpu PROPERTIES LABELS "gpu_ref;slow")
    endif()
else()
    add_test(
        NAME npi_golden_cpu
        COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/npi/run_golden.sh $<TARGET_FILE:${MAIN_BINARY}> cpu)
    set_tests_properties(npi_golden_cpu PROPERTIES LABELS "npi")
    add_test(
        NAME npi_golden_cpu_typed
        COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/npi/run_golden.sh $<TARGET_FILE:${MAIN_BINARY}> cpu --convert-v2)
    set_tests_properties(npi_golden_cpu_typed PROPERTIES LABELS "npi")
endif()

# Every example in inputConfigFiles/interventions/ must run.
add_test(NAME npi_examples COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/npi/run_examples.sh $<TARGET_FILE:${MAIN_BINARY}>)
set_tests_properties(npi_examples PROPERTIES LABELS "npi")

# Behaviour tests of the typed interventions on a fixture population (Python 3 with NumPy).
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    if(CUDAToolkit_FOUND AND USE_GPU AND GPU_ATOMICS)
        set(NPI_BEHAVIOUR_ARGS --gpu --jobs 3)
    elseif(CUDAToolkit_FOUND AND USE_GPU)
        set(NPI_BEHAVIOUR_ARGS --jobs 3)
    else()
        set(NPI_BEHAVIOUR_ARGS)
    endif()
    add_test(
        NAME npi_behaviour
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/npi/behaviour/run_behaviour.py
                $<TARGET_FILE:${MAIN_BINARY}> ${NPI_BEHAVIOUR_ARGS})
    set_tests_properties(npi_behaviour PROPERTIES LABELS "npi")

    if(ENABLE_DISEASE_EMERGENT_TEST)
        add_test(
            NAME disease_emergent
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/disease/verify_disease_model.py
                    $<TARGET_FILE:${MAIN_BINARY}> --repo-root ${PROJECT_SOURCE_DIR})
        set_tests_properties(disease_emergent PROPERTIES LABELS "disease;slow" SKIP_RETURN_CODE 77)
    endif()
endif()

if(NOT ENABLE_GTEST_TESTING)
    return()
endif()

include(FetchContent)

find_package(GTest QUIET)

if(NOT GTEST_FOUND)
    FetchContent_Declare(
        googletest
        GIT_REPOSITORY https://github.com/google/googletest.git
        GIT_TAG release-1.10.0)

    FetchContent_MakeAvailable(googletest)
endif()

find_package(rapidcheck QUIET)

if(NOT rapidcheck_FOUND)
    FetchContent_Declare(rcheck GIT_REPOSITORY https://github.com/emil-e/rapidcheck)

    FetchContent_MakeAvailable(rcheck)
endif()

add_executable(${TEST_BINARY})
target_sources(${TEST_BINARY} PRIVATE ${CMAKE_CURRENT_LIST_DIR}/main.cpp)

function(target_link_libraries_system target)
    set(libs ${ARGN})
    foreach(lib ${libs})
        get_target_property(lib_include_dirs ${lib} INTERFACE_INCLUDE_DIRECTORIES)
        target_include_directories(${target} SYSTEM PRIVATE ${lib_include_dirs})
        target_link_libraries(${target} ${scope} ${lib})
    endforeach(lib)
endfunction(target_link_libraries_system)

target_link_libraries(${TEST_BINARY} gtest gtest_main)
target_link_libraries_system(${TEST_BINARY} rapidcheck rapidcheck_gtest)

add_test(NAME google_test COMMAND $<TARGET_FILE:${TEST_BINARY}>)
