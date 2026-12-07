target_sources(${MAIN_BINARY}
               PRIVATE ${CMAKE_CURRENT_LIST_DIR}/dataProvider.cpp)
target_sources(${MAIN_BINARY}
               PRIVATE ${CMAKE_CURRENT_LIST_DIR}/progressionType.cpp)
target_sources(${MAIN_BINARY}
               PRIVATE ${CMAKE_CURRENT_LIST_DIR}/closureRulesReader.cpp)

target_include_directories(${MAIN_BINARY} PUBLIC include/IO/dataProviders)

if (Matlab_FOUND)
    target_sources(${MEX_LIB}
                PRIVATE ${CMAKE_CURRENT_LIST_DIR}/dataProvider.cpp)
    target_sources(${MEX_LIB}
                PRIVATE ${CMAKE_CURRENT_LIST_DIR}/progressionType.cpp)
    target_sources(${MEX_LIB}
                PRIVATE ${CMAKE_CURRENT_LIST_DIR}/closureRulesReader.cpp)

    target_include_directories(${MEX_LIB} PUBLIC include/IO/dataProviders)
endif()
if (pybind11_FOUND)
    target_sources(${PY_LIB}
                PRIVATE ${CMAKE_CURRENT_LIST_DIR}/dataProvider.cpp)
    target_sources(${PY_LIB}
                PRIVATE ${CMAKE_CURRENT_LIST_DIR}/progressionType.cpp)
    target_sources(${PY_LIB}
                PRIVATE ${CMAKE_CURRENT_LIST_DIR}/closureRulesReader.cpp)

    target_include_directories(${PY_LIB} PUBLIC include/IO/dataProviders)
endif()
