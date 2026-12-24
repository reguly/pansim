foreach(target IN ITEMS ${MAIN_BINARY} ${MEX_LIB} ${PY_LIB})
    if(TARGET ${target})
        target_sources(${target} PRIVATE
            ${CMAKE_CURRENT_LIST_DIR}/population.cpp
            ${CMAKE_CURRENT_LIST_DIR}/populationJSON.cpp
            ${CMAKE_CURRENT_LIST_DIR}/populationBinary.cpp)
        target_include_directories(${target} PUBLIC include/IO/population)
    endif()
endforeach()
