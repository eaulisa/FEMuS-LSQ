cmake_minimum_required(VERSION 3.16)
project(LevelSetQuadrature LANGUAGES CXX)
include(GNUInstallDirs)

add_library(levelset_quadrature src/quadrature.cpp src/projector.cpp)
add_library(LevelSetQuadrature::levelset_quadrature ALIAS levelset_quadrature)
set_target_properties(levelset_quadrature PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
target_compile_features(levelset_quadrature PUBLIC cxx_std_17)
target_include_directories(levelset_quadrature PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

install(TARGETS levelset_quadrature EXPORT LevelSetQuadratureTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT LevelSetQuadratureTargets NAMESPACE LevelSetQuadrature::
    FILE LevelSetQuadratureConfig.cmake DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/LevelSetQuadrature)
install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/LevelSetQuadrature)
option(LSQ_BUILD_TESTS "Build regression tests" OFF)
option(LSQ_BUILD_EXAMPLES "Build the paper benchmarks" OFF)
if(LSQ_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
if(LSQ_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()
