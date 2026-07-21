cmake_minimum_required(VERSION 3.29)
project(DPNN_Prefix_Knn_Static LANGUAGES CXX)

# -------------------- Compilation options --------------------
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Default to a Release build.
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

if(CMAKE_BUILD_TYPE STREQUAL "Release")
    add_compile_options(-O3)
    add_compile_definitions(NDEBUG)
    add_compile_definitions(EIGEN_NO_DEBUG)
    message(STATUS "Release build with -O3 optimization")
endif()

# -------------------- Third-party libraries --------------------
find_package(Boost REQUIRED)            # Boost
find_package(CGAL REQUIRED)             # provides CGAL::CGAL
find_package(Eigen3 REQUIRED)           # provides EIGEN3_INCLUDE_DIR

# -------------------- Executable --------------------
add_executable(DPNN_Prefix_Knn_Static src/main.cpp src/dpnn.cpp)

target_include_directories(DPNN_Prefix_Knn_Static
        PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/extern/tsl
)

target_link_libraries(DPNN_Prefix_Knn_Static
        PRIVATE
        CGAL::CGAL
        Boost::boost
        Eigen3::Eigen
)

# Enable link-time optimization if supported.
set_property(TARGET DPNN_Prefix_Knn_Static PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)

message(STATUS "=== Build Configuration ===")
message(STATUS "Build type         : ${CMAKE_BUILD_TYPE}")
message(STATUS "Compiler           : ${CMAKE_CXX_COMPILER_ID}")
message(STATUS "System Processor   : ${CMAKE_SYSTEM_PROCESSOR}")
message(STATUS "===============================")
