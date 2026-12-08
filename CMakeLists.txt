cmake_minimum_required(VERSION 3.16)
project(slae LANGUAGES CXX)

add_executable(slae slae_main.cpp slae.cpp)
set_target_properties(slae PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)

# Temporary modules can be tested before their functions move to slae.cpp.
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/metrics.cpp")
    target_sources(slae PRIVATE metrics.cpp)
    target_compile_definitions(slae PRIVATE SLAE_WITH_METRICS)
endif()
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/chebyshev.cpp")
    target_sources(slae PRIVATE chebyshev.cpp)
    target_compile_definitions(slae PRIVATE SLAE_WITH_CHEBYSHEV)
endif()
