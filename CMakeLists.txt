cmake_minimum_required(VERSION 3.16)
project(slae LANGUAGES CXX)

add_executable(slae slae_main.cpp slae.cpp)
set_target_properties(slae PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
