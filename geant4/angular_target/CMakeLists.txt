cmake_minimum_required(VERSION 3.16...3.27)
project(angular_target)

# Writes tests/comparisons/angular_phits/geant4_1gev.csv (see that README).

find_package(Geant4 REQUIRED)
include(${Geant4_USE_FILE})

add_executable(angular_target angular_target.cc)
target_link_libraries(angular_target ${Geant4_LIBRARIES})
