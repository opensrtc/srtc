cmake_minimum_required(VERSION 3.16...3.27)
project(stopping_tables)

# Writes the stopping-power database SRTC's physics libraries are built from:
# total mass stopping power for protons, alphas and electrons in every element
# (Z = 1-98) and every compendium material, from Geant4's implementation of
# ICRU 49 / PSTAR / ASTAR (hadrons) and ESTAR / Seltzer-Berger (electrons).
find_package(Geant4 REQUIRED)
include(${Geant4_USE_FILE})

add_executable(stopping_tables stopping_tables.cc)
target_link_libraries(stopping_tables ${Geant4_LIBRARIES})
