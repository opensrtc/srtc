cmake_minimum_required(VERSION 3.16...3.27)
project(sphere_dose)

# Unoptimised builds are slower, and about 1 run in 15 crashes while Geant4 shuts
# its worker threads down (after the RESULT line is printed).
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Geant4 reference: dose at the centre of a solid Al sphere under an isotropic
# proton/electron field, vs sphere radius. Compares against SRTC 1D and Shield2Dose.
find_package(Geant4 REQUIRED)
include(${Geant4_USE_FILE})

add_executable(sphere_dose sphere_dose.cc)
target_link_libraries(sphere_dose ${Geant4_LIBRARIES})

install(TARGETS sphere_dose DESTINATION bin)
