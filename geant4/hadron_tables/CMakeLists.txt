cmake_minimum_required(VERSION 3.16...3.27)
project(hadron_tables)

# Writes data/reference/hadron_he: proton and neutron inelastic cross sections and
# secondary yields/spectra per element above the 200 MeV top of the evaluated
# libraries (see data/reference/hadron_he/README.md).

find_package(Geant4 REQUIRED)
include(${Geant4_USE_FILE})

add_executable(hadron_tables hadron_tables.cc)
target_link_libraries(hadron_tables ${Geant4_LIBRARIES})
