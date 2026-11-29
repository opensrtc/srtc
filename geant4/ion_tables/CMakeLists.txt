cmake_minimum_required(VERSION 3.16...3.27)
project(ion_tables)

# Writes data/reference/ion_frag: light-ion and heavy-ion inelastic cross
# sections, light-product spectra and projectile-fragment yields per target
# element (see data/reference/ion_frag/README.md).
find_package(Geant4 REQUIRED)
include(${Geant4_USE_FILE})

add_executable(ion_tables ion_tables.cc)
target_link_libraries(ion_tables ${Geant4_LIBRARIES})
