# Build the test executable
# -------------------------
add_subdirectory(mains)

# Standalone unit tests
# ---------------------
add_subdirectory(unit)

# Link the directory 'data' to the test directory of the build
# ------------------------------------------------------------
file(CREATE_LINK
    "${CMAKE_CURRENT_SOURCE_DIR}/data"
    "${CMAKE_CURRENT_BINARY_DIR}/data"
    SYMBOLIC
)
# Link the fv3-jedi-data inputs into the test directory as 'Data/inputs', but only
# when fv3-jedi is built as part of the bundle and the data repository is present.
# --------------------------------------------------------------------------------
set(_fv3jedi_data_inputs
    "${CMAKE_CURRENT_SOURCE_DIR}/../bundle/fv3-jedi-data/testinput_tier_1/inputs")
if(fv3jedi_FOUND AND EXISTS "${_fv3jedi_data_inputs}")
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/Data)
  file(CREATE_LINK
      "${_fv3jedi_data_inputs}"
      "${CMAKE_CURRENT_BINARY_DIR}/Data/inputs"
      SYMBOLIC
  )
endif()

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/data_generated)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/data_generated/mom6)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/data_generated/obs)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/data_generated/fv3)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/data_generated/ww3)

# Link the directory 'testref' to the test directory of the build
# ---------------------------------------------------------------
file(CREATE_LINK
    "${CMAKE_CURRENT_SOURCE_DIR}/testref"
    "${CMAKE_CURRENT_BINARY_DIR}/testref"
    SYMBOLIC
)

# Test data generation
ecbuild_add_test(TARGET  ijedi_setup_mom6_testdata
                 TYPE    SCRIPT
                 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_mom6_testdata.py
                 ARGS    ${CMAKE_CURRENT_SOURCE_DIR}/data/mom6 ${CMAKE_CURRENT_BINARY_DIR}/data_generated/mom6)

ecbuild_add_test(TARGET  ijedi_setup_obs_testdata
                 TYPE    SCRIPT
                 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_obs_testdata.py
                 ARGS    ${CMAKE_CURRENT_SOURCE_DIR}/data/obs ${CMAKE_CURRENT_BINARY_DIR}/data_generated/obs)

ecbuild_add_test(TARGET ijedi_setup_fv3_testdata
                 TYPE SCRIPT
                 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_fv3_testdata.py
                 ARGS    ${CMAKE_CURRENT_BINARY_DIR}/data_generated/fv3)

ecbuild_add_test(TARGET  ijedi_setup_ww3_testdata
                 TYPE    SCRIPT
                 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_ww3_testdata.py
                 ARGS    ${CMAKE_CURRENT_BINARY_DIR}/data_generated/mom6 ${CMAKE_CURRENT_BINARY_DIR}/data_generated/ww3
                 TEST_DEPENDS ijedi_setup_mom6_testdata)

# Geometry tests
ecbuild_add_test( TARGET  ijedi_geometry_fv3
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    geometry ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_geometry-fv3.yaml)

ecbuild_add_test( TARGET  ijedi_geometry_atlas
                  MPI     2
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    geometry ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_geometry-atlas.yaml)

ecbuild_add_test( TARGET  ijedi_geometry_gsibec
                  MPI     2
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    geometry ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_geometry-gsibec.yaml)

ecbuild_add_test( TARGET  ijedi_geometry_mom6
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    geometry ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_geometry-mom6.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata)

# OOPS GeometryIterator interface tests
ecbuild_add_test( TARGET  ijedi_geometryiterator_fv3
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    geometryiterator ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_geometry-fv3.yaml)

ecbuild_add_test( TARGET  ijedi_geometryiterator_mom6
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    geometryiterator ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_geometry-mom6.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata)

ecbuild_add_test( TARGET  ijedi_geometryiterator_fv3_3diter
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    geometryiterator
                          ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_geometry-fv3-3diter.yaml)

ecbuild_add_test( TARGET  ijedi_geometryiterator_mom6_3diter
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    geometryiterator
                          ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_geometry-mom6-3diter.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata)

# MOM6 structured-grid check against SOCA reference gridspec
ecbuild_add_test(TARGET  ijedi_check_mom6_structured_grid
                 TYPE    SCRIPT
                 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_mom6_structured_grid.py
                 ARGS    ${CMAKE_CURRENT_BINARY_DIR}/mom6_structured_grid.nc
                         ${CMAKE_CURRENT_BINARY_DIR}/data_generated/mom6/soca_gridspec.72x35x25.nc
                 TEST_DEPENDS ijedi_geometry_mom6)

# Increment tests
ecbuild_add_test( TARGET  ijedi_increment_fv3
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    increment ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_increment-fv3.yaml)

# State tests
ecbuild_add_test( TARGET  ijedi_state_fv3
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    state ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_state-fv3.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata)

ecbuild_add_test( TARGET  ijedi_state_mom6
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    state ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_state-mom6.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata ijedi_geometry_cache_mom6)

# Sea ice: CICE history read through the mom6 io ("thickness from volume"), and the CICE
# restart io (read, update in place)
ecbuild_add_test( TARGET  ijedi_state_mom6_cice_history
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    state ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_state-mom6-cice-history.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata ijedi_geometry_cache_mom6)

# The cice io updates the restart in place: stage a fresh copy before each run (in the
# workflow, staging the restart is done outside of JEDI)
ecbuild_add_test(TARGET  ijedi_stage_cice_restart
                 TYPE    SCRIPT
                 COMMAND ${CMAKE_COMMAND}
                 ARGS    -E copy ${CMAKE_CURRENT_BINARY_DIR}/data_generated/mom6/cice6_restart.nc
                         ${CMAKE_CURRENT_BINARY_DIR}/data_generated/mom6/cice6_restart_write_test.nc
                 TEST_DEPENDS ijedi_setup_mom6_testdata)

ecbuild_add_test( TARGET  ijedi_state_cice
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    state ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_state-cice.yaml
                  TEST_DEPENDS ijedi_stage_cice_restart)

ecbuild_add_test(TARGET  ijedi_check_cice_io
                 TYPE    SCRIPT
                 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_cice_io.py
                 ARGS    ${CMAKE_CURRENT_BINARY_DIR}/data_generated/mom6
                 TEST_DEPENDS ijedi_state_cice ijedi_state_mom6_cice_history)

# H(x) tests
ecbuild_add_test( TARGET  ijedi_hofx3d_mom6
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    hofx3d ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_hofx3d-mom6.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata ijedi_setup_obs_testdata)

ecbuild_add_test( TARGET  ijedi_hofx3d_fv3
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    hofx3d ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_hofx3d-fv3.yaml
                  TEST_DEPENDS ijedi_setup_obs_testdata)

ecbuild_add_test( TARGET  ijedi_hofx3d_coupled
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_coupled.x>
                  ARGS    hofx3d ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_hofx3d-coupled.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata ijedi_setup_obs_testdata)

# Geometry cache test
ecbuild_add_test( TARGET  ijedi_geometry_cache_mom6
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    geometry_cache ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_geometry_cache-mom6.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata)

# Variational tests (depends on diffusion operator being calibrated first)
ecbuild_add_test( TARGET  ijedi_diffusion_mom6
                  MPI     2
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    errortoolbox ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_diffusion-mom6.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata)

ecbuild_add_test( TARGET  ijedi_3dvar_mom6
                  MPI     2
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    var ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_3dvar-mom6.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata ijedi_setup_obs_testdata ijedi_diffusion_mom6 ijedi_geometry_cache_mom6)

# 3DVar comparison: FV3 increment with interpolation to gaussian (Variant A) vs
# native atlas/gaussian increment (Variant B).
ecbuild_add_test( TARGET  ijedi_3dvar_fv3_interp_gauss
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    var ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_3dvar-fv3_interp_gauss.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata ijedi_setup_obs_testdata)

ecbuild_add_test( TARGET  ijedi_3dvar_fv3_inc_gauss
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    var ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_3dvar-fv3_inc_gauss.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata ijedi_setup_obs_testdata)

# fv3 (atmosphere) + mom6 (ocean) coupled 3DVar. Registered only when the
# coupled driver was built (fv3-jedi available); otherwise the target is absent.
if(fv3jedi_FOUND)
  ecbuild_add_test( TARGET  ijedi_fv3_mom6_3dvar_coupled
                    MPI     6
                    OMP     1
                    COMMAND $<TARGET_FILE:ijedi_fv3_mom6_coupled.x>
                    ARGS    var ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_3dvar-coupled.yaml
                    TEST_DEPENDS ijedi_setup_mom6_testdata ijedi_setup_fv3_testdata ijedi_setup_obs_testdata ijedi_geometry_cache_mom6)
endif()

# LETKF tests
ecbuild_add_test( TARGET  ijedi_letkf_observer_fv3
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    letkf ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_letkf_observer-fv3.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata ijedi_setup_obs_testdata)

ecbuild_add_test( TARGET  ijedi_letkf_solver_fv3
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    letkf ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_letkf_solver-fv3.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata ijedi_setup_obs_testdata ijedi_letkf_observer_fv3)

ecbuild_add_test( TARGET  ijedi_letkf_observer_fv3-restart
                  MPI     1
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    letkf ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_letkf_observer-fv3-restart.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata ijedi_setup_obs_testdata)

ecbuild_add_test( TARGET  ijedi_letkf_solver_fv3-restart
                  MPI     1
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    letkf ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_letkf_solver-fv3-restart.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata ijedi_setup_obs_testdata ijedi_letkf_observer_fv3-restart)

# Dirac tests
ecbuild_add_test( TARGET  ijedi_dirac_fv3_interp_gauss
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    errortoolbox ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_dirac-fv3_interp_gauss.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata)

# Convert state tests
ecbuild_add_test( TARGET  ijedi_convertstate_mom6_to_mom6
                  MPI     1
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    convertstate ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_convertstate-mom6_to_mom6.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata)

ecbuild_add_test( TARGET  ijedi_convertstate_mom6_velocity
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    convertstate ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_convertstate-mom6_velocity.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata)

ecbuild_add_test(TARGET  ijedi_check_mom6_velocity
                 TYPE    SCRIPT
                 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_mom6_velocity.py
                 ARGS    ${CMAKE_CURRENT_BINARY_DIR}/data_generated/mom6
                 TEST_DEPENDS ijedi_convertstate_mom6_velocity)

ecbuild_add_test( TARGET  ijedi_convertstate_mom6_to_fv3
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    convertstate ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_convertstate-mom6_to_fv3.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata ijedi_setup_fv3_testdata)

ecbuild_add_test( TARGET  ijedi_convertstate_fv3_to_atlas
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    convertstate ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_convertstate-fv3_to_atlas.yaml
                  TEST_DEPENDS ijedi_setup_mom6_testdata ijedi_setup_fv3_testdata)

ecbuild_add_test( TARGET  ijedi_convertstate_fv3_to_fv3
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    convertstate ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_convertstate-fv3_to_fv3.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata)

ecbuild_add_test( TARGET  ijedi_convertstate_fv3-restart_to_fv3-restart
                  MPI     1
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    convertstate ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_convertstate-fv3-restart_to_fv3-restart.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata)

# The same conversion on a 3x2 layout through the regional (non-FMS) path
ecbuild_add_test( TARGET  ijedi_convertstate_fv3-restart_to_fv3-restart-regional
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    convertstate ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_convertstate-fv3-restart_to_fv3-restart-regional.yaml
                  TEST_DEPENDS ijedi_setup_fv3_testdata)

# Write into the files of the regional test, air_temperature under a new variable name,
# then read that variable back
ecbuild_add_test( TARGET  ijedi_convertstate_fv3-restart_to_fv3-restart-regional-inplace
                  MPI     6
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi.x>
                  ARGS    convertstate ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_convertstate-fv3-restart_to_fv3-restart-regional-inplace.yaml
                  TEST_DEPENDS ijedi_convertstate_fv3-restart_to_fv3-restart-regional)

# WW3: geometry, io and MOM6 <-> WW3 interpolation
foreach(NP 1 4)
  ecbuild_add_test( TARGET  ijedi_geometry_ww3_np${NP}
                    MPI     ${NP}
                    OMP     1
                    COMMAND $<TARGET_FILE:ijedi_test.x>
                    ARGS    geometry ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_geometry-ww3.yaml
                    TEST_DEPENDS ijedi_setup_ww3_testdata)
endforeach()

ecbuild_add_test( TARGET  ijedi_state_ww3
                  MPI     4
                  OMP     1
                  COMMAND $<TARGET_FILE:ijedi_test.x>
                  ARGS    state ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_unit_state-ww3.yaml
                  TEST_DEPENDS ijedi_setup_ww3_testdata)

foreach(CASE ww3_to_mom6 mom6_to_ww3)
  ecbuild_add_test( TARGET  ijedi_convertstate_${CASE}
                    MPI     6
                    OMP     1
                    COMMAND $<TARGET_FILE:ijedi.x>
                    ARGS    convertstate ${CMAKE_CURRENT_SOURCE_DIR}/testinput/tier1_integration_convertstate-${CASE}.yaml
                    TEST_DEPENDS ijedi_setup_ww3_testdata)
endforeach()

ecbuild_add_test(TARGET  ijedi_check_ww3_interp
                 TYPE    SCRIPT
                 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_ww3_interp.py
                 ARGS    ${CMAKE_CURRENT_BINARY_DIR}/data_generated
                 TEST_DEPENDS ijedi_convertstate_ww3_to_mom6 ijedi_convertstate_mom6_to_ww3)

# Optional, local only: the real WW3 uglo_100km mesh (expect 45166 nodes, 87369 triangles)
if(DEFINED ENV{IJEDI_WW3_FIX})
  file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/geometry-ww3-uglo_100km.yaml
       "geometry:\n  geometry_type: ww3\n  mesh file: $ENV{IJEDI_WW3_FIX}/uglo_100km.msh\n")
  ecbuild_add_test( TARGET  ijedi_geometry_ww3_uglo_100km
                    MPI     4
                    OMP     1
                    COMMAND $<TARGET_FILE:ijedi_test.x>
                    ARGS    geometry ${CMAKE_CURRENT_BINARY_DIR}/geometry-ww3-uglo_100km.yaml)
endif()
