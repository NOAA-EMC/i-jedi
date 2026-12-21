# Standalone unit tests (no YAML or test data needed)
ecbuild_add_test( TARGET  ijedi_unit_swap_io_member
                  SOURCES SwapIoMember.cc
                  LIBS    ijedi eckit )

# Generic NetCDF read and in-place update (Io/utils/Netcdf) on an MPAS-like restart
ecbuild_add_test( TARGET  ijedi_unit_update_netcdf
                  SOURCES UpdateNetcdf.cc
                  MPI     4
                  LIBS    ijedi eckit atlas NetCDF::NetCDF_C )

# Model-specific state adjustments after adding an increment (State/StateAdjustments)
ecbuild_add_test( TARGET  ijedi_unit_state_adjustments
                  SOURCES StateAdjustments.cc
                  LIBS    ijedi eckit atlas )
