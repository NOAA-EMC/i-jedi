#pragma once

#include "atlas/field/FieldSet.h"

#include "eckit/config/LocalConfiguration.h"

namespace ijedi
{
  class Geometry;
  class IoFV3RestartParameters;

  // Regional (single tile) FV3 restart read and write without FMS, ported from the
  // use_fms_lib: false path of fv3-jedi (read_restart_fields_reg and write_restart_all_reg in
  // fv3jedi_io_fms2_mod.f90). Each 2D slab (one level of one variable) is read or written whole
  // by one rank and scattered to, or gathered from, the compute domains in two phases.
  void readFV3RegionalRestart(const Geometry &, const IoFV3RestartParameters &,
                              atlas::FieldSet &, const eckit::LocalConfiguration &,
                              const eckit::LocalConfiguration &);
  void writeFV3RegionalRestart(const Geometry &, const IoFV3RestartParameters &,
                               const atlas::FieldSet &, const eckit::LocalConfiguration &,
                               const eckit::LocalConfiguration &);

}  // namespace ijedi
