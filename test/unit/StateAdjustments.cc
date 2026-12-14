/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "eckit/config/LocalConfiguration.h"
#include "eckit/config/YAMLConfiguration.h"
#include "eckit/testing/Test.h"

#include "ijedi/FieldMetadata/FieldsMetadata.h"
#include "ijedi/State/StateAdjustments.h"

namespace {

const int npts = 2;
const int nlev = 3;

// Field with (npts, nlevs) values, column n holding values[n]
atlas::Field makeField(const std::string & name, const std::vector<std::vector<double>> & values) {
  const int nlevs = values[0].size();
  atlas::Field field(name, atlas::array::make_datatype<double>(),
                     atlas::array::make_shape(npts, nlevs));
  auto view = atlas::array::make_view<double, 2>(field);
  for (int n = 0; n < npts; ++n) {
    for (int k = 0; k < nlevs; ++k) view(n, k) = values[n][k];
  }
  return field;
}

double value(const atlas::FieldSet & fset, const std::string & name, int n, int k = 0) {
  return atlas::array::make_view<const double, 2>(fset.field(name))(n, k);
}

// State after the increment was added, and the increment
struct Fields {
  atlas::FieldSet state;
  atlas::FieldSet dx;
  Fields() {
    state.add(makeField("water_vapor_mixing_ratio_wrt_moist_air", {{1e-3, -1e-4, 2e-3},
                                                                   {-2e-4, 5e-4, 1e-3}}));
    state.add(makeField("cloud_liquid_water", {{-1e-5, 0.0, 0.0}, {0.0, 0.0, 0.0}}));
    state.add(makeField("rain_water", {{-1e-5, 0.0, 0.0}, {0.0, 0.0, 0.0}}));
    state.add(makeField("air_temperature", {{-1.0, 250.0, 290.0}, {200.0, 260.0, 280.0}}));
    state.add(makeField("eastward_wind", {{10.0, 5.0, 2.0}, {-8.0, -4.0, -1.0}}));
    state.add(makeField("sea_water_potential_temperature", {{-1.5, 2.0, 4.0},
                                                            {-0.5, 1.0, 3.0}}));
    state.add(makeField("air_temperature_at_2m", {{295.0}, {285.0}}));
    state.add(makeField("water_vapor_mixing_ratio_wrt_moist_air_at_2m", {{1e-3}, {2e-4}}));
    state.add(makeField("eastward_wind_at_surface_adjacent_layer", {{1.0}, {-1.0}}));

    // rain_water is not incremented
    dx.add(makeField("water_vapor_mixing_ratio_wrt_moist_air", {{0.0, -1e-4, 1e-4},
                                                                {0.0, 0.0, -5e-4}}));
    dx.add(makeField("cloud_liquid_water", {{-1e-5, 0.0, 0.0}, {0.0, 0.0, 0.0}}));
    dx.add(makeField("air_temperature", {{-1.0, 0.5, 1.5}, {0.0, -0.5, -2.0}}));
    dx.add(makeField("eastward_wind", {{0.0, 0.0, 0.25}, {0.0, 0.0, -0.5}}));
    dx.add(makeField("sea_water_potential_temperature", {{-1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}}));
  }
};

const ijedi::FieldsMetadata & fieldsMeta() {
  static const ijedi::FieldsMetadata meta(nlev, eckit::LocalConfiguration());
  return meta;
}

// -------------------------------------------------------------------------------------------------

CASE("stateAdjustments/fv3_clips_incremented_tracers_only") {
  Fields f;
  ijedi::adjustStateAfterIncrement(ijedi::stateAdjustmentRules("fv3"), fieldsMeta(), true,
                                   f.state, f.dx);
  // Incremented tracers: negative values clipped, others unchanged
  EXPECT(value(f.state, "water_vapor_mixing_ratio_wrt_moist_air", 0, 1) == 0.0);
  EXPECT(value(f.state, "water_vapor_mixing_ratio_wrt_moist_air", 1, 0) == 0.0);
  EXPECT(value(f.state, "water_vapor_mixing_ratio_wrt_moist_air", 0, 2) == 2e-3);
  EXPECT(value(f.state, "cloud_liquid_water", 0, 0) == 0.0);
  // Tracer not in the increment: unchanged
  EXPECT(value(f.state, "rain_water", 0, 0) == -1e-5);
  // Not a tracer: unchanged
  EXPECT(value(f.state, "air_temperature", 0, 0) == -1.0);
}

CASE("stateAdjustments/fv3_near_surface_fields_get_lowest_level_increment_top_down") {
  Fields f;
  ijedi::adjustStateAfterIncrement(ijedi::stateAdjustmentRules("fv3"), fieldsMeta(), true,
                                   f.state, f.dx);
  // Top-down levels: the lowest level is the last one
  EXPECT(value(f.state, "air_temperature_at_2m", 0) == 295.0 + 1.5);
  EXPECT(value(f.state, "air_temperature_at_2m", 1) == 285.0 - 2.0);
  EXPECT(value(f.state, "eastward_wind_at_surface_adjacent_layer", 0) == 1.0 + 0.25);
  EXPECT(value(f.state, "eastward_wind_at_surface_adjacent_layer", 1) == -1.0 - 0.5);
  // 2m humidity kept non-negative
  EXPECT(value(f.state, "water_vapor_mixing_ratio_wrt_moist_air_at_2m", 0) == 1e-3 + 1e-4);
  EXPECT(value(f.state, "water_vapor_mixing_ratio_wrt_moist_air_at_2m", 1) == 0.0);
}

CASE("stateAdjustments/near_surface_fields_use_first_level_bottom_up") {
  Fields f;
  ijedi::adjustStateAfterIncrement(ijedi::stateAdjustmentRules("fv3"), fieldsMeta(), false,
                                   f.state, f.dx);
  EXPECT(value(f.state, "air_temperature_at_2m", 0) == 295.0 - 1.0);
  EXPECT(value(f.state, "air_temperature_at_2m", 1) == 285.0);
}

CASE("stateAdjustments/no_rules_no_changes") {
  // Models without rules (e.g. mom6: sea_water_potential_temperature is flagged as tracer)
  for (const std::string type : {"mom6", "atlas"}) {
    Fields f;
    ijedi::adjustStateAfterIncrement(ijedi::stateAdjustmentRules(type), fieldsMeta(), true,
                                     f.state, f.dx);
    EXPECT(value(f.state, "sea_water_potential_temperature", 0, 0) == -1.5);
    EXPECT(value(f.state, "water_vapor_mixing_ratio_wrt_moist_air", 0, 1) == -1e-4);
    EXPECT(value(f.state, "air_temperature_at_2m", 0) == 295.0);
  }
}

CASE("stateAdjustments/yaml_rules_for_geometry_without_defaults") {
  const eckit::YAMLConfiguration geomConf(std::string(R"(
geometry_type: atlas
state adjustments:
  clip incremented tracers: true
  near-surface updates:
  - surface field: air_temperature_at_2m
    increment field: air_temperature
)"));
  Fields f;
  ijedi::adjustStateAfterIncrement(ijedi::stateAdjustmentRules("atlas", geomConf), fieldsMeta(),
                                   true, f.state, f.dx);
  EXPECT(value(f.state, "water_vapor_mixing_ratio_wrt_moist_air", 0, 1) == 0.0);
  EXPECT(value(f.state, "air_temperature_at_2m", 0) == 295.0 + 1.5);
  // Not listed in the yaml rules: unchanged
  EXPECT(value(f.state, "eastward_wind_at_surface_adjacent_layer", 0) == 1.0);
}

CASE("stateAdjustments/yaml_rules_replace_defaults") {
  // An empty section turns off the fv3 defaults
  const eckit::YAMLConfiguration geomConf(std::string("state adjustments: {}"));
  Fields f;
  ijedi::adjustStateAfterIncrement(ijedi::stateAdjustmentRules("fv3", geomConf), fieldsMeta(),
                                   true, f.state, f.dx);
  EXPECT(value(f.state, "water_vapor_mixing_ratio_wrt_moist_air", 0, 1) == -1e-4);
  EXPECT(value(f.state, "air_temperature_at_2m", 0) == 295.0);
}

CASE("stateAdjustments/no_yaml_rules_uses_defaults") {
  const eckit::YAMLConfiguration geomConf(std::string("geometry_type: fv3"));
  Fields f;
  ijedi::adjustStateAfterIncrement(ijedi::stateAdjustmentRules("fv3", geomConf), fieldsMeta(),
                                   true, f.state, f.dx);
  EXPECT(value(f.state, "water_vapor_mixing_ratio_wrt_moist_air", 0, 1) == 0.0);
  EXPECT(value(f.state, "air_temperature_at_2m", 0) == 295.0 + 1.5);
}

CASE("stateAdjustments/yaml_rules_need_increment_field") {
  const eckit::YAMLConfiguration geomConf(std::string(R"(
state adjustments:
  near-surface updates:
  - surface field: air_temperature_at_2m
)"));
  EXPECT_THROWS(ijedi::stateAdjustmentRules("atlas", geomConf));
}

}  // namespace

int main(int argc, char ** argv) { return eckit::testing::run_tests(argc, argv); }
