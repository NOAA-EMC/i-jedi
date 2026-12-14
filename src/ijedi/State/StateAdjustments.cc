/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ijedi/State/StateAdjustments.h"

#include <algorithm>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "eckit/config/Configuration.h"
#include "oops/util/parameters/Parameter.h"
#include "oops/util/parameters/Parameters.h"
#include "oops/util/parameters/RequiredParameter.h"

#include "ijedi/FieldMetadata/FieldsMetadata.h"
#include "ijedi/Geometry/Geometry.h"

namespace ijedi {

namespace {

// -------------------------------------------------------------------------------------------------

// As fv3-jedi's State add_increment
StateAdjustmentRules rulesFV3() {
  StateAdjustmentRules rules;
  rules.clipIncrementedTracers = true;
  rules.nearSurfaceUpdates = {
    {"air_temperature_at_2m", "air_temperature", false},
    {"water_vapor_mixing_ratio_wrt_moist_air_at_2m", "water_vapor_mixing_ratio_wrt_moist_air",
     true},
    {"eastward_wind_at_surface_adjacent_layer", "eastward_wind", false},
    {"northward_wind_at_surface_adjacent_layer", "northward_wind", false}};
  return rules;
}

// -------------------------------------------------------------------------------------------------

// Rules from the "state adjustments" section of the geometry configuration
class NearSurfaceUpdateParameters : public oops::Parameters {
  OOPS_CONCRETE_PARAMETERS(NearSurfaceUpdateParameters, Parameters)
 public:
  oops::RequiredParameter<std::string> surfaceField{"surface field", this};
  oops::RequiredParameter<std::string> incrementField{"increment field", this};
  oops::Parameter<bool> nonNegative{"non-negative", false, this};
};

class StateAdjustmentsParameters : public oops::Parameters {
  OOPS_CONCRETE_PARAMETERS(StateAdjustmentsParameters, Parameters)
 public:
  oops::Parameter<bool> clipIncrementedTracers{"clip incremented tracers", false, this};
  oops::Parameter<std::vector<NearSurfaceUpdateParameters>> nearSurfaceUpdates{
    "near-surface updates", {}, this};
};

// -------------------------------------------------------------------------------------------------

// Tracers that were incremented must not be negative
void clipIncrementedTracers(const FieldsMetadata & fieldsMeta, atlas::FieldSet & state,
                            const atlas::FieldSet & dx) {
  for (const auto & dxField : dx) {
    const std::string name = dxField.name();
    if (!state.has(name) || !fieldsMeta.getFieldMetadata(name).getIsTracer()) continue;
    auto view = atlas::array::make_view<double, 2>(state.field(name));
    for (atlas::idx_t n = 0; n < view.shape(0); ++n) {
      for (atlas::idx_t k = 0; k < view.shape(1); ++k) view(n, k) = std::max(view(n, k), 0.0);
    }
  }
}

// -------------------------------------------------------------------------------------------------

void updateNearSurfaceFields(const std::vector<NearSurfaceUpdate> & updates,
                             bool levelsAreTopDown, atlas::FieldSet & state,
                             const atlas::FieldSet & dx) {
  for (const auto & u : updates) {
    if (!state.has(u.surfaceField) || !dx.has(u.incrementField)) continue;
    auto sfc = atlas::array::make_view<double, 2>(state.field(u.surfaceField));
    const auto inc = atlas::array::make_view<const double, 2>(dx.field(u.incrementField));
    const atlas::idx_t ksurf = levelsAreTopDown ? inc.shape(1) - 1 : 0;
    for (atlas::idx_t n = 0; n < sfc.shape(0); ++n) {
      sfc(n, 0) += inc(n, ksurf);
      if (u.nonNegative) sfc(n, 0) = std::max(sfc(n, 0), 0.0);
    }
  }
}

// -------------------------------------------------------------------------------------------------

}  // namespace

// -------------------------------------------------------------------------------------------------

StateAdjustmentRules stateAdjustmentRules(const std::string & geometryType) {
  if (geometryType == "fv3") return rulesFV3();
  return StateAdjustmentRules();
}

// -------------------------------------------------------------------------------------------------

StateAdjustmentRules stateAdjustmentRules(const std::string & geometryType,
                                          const eckit::Configuration & geomConf) {
  if (!geomConf.has("state adjustments")) return stateAdjustmentRules(geometryType);
  StateAdjustmentsParameters params;
  params.validateAndDeserialize(geomConf.getSubConfiguration("state adjustments"));
  StateAdjustmentRules rules;
  rules.clipIncrementedTracers = params.clipIncrementedTracers.value();
  for (const auto & u : params.nearSurfaceUpdates.value()) {
    rules.nearSurfaceUpdates.push_back({u.surfaceField.value(), u.incrementField.value(),
                                        u.nonNegative.value()});
  }
  return rules;
}

// -------------------------------------------------------------------------------------------------

void adjustStateAfterIncrement(const StateAdjustmentRules & rules,
                               const FieldsMetadata & fieldsMeta, bool levelsAreTopDown,
                               atlas::FieldSet & state, const atlas::FieldSet & dx) {
  if (rules.clipIncrementedTracers) clipIncrementedTracers(fieldsMeta, state, dx);
  updateNearSurfaceFields(rules.nearSurfaceUpdates, levelsAreTopDown, state, dx);
}

// -------------------------------------------------------------------------------------------------

void adjustStateAfterIncrement(const Geometry & geom, atlas::FieldSet & state,
                               const atlas::FieldSet & dx) {
  adjustStateAfterIncrement(geom.adjustmentRules(), geom.getFieldMetadata(),
                            geom.geometryData().levelsAreTopDown(), state, dx);
}

// -------------------------------------------------------------------------------------------------

}  // namespace ijedi
