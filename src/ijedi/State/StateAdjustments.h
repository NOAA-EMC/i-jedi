/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <string>
#include <vector>

namespace atlas {
class FieldSet;
}  // namespace atlas

namespace eckit {
class Configuration;
}  // namespace eckit

namespace ijedi {

class FieldsMetadata;
class Geometry;

/// \brief A near-surface field that gets the increment of the lowest model level of another
///        field, optionally kept non-negative.
struct NearSurfaceUpdate {
  std::string surfaceField;
  std::string incrementField;
  bool nonNegative;
};

/// \brief Adjustments of a state after an increment was added to it. The rules for each model
///        are hard-coded by geometry type in StateAdjustments.cc (see rulesFV3), and can be
///        replaced by a "state adjustments" section in the geometry configuration.
struct StateAdjustmentRules {
  /// Clip the incremented fields flagged as tracers in the field metadata at zero
  bool clipIncrementedTracers = false;
  std::vector<NearSurfaceUpdate> nearSurfaceUpdates;
};

/// \brief Rules for a geometry type; models without rules get none (no adjustments).
StateAdjustmentRules stateAdjustmentRules(const std::string & geometryType);

/// \brief Rules from the "state adjustments" section of \p geomConf if it has one (replacing the
///        rules of \p geometryType), else the rules of \p geometryType.
StateAdjustmentRules stateAdjustmentRules(const std::string & geometryType,
                                          const eckit::Configuration & geomConf);

/// \brief Apply \p rules to \p state after the increment \p dx (on the same grid) was added.
void adjustStateAfterIncrement(const StateAdjustmentRules & rules,
                               const FieldsMetadata & fieldsMeta, bool levelsAreTopDown,
                               atlas::FieldSet & state, const atlas::FieldSet & dx);

/// \brief Apply the rules of \p geom.
void adjustStateAfterIncrement(const Geometry & geom, atlas::FieldSet & state,
                               const atlas::FieldSet & dx);

}  // namespace ijedi
