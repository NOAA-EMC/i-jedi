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
///        are hard-coded by geometry type in StateAdjustments.cc (see rulesFV3).
struct StateAdjustmentRules {
  /// Clip the incremented fields flagged as tracers in the field metadata at zero
  bool clipIncrementedTracers = false;
  std::vector<NearSurfaceUpdate> nearSurfaceUpdates;
};

/// \brief Rules for a geometry type; models without rules get none (no adjustments).
StateAdjustmentRules stateAdjustmentRules(const std::string & geometryType);

/// \brief Apply \p rules to \p state after the increment \p dx (on the same grid) was added.
void adjustStateAfterIncrement(const StateAdjustmentRules & rules,
                               const FieldsMetadata & fieldsMeta, bool levelsAreTopDown,
                               atlas::FieldSet & state, const atlas::FieldSet & dx);

/// \brief Apply the rules of the geometry type of \p geom.
void adjustStateAfterIncrement(const Geometry & geom, atlas::FieldSet & state,
                               const atlas::FieldSet & dx);

}  // namespace ijedi
