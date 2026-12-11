/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ijedi/LinearVariableChange/LinearVariableChange.h"

#include "atlas/field.h"

#include "ijedi/Geometry/Geometry.h"
#include "ijedi/State/State.h"
#include "ijedi/VariableChange/VaderCookbook.h"
#include "mist/base/ModelData.h"
#include "oops/base/Variables.h"

namespace ijedi {

LinearVariableChange::LinearVariableChange(const Geometry & geometry,
                                           const eckit::Configuration & varchangeConfig)
    : geom_(geometry) {
  eckit::LocalConfiguration configCookbook{};
  // If config has "vader custom cookbook" then use that, else use default
  if (varchangeConfig.has("vader custom cookbook")) {
    configCookbook = varchangeConfig.getSubConfiguration("vader custom cookbook");
  } else {
    const auto cb = ijedi::vaderDefaultCookbook();
    for (const auto & [key, val] : cb) {
      configCookbook.set(key, val);
    }
  }
  eckit::LocalConfiguration config{};
  config.set(vader::configCookbookKey, configCookbook);
  // Set up model data for cookbook
  auto configModelData = mist::ModelData(geometry).modelData();
  config.set(vader::configModelVarsKey, configModelData);

  initVaderVariableChange(configCookbook, configModelData);
}

void LinearVariableChange::changeVarTraj(const State & xx, const oops::Variables & vars) {
  // Some Vader recipes need geometry fields that are not state variables: add them to a copy
  // of the trajectory, through fromFieldSet so that its variables and field metadata stay in
  // sync, before setting the linearization point.
  State traj(xx);
  atlas::FieldSet fset;
  traj.toFieldSet(fset);
  geom_.addVaderIngredients(fset);
  traj.fromFieldSet(fset);
  mist::LinearVariableChange::changeVarTraj(traj, vars);
}

}  // namespace ijedi
