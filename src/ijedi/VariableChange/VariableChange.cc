/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ijedi/VariableChange/VariableChange.h"

#include "atlas/field.h"
#include "eckit/config/Configuration.h"
#include "eckit/config/LocalConfiguration.h"
#include "ijedi/VariableChange/VaderCookbook.h"
#include "ijedi/Geometry/Geometry.h"
#include "ijedi/State/State.h"
#include "mist/base/ModelData.h"
#include "oops/base/Variables.h"
#include "oops/util/Logger.h"

namespace ijedi {

VariableChange::VariableChange(const eckit::Configuration & varchangeConfig,
                               const Geometry & geometry) : geom_(geometry) {
  oops::Log::trace() << "ijedi::VariableChange::VariableChange starting" << std::endl;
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
  // Set up model data for cookbook
  auto configModelData = mist::ModelData(geometry).modelData();

  initVaderVariableChange(configCookbook, configModelData);
  oops::Log::trace() << "ijedi::VariableChange::VariableChange done" << std::endl;
}

void VariableChange::changeVar(State & xx, const oops::Variables & vars) const {
  oops::Log::trace() << "ijedi::VariableChange::changeVar starting" << std::endl;

  // Several Vader recipes (e.g. SeaWaterTemperature_A) need geometry fields (latitude,
  // longitude, sea_area_fraction) that are not state variables. Add them to the State through
  // fromFieldSet, so that its variables and field metadata stay in sync; mist's changeVar keeps
  // only the requested variables, which removes them again. Skip this when no change is needed:
  // mist then returns early, which would leave them in the State.
  if (!(vars == xx.variables())) {
    atlas::FieldSet fset;
    xx.toFieldSet(fset);
    geom_.addVaderIngredients(fset);
    xx.fromFieldSet(fset);
  }

  mist::VariableChange::changeVar(xx, vars);
  oops::Log::trace() << "ijedi::VariableChange::changeVar done" << std::endl;
}

void VariableChange::changeVarInverse(State & xx, const oops::Variables & vars) const {
  throw eckit::NotImplemented("ijedi::VariableChange::changeVarInverse is not implemented", Here());
}

void VariableChange::print(std::ostream & os) const {}

}  // namespace ijedi
