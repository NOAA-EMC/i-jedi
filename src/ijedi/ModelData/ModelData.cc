/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ijedi/ModelData/ModelData.h"

#include "eckit/config/Configuration.h"
#include "eckit/config/LocalConfiguration.h"

#include "ijedi/Geometry/Geometry.h"
#include "ijedi/Utilities/Constants.h"
#include "ijedi/VariableChange/VaderCookbook.h"

namespace ijedi {

ModelData::ModelData(const Geometry & geometry)
    : mist::ModelData(geometry),
      cookbook_(vaderDefaultCookbook()),
      recipeParameters_(vaderDefaultRecipeParameters()) {}

ModelData::ModelData(const Geometry & geometry, const eckit::Configuration & varchangeConfig)
    : ModelData(geometry) {
  if (varchangeConfig.has("vader custom cookbook")) {
    const eckit::LocalConfiguration custom =
        varchangeConfig.getSubConfiguration("vader custom cookbook");
    cookbook_.clear();
    recipeParameters_.clear();
    for (const auto & key : custom.keys()) {
      cookbook_[key] = custom.getStringVector(key);
    }
  }

  // Recipe parameters from the yaml `vader: recipe parameters` list. mist rejects parameters for
  // a recipe that is not in the cookbook.
  if (varchangeConfig.has("vader")) {
    const eckit::LocalConfiguration vader = varchangeConfig.getSubConfiguration("vader");
    if (vader.has("recipe parameters")) {
      for (const auto & params : vader.getSubConfigurations("recipe parameters")) {
        recipeParameters_[params.getString("recipe name")] = params;
      }
    }
  }
}

mist::VaderCookbook ModelData::vaderCookbook() const { return cookbook_; }

mist::VaderRecipeParameters ModelData::vaderRecipeParameters() const {
  return recipeParameters_;
}

mist::VaderConstants ModelData::vaderConstants() const {
  // i-jedi's (fv3-jedi) constants. The ozone molar mass is backed out of constoz, so that
  // VaderConstants gives back the same constoz.
  const double molarMassDryAir = getConstant("airmw") * 1.e-3;
  const double molarMassOzone = molarMassDryAir * 1.e6 / getConstant("constoz");
  return mist::VaderConstants(getConstant("grav"), getConstant("rdry"), getConstant("rvap"),
                              getConstant("cpdry"), 1.e5, molarMassDryAir, molarMassOzone);
}

}  // namespace ijedi
