/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <string>

#include "mist/base/ModelData.h"

namespace eckit {
class Configuration;
class LocalConfiguration;
}  // namespace eckit

namespace ijedi {

class Geometry;

// The vader cookbook and constants i-jedi chooses for its variable changes
class ModelData : public mist::ModelData {
 public:
  static const std::string classname() { return "ijedi::ModelData"; }

  explicit ModelData(const Geometry &);
  // Uses "vader custom cookbook" from a variable-change configuration, when it has one
  ModelData(const Geometry &, const eckit::Configuration &);

  mist::VaderCookbook vaderCookbook() const override;
  mist::VaderRecipeParameters vaderRecipeParameters() const override;
  mist::VaderConstants vaderConstants() const override;
  eckit::LocalConfiguration modelData() const override;

 private:
  mist::VaderCookbook cookbook_;
  mist::VaderRecipeParameters recipeParameters_;
};

}  // namespace ijedi
