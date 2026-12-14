/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <string>

#include "atlas/field/FieldSet.h"
#include "atlas/functionspace/FunctionSpace.h"
#include "oops/util/parameters/RequiredParameter.h"
#include "vader/RecipeBase.h"

namespace ijedi {

// -------------------------------------------------------------------------------------------------

class SurfaceSeaWaterVelocity_AParameters : public vader::RecipeParametersBase {
  OOPS_CONCRETE_PARAMETERS(SurfaceSeaWaterVelocity_AParameters, RecipeParametersBase)

 public:
  oops::RequiredParameter<std::string> name{"recipe name", this};
};

// -------------------------------------------------------------------------------------------------

/// Names of the eastward surface current recipe
struct SurfaceEastwardSeaWaterVelocityNames {
  static const char Recipe[];      // SurfaceEastwardSeaWaterVelocity_A
  static const char Product[];     // surface_eastward_sea_water_velocity
  static const char Ingredient[];  // eastward_sea_water_velocity
};

/// Names of the northward surface current recipe
struct SurfaceNorthwardSeaWaterVelocityNames {
  static const char Recipe[];      // SurfaceNorthwardSeaWaterVelocity_A
  static const char Product[];     // surface_northward_sea_water_velocity
  static const char Ingredient[];  // northward_sea_water_velocity
};

// -------------------------------------------------------------------------------------------------

/*! \brief Recipe for a surface sea-water velocity component
 *
 *  \details For now, just use the first (top) level of the 3D velocity component, as
 *           SeaSurfaceTemperature_A does for temperature. vader requires one product per
 *           recipe, so the eastward and northward components are two instantiations.
 */
template <typename NAMES>
class SurfaceSeaWaterVelocity_A : public vader::RecipeBase {
 public:
    typedef SurfaceSeaWaterVelocity_AParameters Parameters_;

    SurfaceSeaWaterVelocity_A(const Parameters_ &, const vader::VaderConfigVars &);

    // Recipe base class overrides
    bool hasTLAD() const override { return true; }
    std::string name() const override;
    oops::Variable product() const override;
    oops::Variables ingredients() const override;
    size_t productLevels(const atlas::FieldSet &) const override;
    atlas::FunctionSpace productFunctionSpace(const atlas::FieldSet &) const override;
    void executeNL(atlas::FieldSet &) override;
    void executeTL(atlas::FieldSet &, const atlas::FieldSet &) override;
    void executeAD(atlas::FieldSet &, const atlas::FieldSet &) override;

 private:
    const vader::VaderConfigVars & configVariables_;
};

typedef SurfaceSeaWaterVelocity_A<SurfaceEastwardSeaWaterVelocityNames>
        SurfaceEastwardSeaWaterVelocity_A;
typedef SurfaceSeaWaterVelocity_A<SurfaceNorthwardSeaWaterVelocityNames>
        SurfaceNorthwardSeaWaterVelocity_A;

// -------------------------------------------------------------------------------------------------

}  // namespace ijedi
