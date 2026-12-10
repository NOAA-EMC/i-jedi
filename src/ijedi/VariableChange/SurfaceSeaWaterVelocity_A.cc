/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ijedi/VariableChange/SurfaceSeaWaterVelocity.h"

#include <string>
#include <vector>

#include "oops/util/for_each.h"
#include "oops/util/Logger.h"

namespace ijedi
{
// ------------------------------------------------------------------------------------------------

const char SurfaceEastwardSeaWaterVelocityNames::Recipe[] = "SurfaceEastwardSeaWaterVelocity_A";
const char SurfaceEastwardSeaWaterVelocityNames::Product[] = "surface_eastward_sea_water_velocity";
const char SurfaceEastwardSeaWaterVelocityNames::Ingredient[] = "eastward_sea_water_velocity";

const char SurfaceNorthwardSeaWaterVelocityNames::Recipe[] = "SurfaceNorthwardSeaWaterVelocity_A";
const char SurfaceNorthwardSeaWaterVelocityNames::Product[] =
                                                          "surface_northward_sea_water_velocity";
const char SurfaceNorthwardSeaWaterVelocityNames::Ingredient[] = "northward_sea_water_velocity";

// Register the makers
static vader::RecipeMaker<SurfaceEastwardSeaWaterVelocity_A>
                    makerSurfaceEastwardSeaWaterVelocity_(
                    SurfaceEastwardSeaWaterVelocityNames::Recipe);
static vader::RecipeMaker<SurfaceNorthwardSeaWaterVelocity_A>
                    makerSurfaceNorthwardSeaWaterVelocity_(
                    SurfaceNorthwardSeaWaterVelocityNames::Recipe);

// ------------------------------------------------------------------------------------------------

template <typename NAMES>
SurfaceSeaWaterVelocity_A<NAMES>::SurfaceSeaWaterVelocity_A(const Parameters_ & params,
                             const vader::VaderConfigVars & configVariables):
                                            configVariables_{configVariables}
{
    oops::Log::trace() << NAMES::Recipe << "::" << NAMES::Recipe << "(params)" << std::endl;
}

template <typename NAMES>
std::string SurfaceSeaWaterVelocity_A<NAMES>::name() const
{
    return NAMES::Recipe;
}

template <typename NAMES>
oops::Variable SurfaceSeaWaterVelocity_A<NAMES>::product() const
{
    return oops::Variable{NAMES::Product};
}

template <typename NAMES>
oops::Variables SurfaceSeaWaterVelocity_A<NAMES>::ingredients() const
{
    return oops::Variables{std::vector<std::string>{NAMES::Ingredient}};
}

template <typename NAMES>
size_t SurfaceSeaWaterVelocity_A<NAMES>::productLevels(const atlas::FieldSet & afieldset) const
{
    return 1;
}

template <typename NAMES>
atlas::FunctionSpace SurfaceSeaWaterVelocity_A<NAMES>::productFunctionSpace
                                                (const atlas::FieldSet & afieldset) const
{
    return afieldset.field(NAMES::Ingredient).functionspace();
}

// -------------------------------------------------------------------------------------------------

template <typename NAMES>
void SurfaceSeaWaterVelocity_A<NAMES>::executeNL(atlas::FieldSet & afieldset)
{
    oops::Log::trace() << "entering " << NAMES::Recipe << "::executeNL function" << std::endl;

    atlas::Field velocity = afieldset.field(NAMES::Ingredient);
    atlas::Field surface_velocity = afieldset.field(NAMES::Product);

    util::for_each_column(
        [&](
            const auto u,
            auto us) {
                // For now, just use the first (top) level of the velocity component
                us(0) = u(0);
            },
        velocity,
        surface_velocity);

    oops::Log::trace() << "leaving " << NAMES::Recipe << "::executeNL function" << std::endl;
}

// -------------------------------------------------------------------------------------------------

template <typename NAMES>
void SurfaceSeaWaterVelocity_A<NAMES>::executeTL(atlas::FieldSet & afieldsetTL,
                                                 const atlas::FieldSet & afieldsetTraj) {
    oops::Log::trace() << "entering " << NAMES::Recipe << "::executeTL function" << std::endl;

    atlas::Field velocity_tl = afieldsetTL.field(NAMES::Ingredient);
    atlas::Field surface_velocity_tl = afieldsetTL.field(NAMES::Product);

    util::for_each_column(
        [&](
            const auto du,
            auto dus) {
                dus(0) = du(0);
            },
        velocity_tl,
        surface_velocity_tl);

    oops::Log::trace() << "leaving " << NAMES::Recipe << "::executeTL function" << std::endl;
}

// -------------------------------------------------------------------------------------------------

template <typename NAMES>
void SurfaceSeaWaterVelocity_A<NAMES>::executeAD(atlas::FieldSet & afieldsetAD,
                                                 const atlas::FieldSet & afieldsetTraj) {
    oops::Log::trace() << "entering " << NAMES::Recipe << "::executeAD function" << std::endl;

    atlas::Field velocity_ad = afieldsetAD.field(NAMES::Ingredient);
    atlas::Field surface_velocity_ad = afieldsetAD.field(NAMES::Product);

    util::for_each_column(
        [&](
            auto du,
            auto dus) {
                du(0) += dus(0);
                dus(0) = 0.;
            },
        velocity_ad,
        surface_velocity_ad);

    oops::Log::trace() << "leaving " << NAMES::Recipe << "::executeAD function" << std::endl;
}

// -------------------------------------------------------------------------------------------------

template class SurfaceSeaWaterVelocity_A<SurfaceEastwardSeaWaterVelocityNames>;
template class SurfaceSeaWaterVelocity_A<SurfaceNorthwardSeaWaterVelocityNames>;

}  // namespace ijedi
