/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

namespace atlas {
class FieldSet;
}  // namespace atlas

namespace oops {
class Variables;
}  // namespace oops

namespace ijedi {

/// \brief Add the requested variables that are a constant everywhere (e.g. CO2 for CRTM) to
///        \p fset, unless it already has them. These are not variable changes, so they are set
///        here instead of with a Vader recipe.
void addConstantFields(const oops::Variables & vars, int nLevels, atlas::FieldSet & fset);

}  // namespace ijedi
