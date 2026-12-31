/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ijedi/VariableChange/ConstantFields.h"

#include <map>
#include <string>

#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/functionspace.h"
#include "ijedi/Utilities/Constants.h"
#include "oops/base/Variables.h"

namespace ijedi {

namespace {

// Variables on model levels and the name of their constant in Constants.cc
const std::map<std::string, std::string> constantFields = {
    {"mole_fraction_of_carbon_dioxide_in_air", "co2"}};

}  // namespace

void addConstantFields(const oops::Variables & vars, int nLevels, atlas::FieldSet & fset) {
  for (const auto & [name, constant] : constantFields) {
    if (vars.has(name) && !fset.has(name)) {
      atlas::Field field = fset[0].functionspace().createField<double>(
          atlas::option::name(name) | atlas::option::levels(nLevels));
      atlas::array::make_view<double, 2>(field).assign(getConstant(constant));
      fset.add(field);
    }
  }
}

}  // namespace ijedi
