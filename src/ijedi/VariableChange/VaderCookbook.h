/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <map>
#include <string>
#include <vector>

#include "eckit/config/LocalConfiguration.h"

namespace ijedi {

std::map<std::string, std::vector<std::string>> vaderDefaultCookbook();

// Parameters for the recipes in the default cookbook
std::map<std::string, eckit::LocalConfiguration> vaderDefaultRecipeParameters();

}  // namespace ijedi
