#pragma once

#include <string>
#include <unordered_map>

#include "mist/utils/FieldMetadata.h"

namespace eckit
{
  class Configuration;
}

namespace ijedi
{

  // -----------------------------------------------------------------------------------------------

  // The field metadata of i-jedi comes from mist: the registered mist::fmd::Table has every
  // variable with its value type, whether it is on one level, and its masking. Here are only the
  // i-jedi additions to that table, and the numbers of levels that the table can't provide.

  // The mist field metadata table for i-jedi (see Traits::fieldMetadata): the JEDI conventions
  // plus the i-jedi variables that are not in them, including the CICE per-category sea-ice
  // variables for up to maxSeaIceCategories categories.
  mist::fmd::Table fieldMetadataTable();
  inline constexpr int maxSeaIceCategories = 10;

  // The variables that are neither on one level nor on the nLevels model levels, with their
  // number of levels: the level interfaces (nLevels + 1), the soil levels, and the CICE ice and
  // snow layers of the geometry's categories (modelData: "sea ice categories", "sea ice layers",
  // "snow layers", if it has sea ice).
  std::unordered_map<std::string, size_t> levelOverrides(int nLevels,
                                                         const eckit::Configuration & modelData);

  // Whether the variable is on CICE ice or snow layers, for any category up to
  // maxSeaIceCategories: it only has a number of levels on a geometry with that category.
  bool isSeaIceLayerVariable(const std::string & name);

  // Whether the variable is a multi-level atmospheric tracer. The FV3 restart IO puts these in
  // the tracer file, and the state adjustments can clip the incremented ones at zero (see
  // State/StateAdjustments.h).
  bool isTracer(const std::string & name);

  // -----------------------------------------------------------------------------------------------

}  // namespace ijedi
