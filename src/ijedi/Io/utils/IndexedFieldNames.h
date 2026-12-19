#pragma once

#include <string>
#include <vector>

#include "eckit/config/Configuration.h"

namespace ijedi {

/// Indexed "field io names": one file variable holds a family of JEDI fields along an extra
/// file dimension (the "index dimension", e.g. the CICE categories ncat), and a JEDI field may
/// take its levels from several file variables. A key with "%k%" is a pattern over the JEDI
/// names; "%k%" stands for the 1-based index along the index dimension. In the value, "%l…%"
/// (one or more l) stands for the 1-based level of the JEDI field, zero-padded to the number of
/// l's: level l of the field is that file variable. For example
///
///   field io names:
///     sea_ice_category%k%_area_fraction: aicen    # sea_ice_category3_area_fraction = aicen(3,:,:)
///     sea_ice_category%k%_enthalpy: qice%lll%     # level 2 of sea_ice_category3_enthalpy
///                                                 #   = qice002(3,:,:)
///
/// A plain key (no "%k%") is an ordinary field io name and takes precedence over the patterns.
struct IndexedFieldName {
  int index = 0;                       // 1-based index along the index dimension
  std::vector<std::string> fileVars;   // file variable of each level of the field
};

/// True if the "field io names" key is an indexed pattern (contains "%k%").
bool isIndexedPattern(const std::string & key);

/// If the JEDI name matches the pattern (the key with "%k%" replaced by a positive integer),
/// return true and set the index.
bool matchIndexedPattern(const std::string & pattern, const std::string & name, int & index);

/// Resolve the JEDI field name (with nLevels levels) against the indexed patterns of the
/// "field io names"; false if it is not an indexed field (a plain key of the same name, or no
/// matching pattern). Throws if several patterns match, or if a pattern without "%l…%" is used
/// by a field with more than one level.
bool resolveIndexedFieldName(const eckit::Configuration & fieldIoNames, const std::string & name,
                             int nLevels, IndexedFieldName & resolved);

}  // namespace ijedi
