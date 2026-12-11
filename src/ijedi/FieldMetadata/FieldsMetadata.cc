#include <iostream>
#include <map>
#include <string>
#include <utility>

#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"
#include "ijedi/FieldMetadata/FieldsMetadata.h"
#include "mist/utils/FieldConventions.h"
#include "ijedi/FieldMetadata/FieldsMetadataDefault.h"
#include "ijedi/FieldMetadata/FieldsMetadataMarine.h"

// -------------------------------------------------------------------------------------------------

namespace ijedi
{

  // -----------------------------------------------------------------------------------------------

  FieldsMetadata::FieldsMetadata(const int nlev, const eckit::Configuration &modelData)
    : longNames_()
  {
    // Set the default metadata
    // ------------------------
    setMetadata(fieldsMetadata_, nlev);

    // Marine fields that depend on the geometry (CICE per-category sea ice)
    // ---------------------------------------------------------------------
    setMetadataMarine(fieldsMetadata_, nlev, modelData);

    // Create vector of the field long names
    // -------------------------------------
    for (const auto &field : fieldsMetadata_)
    {
      longNames_.push_back(field.first);
    }
  }

  // -----------------------------------------------------------------------------------------------

  FieldMetadata FieldsMetadata::getFieldMetadata(const std::string &longName) const
  {
    // Check that fieldsMetadata_ has longName in the keys and abort if not
    ASSERT_MSG(fieldsMetadata_.find(longName) != fieldsMetadata_.end(),
               "FieldMetadata error. Field \"" + longName + "\" not found in map. Ensure that " +
                   "the field is listed in FieldMetadataDefault.h");
    // Return Field Metadata
    return fieldsMetadata_.find(longName)->second;
  }

  // -----------------------------------------------------------------------------------------------

  std::unordered_map<std::string, size_t> FieldsMetadata::levelsPerVariable() const {
    std::unordered_map<std::string, size_t> levelsMap;
    for (const auto &field : fieldsMetadata_) {
      levelsMap[field.first] = field.second.getNumLevls();
    }
    return levelsMap;
  }

  // -----------------------------------------------------------------------------------------------

  mist::fmd::Table FieldsMetadata::fieldMetadataTable()
  {
    // All i-jedi variables, independent of any geometry. The number of model levels only sets the
    // level counts, which the table doesn't use. The CICE per-category variables are added for up
    // to maxSeaIceCategories categories; their ice and snow layers are multi-level ("model").
    const int nlev = 2;
    std::map<std::string, FieldMetadata> all;
    setMetadata(all, nlev);
    eckit::LocalConfiguration seaIce;
    seaIce.set("sea ice categories", maxSeaIceCategories);
    seaIce.set("sea ice layers", 2);
    seaIce.set("snow layers", 2);
    setMetadataMarine(all, nlev, seaIce);

    const auto & conventions = mist::fmd::conventions();
    mist::fmd::Table table = mist::fmd::Table::fromConventions();
    for (const auto & [name, meta] : all) {
      const mist::fmd::ValueType valueType =
          meta.getDataKind() == "integer"   ? mist::fmd::ValueType::Categorical
          : meta.getVectType() == "direction" ? mist::fmd::ValueType::Direction
                                              : mist::fmd::ValueType::Continuous;
      const mist::fmd::Intrinsic intrinsic{
          valueType,
          meta.isSingleLevel() ? mist::fmd::VerticalLevels::One : mist::fmd::VerticalLevels::Model,
          mist::fmd::Masking::ByGrid};
      const auto it = conventions.find(name);
      if (it == conventions.end()) {
        table.add(name, intrinsic);
        continue;
      }
      // In the conventions: they set the masking, which i-jedi has no entry for; the value type
      // (kind and vtype) and levels must agree with i-jedi's.
      const mist::fmd::Intrinsic & conv = it->second;
      if (conv.valueType != intrinsic.valueType ||
          conv.verticalLevels != intrinsic.verticalLevels) {
        throw eckit::UserError("ijedi::FieldsMetadata: variable '" + name + "' has a different "
                               "kind, vector type or number of levels in FieldsMetadataDefault.h "
                               "than in the mist field conventions", Here());
      }
    }
    return table;
  }

  // -----------------------------------------------------------------------------------------------

}  // namespace ijedi

// -------------------------------------------------------------------------------------------------
