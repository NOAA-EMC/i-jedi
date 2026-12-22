#include <algorithm>
#include <memory>
#include <sstream>
#include <string>

#include "eckit/config/Configuration.h"
#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"

#include "atlas/array.h"
#include "atlas/option.h"

#include "ijedi/Geometry/atlas/GeometryAtlas.h"
#include "ijedi/Geometry/base/GeometryBase.h"
#include "ijedi/Geometry/fv3/GeometryFV3.h"
#include "ijedi/Geometry/gsibec/GeometryGsibec.h"
#include "ijedi/Geometry/mpas/GeometryMPAS.h"
#include "ijedi/Geometry/mom6/GeometryMOM6.h"
#include "ijedi/Geometry/ww3/GeometryWW3.h"

namespace ijedi
{
  ModelGeometry GeometryBase::create(const eckit::Configuration &geomConf,
                                     const eckit::mpi::Comm &comm)
  {
    // Check the type
    if (!geomConf.has("geometry_type"))
    {
      // Abort
      std::stringstream errorMsg;
      errorMsg << "Geometry type (geometry_type) not specified in configuration.";
      throw eckit::BadValue(errorMsg.str(), Here());
    }

    ModelGeometry geom;
    geom.impl = create(geomConf, comm, geom.modelData, geom.functionspace, geom.fields,
                       geom.levelsAreTopDown, geom.numberLevels);
    return geom;
  }

  std::shared_ptr<GeometryBase> GeometryBase::create(const eckit::Configuration &geomConf,
                                                     const eckit::mpi::Comm &comm,
                                                     eckit::LocalConfiguration &geomVars,
                                                     atlas::FunctionSpace &functionSpace,
                                                     atlas::FieldSet &fieldSet,
                                                     bool &levelsAreTopDown, int &numLevels)
  {
    // Get the type
    std::string type;
    type = geomConf.getString("geometry_type");

    if (type == "fv3")
    {
      return std::make_shared<GeometryFV3>(geomConf, comm, geomVars, functionSpace, fieldSet,
                                           levelsAreTopDown, numLevels);
    }
    if (type == "mpas")
    {
      return std::make_shared<GeometryMPAS>(geomConf, comm, geomVars, functionSpace, fieldSet,
                                            levelsAreTopDown, numLevels);
    }
    if (type == "mom6")
    {
      return std::make_shared<GeometryMOM6>(geomConf, comm, geomVars, functionSpace, fieldSet,
                                            levelsAreTopDown, numLevels);
    }
    if (type == "ww3")
    {
      return std::make_shared<GeometryWW3>(geomConf, comm, geomVars, functionSpace, fieldSet,
                                           levelsAreTopDown, numLevels);
    }
    if (type == "atlas")
    {
      return std::make_shared<GeometryAtlas>(geomConf, comm, geomVars, functionSpace, fieldSet,
                                             levelsAreTopDown, numLevels);
    }
    if (type == "gsibec")
    {
      return std::make_shared<GeometryGsibec>(geomConf, comm, geomVars, functionSpace, fieldSet,
                                              levelsAreTopDown, numLevels);
    }

    throw eckit::BadValue("Unsupported geometry type: " + type,
                          Here());
  }

  void GeometryBase::addBroadcastIngredient(const atlas::FieldSet &geomFields,
                                            const std::string &geomName,
                                            const std::string &ingredientName,
                                            int nlevels, atlas::FieldSet &fset)
  {
    if (fset.has(ingredientName) || !geomFields.has(geomName)) return;
    const atlas::Field &src = geomFields.field(geomName);
    atlas::Field dst = src.functionspace().createField<double>(
        atlas::option::name(ingredientName) | atlas::option::levels(nlevels));
    const auto srcView = atlas::array::make_view<double, 2>(src);
    auto dstView = atlas::array::make_view<double, 2>(dst);
    for (atlas::idx_t n = 0; n < dst.shape(0); ++n)
    {
      for (int k = 0; k < nlevels; ++k)
      {
        dstView(n, k) = srcView(n, 0);
      }
    }
    fset.add(dst);
  }

  void GeometryBase::addObservableDomainMask(const atlas::FieldSet &geomFields,
                                             atlas::FieldSet &fset)
  {
    const std::string name = "observable_domain_mask";
    if (fset.has(name)) return;
    if (geomFields.has(name)) {
      addBroadcastIngredient(geomFields, name, name, 1, fset);
      return;
    }
    atlas::Field mask = fset.field(0).functionspace().createField<double>(
        atlas::option::name(name) | atlas::option::levels(1));
    atlas::array::make_view<double, 2>(mask).assign(0.0);
    fset.add(mask);
  }

}  // namespace ijedi
