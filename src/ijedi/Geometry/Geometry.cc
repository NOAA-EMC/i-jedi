#include <string>
#include <numeric>
#include <utility>
#include <vector>

#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"

#include "oops/base/Variables.h"
#include "oops/util/Logger.h"
#include "oops/util/missingValues.h"

#include "ijedi/FieldMetadata/FieldsMetadata.h"
#include "ijedi/Geometry/Geometry.h"
#include "ijedi/Geometry/base/GeometryBase.h"
#include "ijedi/Utilities/Constants.h"
#include "mist/utils/FieldMetadata.h"
#include "mist/utils/Geometry.h"
#include "mist/utils/IterationUnit.h"

// -------------------------------------------------------------------------------------------------
namespace ijedi
{
  // -----------------------------------------------------------------------------------------------
  Geometry::Geometry(const eckit::Configuration &geomConf, const eckit::mpi::Comm &comm)
      : Geometry(comm, GeometryBase::create(geomConf, comm))
  {
    // Trace
    oops::Log::trace() << "Geometry constructor starting" << std::endl;

    type_ = geomConf.getString("geometry_type");

    // Variables that are neither on one level nor on the model levels (the model data has the
    // sea-ice dimensions, if any). See variableSizes for the others.
    levelsPerVariable_ = levelOverrides(nLevels(), modelData_);

    modelData_.set("radians_to_degrees", getConstant("radians_to_degrees"));

    // Reference pressure column used by vertical localization, now chosen by "vertical
    // coordinate source". The default prefers one published by the model geometry (which can
    // follow that model's own mid-layer convention, see GeometryFV3), then mist's generic
    // hybrid-sigma version, then level indices.
    const std::string vertCoordSource =
        geomConf.getString("vertical coordinate source", "model");
    if (vertCoordSource != "model" && vertCoordSource != "hybrid sigma" &&
        vertCoordSource != "level index") {
      throw eckit::BadValue("ijedi::Geometry: 'vertical coordinate source' must be 'model', "
                            "'hybrid sigma' or 'level index'", Here());
    }

    const bool hasModelColumn = modelData_.has("vertical_coordinate_reference_pressure");
    const bool hasHybridCoeffs =
        modelData_.has("sigma_pressure_hybrid_coordinate_a_coefficient") &&
        modelData_.has("sigma_pressure_hybrid_coordinate_b_coefficient");

    if (vertCoordSource == "model" && hasModelColumn) {
      verticalCoord_ = modelData_.getDoubleVector("vertical_coordinate_reference_pressure");
    } else if (vertCoordSource != "level index" && hasHybridCoeffs) {
      const std::vector<double> ak =
          modelData_.getDoubleVector("sigma_pressure_hybrid_coordinate_a_coefficient");
      const std::vector<double> bk =
          modelData_.getDoubleVector("sigma_pressure_hybrid_coordinate_b_coefficient");
      verticalCoord_ = std::get<0>(mist::setupReferencePressure(functionspace_, ak, bk));
    } else if (vertCoordSource == "hybrid sigma") {
      throw eckit::BadValue("ijedi::Geometry: 'vertical coordinate source: hybrid sigma' needs "
                            "the hybrid-sigma ak/bk coefficients in the model data", Here());
    } else {
      verticalCoord_.resize(nLevels());
      std::iota(verticalCoord_.begin(), verticalCoord_.end(), 0.0);
    }

    // State adjustments after adding an increment: the defaults of the geometry type, or the
    // optional "state adjustments" section
    adjustmentRules_ = stateAdjustmentRules(type_, geomConf);

    // Build GeometryData
    geomData_.reset(new oops::GeometryData(functionspace_, fields_, levelsAreTopDown(), comm));

    // Grid properties for the field metadata of the State and Increment fields (mask, surface)
    setGridProperties(geometryImpl_->gridProperties());

    // Enable grid-point iteration. Default of 2 (whole columns) is what
    // oops::VerticalLocEV relies on when populating its eigenvectors.
    const int iteratorDimension = geomConf.getInt("iterator dimension", 2);
    if (iteratorDimension != 2 && iteratorDimension != 3) {
      throw eckit::BadValue("ijedi::Geometry: 'iterator dimension' must be 2 or 3", Here());
    }
    initIteratorSupport(iteratorDimension == 2 ? mist::IterationUnit::Column
                                                : mist::IterationUnit::Point);

    // Trace
    oops::Log::trace() << "Geometry constructor finished" << std::endl;
  }
  // -----------------------------------------------------------------------------------------------
  Geometry::Geometry(const eckit::mpi::Comm &comm, ModelGeometry geom)
      : mist::Geometry(comm, geom.levelsAreTopDown, geom.numberLevels),
        geometryImpl_(std::move(geom.impl))
  {
    modelData_ = std::move(geom.modelData);
    functionspace_ = std::move(geom.functionspace);
    fields_ = std::move(geom.fields);
  }
  // -----------------------------------------------------------------------------------------------
  Geometry::~Geometry()
  {
  }
  // -----------------------------------------------------------------------------------------------
  std::vector<size_t> Geometry::variableSizes(const oops::Variables &vars) const
  {
    const mist::fmd::Table &table = mist::registeredFieldMetadata();
    std::vector<size_t> sizes;
    sizes.reserve(vars.size());
    for (const auto &var : vars) {
      const std::string &name = var.name();
      const auto it = levelsPerVariable_.find(name);
      if (it != levelsPerVariable_.end()) {
        sizes.push_back(it->second);
      } else if (table.intrinsic(name).verticalLevels == mist::fmd::VerticalLevels::One) {
        sizes.push_back(1);
      } else if (isSeaIceLayerVariable(name)) {
        throw eckit::UserError("ijedi::Geometry: variable '" + name + "' is on the layers of a "
                               "sea-ice category that this geometry doesn't have", Here());
      } else {
        sizes.push_back(nLevels());
      }
    }
    return sizes;
  }
  // -----------------------------------------------------------------------------------------------
  void Geometry::print(std::ostream &os) const
  {
    // Write a general message about the geometry and the implementation provider
    os << std::endl
       << "--------------------------------------------------"
          "--------------------------------------------------";
    os << std::endl
       << "Geometry Information (from type: " + type_ + "):" << std::endl;
    geometryImpl_->print(os);
    os << std::endl
       << "--------------------------------------------------"
          "--------------------------------------------------";
  }

  // -----------------------------------------------------------------------------------------------

}  // namespace ijedi
