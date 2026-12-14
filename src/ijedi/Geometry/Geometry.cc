#include <string>
#include <numeric>
#include <utility>

#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"

#include "oops/base/Variables.h"
#include "oops/util/Logger.h"
#include "oops/util/missingValues.h"

#include "ijedi/Geometry/Geometry.h"
#include "ijedi/Geometry/base/GeometryBase.h"
#include "ijedi/Utilities/Constants.h"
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

    // Construct the fields metadata object using numLevels and the model data (e.g. the sea-ice
    // dimensions) from the geometry implementation
    fieldsMeta_ = std::make_shared<FieldsMetadata>(nLevels(), modelData_);

    // Set up levels information for each variable using the fields metadata
    levelsPerVariable_ = fieldsMeta_->levelsPerVariable();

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
