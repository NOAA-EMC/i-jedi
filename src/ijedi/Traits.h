#pragma once

#include <string>

#include "ijedi/FieldMetadata/FieldsMetadata.h"
#include "ijedi/Geometry/Geometry.h"
#include "ijedi/Increment/Increment.h"
#include "ijedi/LinearModel/LinearModel.h"
#include "ijedi/LinearVariableChange/LinearVariableChange.h"
#include "ijedi/Model/Model.h"
#include "ijedi/ModelData/ModelData.h"
#include "ijedi/State/State.h"
#include "ijedi/VariableChange/VariableChange.h"

#include "mist/base/ErrorCovariance.h"
#include "mist/base/ModelAuxControl.h"
#include "mist/base/ModelAuxCovariance.h"
#include "mist/base/ModelAuxIncrement.h"
#include "mist/base/ModelData.h"
#include "mist/utils/FieldMetadata.h"

#include "oops/base/ModelSpaceCovarianceBase.h"
#include "oops/generic/UnstructuredInterpolator.h"
#include "oops/interface/ErrorCovariance.h"

namespace ufo {
template<typename ITERATOR> class ObsLocalization;
}

namespace ijedi
{

  struct Traits
  {
    static std::string name() { return "ijedi"; }

    typedef ijedi::Geometry                  Geometry;
    typedef mist::GeometryIterator           GeometryIterator;
    typedef ijedi::State                     State;
    typedef ijedi::Increment                 Increment;
    typedef ijedi::ModelData                 ModelData;
    typedef ijedi::VariableChange            VariableChange;
    typedef ijedi::LinearVariableChange      LinearVariableChange;
    typedef ijedi::Model                     Model;
    typedef ijedi::LinearModel               LinearModel;
    typedef mist::ModelAuxControl            ModelAuxControl;
    typedef mist::ModelAuxIncrement          ModelAuxIncrement;
    typedef mist::ModelAuxCovariance         ModelAuxCovariance;
    typedef oops::UnstructuredInterpolator   LocalInterpolator;
    typedef ufo::ObsLocalization<mist::GeometryIterator> ObsLocalization;

    static void registerModels() {}
    static void registerLinearModels() {}
    static void registerCovariances()
    {
      static oops::CovarMaker<Traits, oops::ErrorCovariance<Traits, mist::ErrorCovariance>>
          makerCovar_("ijediError");
    }
    static void registerNorms() {}

    // The field metadata table that mist::Run registers
    static mist::fmd::Table fieldMetadata() { return fieldMetadataTable(); }
  };

  struct TraitsAtm
  {
    // The name here is not meaningful because ijedi supports both atmosphere
    // and ocean models. This name is used in yamls for coupled applications, and
    // "atmosphere" and "ocean" are chosen solely for user-friendliness
    static std::string name() { return "atmosphere"; }

    typedef ijedi::Geometry                  Geometry;
    typedef mist::GeometryIterator           GeometryIterator;
    typedef ijedi::State                     State;
    typedef ijedi::Increment                 Increment;
    typedef ijedi::ModelData                 ModelData;
    typedef ijedi::VariableChange            VariableChange;
    typedef ijedi::LinearVariableChange      LinearVariableChange;
    typedef ijedi::Model                     Model;
    typedef ijedi::LinearModel               LinearModel;
    typedef mist::ModelAuxControl            ModelAuxControl;
    typedef mist::ModelAuxIncrement          ModelAuxIncrement;
    typedef mist::ModelAuxCovariance         ModelAuxCovariance;
    typedef oops::UnstructuredInterpolator   LocalInterpolator;
    typedef ufo::ObsLocalization<mist::GeometryIterator> ObsLocalization;

    static void registerModels() {}
    static void registerLinearModels() {}
    static void registerCovariances()
    {
      static oops::CovarMaker<TraitsAtm, oops::ErrorCovariance<TraitsAtm, mist::ErrorCovariance>>
          makerCovar_("ijediError");
    }
    static void registerNorms() {}
  };

  struct TraitsOcn
  {
    static std::string name() { return "ocean"; }

    typedef ijedi::Geometry                  Geometry;
    typedef mist::GeometryIterator           GeometryIterator;
    typedef ijedi::State                     State;
    typedef ijedi::Increment                 Increment;
    typedef ijedi::ModelData                 ModelData;
    typedef ijedi::VariableChange            VariableChange;
    typedef ijedi::LinearVariableChange      LinearVariableChange;
    typedef ijedi::Model                     Model;
    typedef ijedi::LinearModel               LinearModel;
    typedef mist::ModelAuxControl            ModelAuxControl;
    typedef mist::ModelAuxIncrement          ModelAuxIncrement;
    typedef mist::ModelAuxCovariance         ModelAuxCovariance;
    typedef oops::UnstructuredInterpolator   LocalInterpolator;
    typedef ufo::ObsLocalization<mist::GeometryIterator> ObsLocalization;

    static void registerModels() {}
    static void registerLinearModels() {}
    static void registerCovariances()
    {
      static oops::CovarMaker<TraitsOcn, oops::ErrorCovariance<TraitsOcn, mist::ErrorCovariance>>
          makerCovar_("ijediError");
    }
    static void registerNorms() {}
  };

}  // namespace ijedi
