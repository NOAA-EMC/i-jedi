/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ijedi/Traits.h"

#include "ijedi/Model/Persistence/ModelPersistence.h"

#include "oops/base/ModelBase.h"
#include "oops/interface/Model.h"

namespace ijedi {

// -------------------------------------------------------------------------------------------------
// Models provided by i-jedi. oops::instantiateModelFactory<TRAITS>() calls TRAITS::registerModels().
// External libraries register their own models the same way, from their own registration function
// called by the application main, e.g.
//   static oops::ModelMaker<ijedi::Traits, oops::interface::Model<ijedi::Traits, MyModel>>
//     maker("MyModel");
// -------------------------------------------------------------------------------------------------

namespace {
template <typename TRAITS>
void registerIjediModels() {
  static oops::ModelMaker<TRAITS, oops::interface::Model<TRAITS, ModelPersistence>>
    makerPersistence("Persistence");
}
}  // namespace

// -------------------------------------------------------------------------------------------------

void Traits::registerModels() { registerIjediModels<Traits>(); }
void TraitsAtm::registerModels() { registerIjediModels<TraitsAtm>(); }
void TraitsOcn::registerModels() { registerIjediModels<TraitsOcn>(); }

// -------------------------------------------------------------------------------------------------

}  // namespace ijedi
