/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ijedi/Model/Persistence/ModelPersistence.h"

#include <ostream>

#include "eckit/config/Configuration.h"

#include "ijedi/State/State.h"

namespace ijedi {

// -------------------------------------------------------------------------------------------------

ModelPersistence::ModelPersistence(const Geometry &, const eckit::Configuration & config)
  : tstep_(config.getString("time step")), vars_()
{}

// -------------------------------------------------------------------------------------------------

void ModelPersistence::step(State & xx, const mist::ModelAuxControl &) const {
  xx.updateTime(tstep_);
}

// -------------------------------------------------------------------------------------------------

void ModelPersistence::print(std::ostream & os) const {
  os << "ijedi::ModelPersistence: time step = " << tstep_;
}

// -------------------------------------------------------------------------------------------------

}  // namespace ijedi
