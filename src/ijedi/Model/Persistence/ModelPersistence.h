/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <ostream>
#include <string>

#include "oops/base/Variables.h"
#include "oops/util/Duration.h"
#include "oops/util/ObjectCounter.h"
#include "oops/util/Printable.h"

namespace eckit {
class Configuration;
}  // namespace eckit

namespace mist {
class ModelAuxControl;
}  // namespace mist

namespace ijedi {

class Geometry;
class State;

// -------------------------------------------------------------------------------------------------

/// A persistence model: the state is left unchanged at every step.
///
/// This class follows the interface wrapped by oops::interface::Model<Traits, IMPL>, which is the
/// interface every i-jedi model implementation (in i-jedi or in an external library) must follow:
///   - a constructor taking (const ijedi::Geometry &, const eckit::Configuration &)
///   - initialize(State &), step(State &, const mist::ModelAuxControl &), finalize(State &)
///     (step must advance the state valid time, e.g. with State::updateTime(timeResolution()):
///     oops::Model::forecast loops until the valid time reaches the end of the forecast)
///   - timeResolution(), variables() and print()
/// Register a model under a name with
///   oops::ModelMaker<Traits, oops::interface::Model<Traits, IMPL>> maker("Name");
/// (see ijedi/Traits.cc for the models i-jedi provides).
class ModelPersistence : public util::Printable,
                         private util::ObjectCounter<ModelPersistence> {
 public:
  static const std::string classname() { return "ijedi::ModelPersistence"; }

  ModelPersistence(const Geometry &, const eckit::Configuration &);
  ~ModelPersistence() = default;

  void initialize(State &) const {}
  /// Leaves the fields unchanged and advances the valid time by one time step.
  void step(State &, const mist::ModelAuxControl &) const;
  void finalize(State &) const {}

  const util::Duration & timeResolution() const { return tstep_; }
  const oops::Variables & variables() const { return vars_; }

 private:
  void print(std::ostream &) const override;

  util::Duration tstep_;
  const oops::Variables vars_;
};

// -------------------------------------------------------------------------------------------------

}  // namespace ijedi
