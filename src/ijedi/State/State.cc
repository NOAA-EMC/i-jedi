#include "ijedi/State/State.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <string>

#include "atlas/field.h"
#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"
#include "ijedi/Geometry/Geometry.h"
#include "ijedi/Increment/Increment.h"
#include "ijedi/ModelData/ModelData.h"
#include "ijedi/State/StateAdjustments.h"
#include "ijedi/Utilities/PrintHelper.h"
#include "mist/utils/Geometry.h"
#include "oops/base/Variables.h"
#include "oops/util/DateTime.h"
#include "oops/util/FieldSetHelpers.h"
#include "oops/util/FieldSetOperations.h"
#include "oops/util/Logger.h"
#include "oops/util/for_each.h"
#include "vader/vader.h"

#include "ijedi/Io/IoBase.h"

namespace ijedi {

  // -----------------------------------------------------------------------------------------------

  State::State(const Geometry &geom, const eckit::Configuration &config)
      : mist::State(geom, oops::Variables(config, "state variables"),
                    util::DateTime(config.getString("date")), false),
        geom_(geom)
  {
      StateParameters params;
      params.deserialize(swapIoMember(config));
      customVaderCookbook_ = params.customVaderCookbook.value();
    // If config has 'analytic init' then call analytic_init, else if config has 'io' then call read
    if (config.has("analytic init")) {
      analytic_init(config);
    } else if (config.has("io")) {
      read(config);
    } else {
      throw eckit::BadParameter("ijedi::State: config must have 'io' or 'analytic init'",
                                Here());
    }
  }

  // -----------------------------------------------------------------------------------------------

  State::State(const Geometry &geom, const oops::Variables &vars, const util::DateTime &time,
               bool initToZero)
      : mist::State(geom, vars, time, initToZero), geom_(geom),
        customVaderCookbook_(vaderDefaultCookbook()) {}

  // -----------------------------------------------------------------------------------------------

  State::State(const Geometry &geom, const State &other)
      : mist::State(geom, other), geom_(geom), customVaderCookbook_(other.customVaderCookbook_) {}

  // -----------------------------------------------------------------------------------------------

  State::State(const State &other) : mist::State(other), geom_(other.geom_),
                                     customVaderCookbook_(other.customVaderCookbook_) {}

  // -----------------------------------------------------------------------------------------------

  State::~State() = default;

  // -----------------------------------------------------------------------------------------------

  State &State::operator=(const State &rhs)
  {
    mist::State::operator=(rhs);
    return *this;
  }

  // -----------------------------------------------------------------------------------------------

  // Required so LocalEnsembleDA links for the current non-inline LETKF path.
  // A real implementation is only needed for inline LETKF runs (`Run Inline: true`),
  // where forecast states must be redistributed onto the DA-local patch layout.
  void State::transpose(const State &, const eckit::mpi::Comm &, int ensNum, int transNum)
  {
    throw eckit::NotImplemented("ijedi::State::transpose is not implemented. "
                                "LETKF inline forecast transposition is unsupported in I-JEDI. "
                                "The current LETKF hookup supports the non-inline path only "
                                "(ensNum=" + std::to_string(ensNum)
                                + ", transNum=" + std::to_string(transNum) + ").", Here());
  }

  // -----------------------------------------------------------------------------------------------

  void State::read(const eckit::Configuration &config)
  {
    oops::Log::trace() << "ijedi::State::read starting" << std::endl;

    // Create a Parameters object
    StateParameters params;
    params.deserialize(swapIoMember(config));

    // Check that there are IO parameters
    if (params.io.value() == boost::none ||
        params.io.value()->ioParameters.value() == nullptr)
    {
      throw eckit::BadParameter("ijedi::State::read: No IO parameters provided", Here());
    }

    // Get the polymorphic IO parameters
    const IoParametersBase &ioParams = *params.io.value()->ioParameters.value();

    // Create the IO object to use
    // ---------------------------
    std::unique_ptr<IoBase> io(IoFactory::create(geom_, ioParams));

    // Call read method of child
    // -------------------------
    io->readBase(this->fieldSet());

    oops::Log::trace() << "ijedi::State::read done" << std::endl;
  }

  // -----------------------------------------------------------------------------------------------

  void State::write(const eckit::Configuration &config) const
  {
    oops::Log::trace() << "ijedi::State::write starting" << std::endl;

    // Create a Parameters object
    StateWriteParameters params;
    params.deserialize(swapIoMember(config));

    // Check that there are IO parameters
    if (params.io.value() == boost::none ||
        params.io.value()->ioParameters.value() == nullptr)
    {
      throw eckit::BadParameter("ijedi::State::write: No IO parameters provided", Here());
    }

    // Get the polymorphic IO parameters
    const IoParametersBase &ioParams = *params.io.value()->ioParameters.value();

    // Create the IO object to use
    // ---------------------------
    std::unique_ptr<IoBase> io(IoFactory::create(geom_, ioParams));

    // Call write method of child
    // --------------------------
    io->writeBase(this->fieldSet());

    oops::Log::trace() << "ijedi::State::write done" << std::endl;
  }

  // -----------------------------------------------------------------------------------------------

  State &State::operator+=(const Increment &dx)
  {
    // Prepare Vader cookbook and variables change
    eckit::LocalConfiguration vaderConfig, cookbookConfig;
    for (const auto & entry : customVaderCookbook_) {
      cookbookConfig.set(entry.first, entry.second);
    }
    vaderConfig.set(vader::configCookbookKey, cookbookConfig);
    vaderConfig.set(vader::configModelVarsKey, ModelData(geom_).modelData());
    vader::Vader vader(vader::VaderParameters{}, vaderConfig);

    // Get (potentially non-unique) set of minimum required variables
    // to reproduce the full state with a variable change
    const oops::Variables stateVars = this->variables();
    const auto requiredVars = requiredVariables(vader, stateVars, dx.variables());
    oops::Variables derivedVars = stateVars;
    derivedVars -= requiredVars;

    // Derive the remaining variables from the current values of the required variables
    const auto deriveFields = [&]() {
      atlas::FieldSet fields, derived;
      for (const auto & var : requiredVars) fields.add(this->fieldSet()[var.name()]);
      oops::Variables outputVars = derivedVars;
      vader.changeVar(fields, outputVars);
      for (const auto & var : derivedVars) derived.add(fields[var.name()]);
      return derived;
    };

    // Save the derived variables of the background, as read and as derived
    atlas::FieldSet background, derivedBefore;
    if (derivedVars.size() > 0) {
      for (const auto & var : derivedVars) background.add(this->fieldSet()[var.name()]);
      background = util::copyFieldSet(background);
      derivedBefore = deriveFields();
    }

    addIncrementFields(dx);

    // Model-specific adjustments, with the increment on this state's grid
    if (mist::isGridUidEqual(geometryData().functionSpace(), dx.geometryData().functionSpace()))
    {
      adjustStateAfterIncrement(geom_, fieldSet(), dx.fieldSet());
    } else {
      const Increment dxHere(geom_, dx);
      adjustStateAfterIncrement(geom_, fieldSet(), dxHere.fieldSet());
    }

    // Ensure derived variables are consistent with the increment
    // ----------------------------------------------------------
    if (derivedVars.size() > 0) {
      // Add only the change in the derived variables, to keep the background values
      atlas::FieldSet derived = deriveFields();
      util::subtractFieldSets(derived, derivedBefore);
      util::addFieldSets(derived, background);

      // Update state with new fields
      atlas::FieldSet result;
      for (const auto & var : stateVars) {
        result.add(derivedVars.has(var) ? derived[var.name()] : this->fieldSet()[var.name()]);
      }
      this->fromFieldSet(result);

      ASSERT(this->variables() == stateVars);
    }

    return *this;
  }

  // -----------------------------------------------------------------------------------------------

  void State::analytic_init(const eckit::Configuration &config)
  {
    oops::Log::trace() << "ijedi::State::analytic_init starting" << std::endl;
    // TODO(someone): implement analytic init
    oops::Log::trace() << "ijedi::State::analytic_init done" << std::endl;
  }

  void State::print(std::ostream &os) const
  {
    os << std::endl
       << "  Valid time: " << this->validTime()
       << ", nFields = " << this->variables().size();

    const auto & comm = geom_.comm();
    const auto & fs   = this->fieldSet();
    // Skip halo points when the geometry provides an "owned" mask
    const atlas::Field * owned = geom_.fields().has("owned") ? &geom_.fields().field("owned")
                                                             : nullptr;
    size_t maxNameLen = 0;
    for (const auto & var : this->variables()) {
      maxNameLen = std::max(maxNameLen, var.name().size());
    }
    for (const auto & var : this->variables()) {
      const atlas::Field & field            = fs.field(var.name());
      const auto[globalMin, globalMax, rms] = fieldMinMaxRMS(comm, field, owned);
      os << std::endl
         << std::left << std::setw(maxNameLen) << var.name()
         << " : " << std::scientific << std::setprecision(10)
         << "Min=" << globalMin << ", Max=" << globalMax << ", RMS=" << rms;
    }
  }

  // -----------------------------------------------------------------------------------------------

}  // namespace ijedi
