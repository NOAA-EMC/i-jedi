#pragma once

#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "eckit/mpi/Comm.h"

#include "atlas/grid.h"

#include "ijedi/Geometry/base/GeometryBase.h"

namespace eckit
{
  class Configuration;
}

namespace ijedi
{
namespace fv3regional
{
  class TwoPhaseDecomposition;
}  // namespace fv3regional

  class GeometryFV3 : public GeometryBase
  {
   public:
    GeometryFV3(const eckit::Configuration &, const eckit::mpi::Comm &,
                eckit::LocalConfiguration &, atlas::FunctionSpace &,
                atlas::FieldSet &, bool &, int &);
    void print(std::ostream &) const override;
    std::vector<double> verticalCoord(std::string &) const override;
    void addModelVaderIngredients(const atlas::FieldSet &, atlas::FieldSet &,
                                  int) const override;

    // Decomposition of the regional restart I/O, set up by its first read or write and kept for
    // the lifetime of the geometry, so that its MPI setup is not repeated for every state
    std::shared_ptr<fv3regional::TwoPhaseDecomposition> &regionalIoDecomposition() const
      { return regionalIoDecomposition_; }

   private:
    std::string printMessage_;
    mutable std::shared_ptr<fv3regional::TwoPhaseDecomposition> regionalIoDecomposition_;
  };

}  // namespace ijedi
