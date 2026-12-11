#pragma once

#include <mpi.h>
#include <netcdf.h>

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "atlas/array.h"

#include "eckit/config/LocalConfiguration.h"

namespace ijedi
{
  class Geometry;
  class IoFV3RestartParameters;

// Helpers of the regional (single tile) FV3 restart I/O in FV3RegionalRestart.cc, ported from
// fv3jedi_io_fms2_mod.f90
namespace fv3regional
{
  // -------------------------------------------------------------------------------------------------
  // Restart file kinds, in the order of the FMS path (ijedi_fv3_restart_mod.f90)
  enum RestartFile { kCore = 0, kTrcr, kSfcd, kSfcw, kCplr, kSpec, kPhys, kOrog, kCold };

  const char psName[] = "air_pressure_at_surface";
  const char delpName[] = "air_pressure_thickness";

  // Abort the job if a netCDF call failed, naming the call, variable, file and rank
  void ncCheck(MPI_Comm comm, const int status, const std::string &what, const std::string &var,
               const std::string &path);

  // -------------------------------------------------------------------------------------------------
  struct RegionalGrid
  {
    int npx, npy, npz, isc, iec, jsc, jec, ntiles;
    double ptop;
    int nx() const { return npx - 1; }
    int ny() const { return npy - 1; }
    int ni() const { return iec - isc + 1; }
    int nj() const { return jec - jsc + 1; }
    size_t nLocal() const { return static_cast<size_t>(ni()) * nj(); }
    size_t nGlobal() const { return static_cast<size_t>(nx()) * ny(); }
  };

  // The regional grid of a geometry; throws if it has more than one tile
  RegionalGrid regionalGrid(const Geometry &geom);

  // -------------------------------------------------------------------------------------------------
  // Paths of the restart files, indexed by RestartFile
  std::vector<std::string> restartFilePaths(const IoFV3RestartParameters &params);

  // Whether a multi-level field is a tracer of the FV3 model, which is in the tracer restart file
  bool isTracer(const std::string &name);
  // Restart file of a field: same mapping as get_io_file in ijedi_fv3_restart_mod.f90
  int ioFile(const std::string &name, const int nlev);
  // Name of a field in the files, and the factor it is scaled by when read
  std::string ioName(const std::string &name, const eckit::LocalConfiguration &ioNames);
  double ioScale(const std::string &name, const eckit::LocalConfiguration &ioScaling);

  // A variable of a restart file, read into or written from one field
  struct RestartVar
  {
    std::string field;
    std::string ioName;
    int file;
    int nlev;
    bool inFieldset;
  };

  // Variables grouped by file, in file order, and in field order within a file
  void sortByFile(std::vector<RestartVar> &vars);

  // -------------------------------------------------------------------------------------------------
  // Shape of a restart variable, (Time, z, y, x), (z, y, x), (Time, y, x) or (y, x), as checked by
  // inquire_var_shape in fv3-jedi. The horizontal sizes may exceed the grid's (a staggered axis):
  // only the leading (npx-1) x (npy-1) block is read or written, as in FMS.
  struct VarShape
  {
    int ndims = 0;
    size_t nx = 1, ny = 1, nz = 1;
    nc_type type = NC_NAT;
    std::string error;
  };

  // Shape and storage type of a variable, and whether they fit a field of the grid with nlev
  // levels: "" if so, else the reason
  VarShape inquireVarShape(const int ncid, const int varid, const std::string &name);
  std::string checkVarShape(const VarShape &s, const std::string &name, const RegionalGrid &g,
                            const int nlev);

  // Start and count of levels [level, level + nlev) of the leading nx x ny block
  void slabStartCount(const int ndims, const size_t level, const size_t nlev, const size_t nx,
                      const size_t ny, std::vector<size_t> &start, std::vector<size_t> &count);

  // -------------------------------------------------------------------------------------------------
  // The slab owners: which levels [lbegin, lend] of which variable each I/O slot handles. A port
  // of distribute_io_work in fv3-jedi: each 2D variable and each level of a 3D variable with at
  // most 10 levels gets a rank of its own; the ranks left are shared among the larger 3D variables.
  struct SlabOwner
  {
    int var = -1;
    int lbegin = 0;
    int lend = -1;
  };

  // The I/O slots are spread over the nodes: slot s is world rank spread[s], with the first ranks
  // of all nodes first, then the second ones, and so on.
  struct IoPlan
  {
    std::vector<SlabOwner> slots;
    std::vector<int> spread;
    int numNodes = 1;
    SlabOwner mine;
  };

  // Collective over comm
  IoPlan planIo(MPI_Comm comm, const std::vector<int> &nlev);

  // Every slab (variable, level) with its owner, in slot order
  struct Slab
  {
    int var;
    int level;
    int owner;
  };

  std::vector<Slab> slabList(const IoPlan &plan);

  // Slabs scattered or gathered at once: one per node, optionally capped
  size_t batchSize(const IoPlan &plan, const int maxBatch);

  // -------------------------------------------------------------------------------------------------
  // Fill the regional boundary-condition nodes from the nearest compute-domain point. The atlas
  // nodes after the ngrid owned ones are the FV3 halo points in the order of
  // fv3_geom_nodes_to_atlas_nodes; the ones outside the grid are boundary conditions owned by this
  // rank, which no halo exchange fills. The other halo nodes are left to the halo exchange.
  void fillRegionalBoundary(const RegionalGrid &g, atlas::array::ArrayView<double, 2> &view);

  // -------------------------------------------------------------------------------------------------
  // FMS-style checksum: the integer sum of the bit patterns, wrapping on overflow
  uint64_t checksum(const float *a, const size_t n);
  uint64_t checksum(const double *a, const size_t n);
  // As Fortran's (Z16) edit descriptor
  std::string checksumString(const uint64_t sum);

  // Write a text attribute
  void putText(MPI_Comm comm, const int ncid, const int varid, const char *att,
               const std::string &value, const std::string &path);

  // Create (or clobber) a restart file and define its metadata, on one rank. The data are written
  // afterwards by the slab owners through a parallel open.
  void createRestartFile(MPI_Comm comm, const std::string &path, const int file,
                         const std::vector<RestartVar> &vars, const size_t vbegin,
                         const size_t vend, const std::vector<int> &types,
                         const std::vector<uint64_t> &sums, const RegionalGrid &g, MPI_Info info);

  // Writing into an existing file: add the variables [vbegin, vend) it does not have yet (an output
  // under a new io name), on one rank, through a serial open so that the parallel handle never
  // changes metadata. They take the file's dimensions of matching length, and the storage type of
  // the file's other variables, and are zero-filled so they have storage before the parallel
  // writes.
  void addMissingVariables(MPI_Comm comm, const std::string &path,
                           const std::vector<RestartVar> &vars, const size_t vbegin,
                           const size_t vend, const RegionalGrid &g);

}  // namespace fv3regional
}  // namespace ijedi
