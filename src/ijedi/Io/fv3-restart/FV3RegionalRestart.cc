#include "ijedi/Io/fv3-restart/FV3RegionalRestart.h"

#include <mpi.h>
#include <netcdf.h>
#include <netcdf_meta.h>
#include <netcdf_par.h>
#include <sys/stat.h>

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"

#include "eckit/exception/Exceptions.h"
#include "eckit/mpi/Comm.h"

#include "oops/util/Logger.h"

#include "ijedi/Geometry/Geometry.h"
#include "ijedi/Io/fv3-restart/IoFV3Restart.h"

namespace ijedi
{
namespace
{
  // -------------------------------------------------------------------------------------------------
  // Restart file kinds, in the order of the FMS path (ijedi_fv3_restart_mod.f90)
  enum RestartFile { kCore = 0, kTrcr, kSfcd, kSfcw, kCplr, kSpec, kPhys, kOrog, kCold };

  const char psName[] = "air_pressure_at_surface";
  const char delpName[] = "air_pressure_thickness";

  // -------------------------------------------------------------------------------------------------
  // Abort the whole job. Most checks run on only some of the ranks, where an exception would leave
  // the others waiting in the next collective.
  [[noreturn]] void fatal(MPI_Comm comm, const int code, const std::string &msg)
  {
    std::cerr << "ijedi fv3 regional restart: " << msg << std::endl;
    MPI_Abort(comm, code);
    std::abort();
  }

  void ncCheck(MPI_Comm comm, const int status, const std::string &what, const std::string &var,
               const std::string &path)
  {
    if (status != NC_NOERR)
    {
      int rank;
      MPI_Comm_rank(comm, &rank);
      std::string msg = what + " failed on rank " + std::to_string(rank) + " for variable '" + var +
                        "' in " + path + ": " + nc_strerror(status);
      if (status == NC_ENOTBUILT)
      {
        msg += " (a parallel open of a classic, 64-bit offset or CDF5 file needs netCDF built with "
               "PnetCDF; a netCDF-4 file needs netCDF built with parallel HDF5)";
      }
      fatal(comm, 2, msg);
    }
  }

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

  RegionalGrid regionalGrid(const Geometry &geom)
  {
    const eckit::LocalConfiguration md = geom.modelData();
    RegionalGrid g;
    g.npx = md.getInt("npx");
    g.npy = md.getInt("npy");
    g.npz = md.getInt("nLevels");
    g.isc = md.getInt("isc");
    g.iec = md.getInt("iec");
    g.jsc = md.getInt("jsc");
    g.jec = md.getInt("jec");
    g.ntiles = md.getInt("ntiles");
    g.ptop = md.getDouble("air_pressure_at_top_of_atmosphere_model");
    if (g.ntiles != 1)
    {
      throw eckit::UserError("fv3 restart: \"regional restart: true\" needs a single-tile "
                             "(regional) geometry, but ntiles = " + std::to_string(g.ntiles) +
                             "; use the FMS path for multi-tile grids", Here());
    }
    return g;
  }

  // -------------------------------------------------------------------------------------------------
  std::vector<std::string> restartFilePaths(const IoFV3RestartParameters &params)
  {
    if (params.filename_is_datetime_templated.value())
    {
      throw eckit::UserError("fv3 restart: datetime templated filenames require DateTime input",
                             Here());
    }
    const std::vector<std::string> names = {
        params.filename_core.value(), params.filename_trcr.value(), params.filename_sfcd.value(),
        params.filename_sfcw.value(), params.filename_cplr.value(), params.filename_spec.value(),
        params.filename_phys.value(), params.filename_orog.value(), params.filename_cold.value()};
    std::vector<std::string> paths;
    for (const std::string &name : names) paths.push_back(params.datapath.value() + "/" + name);
    return paths;
  }

  // Same mapping as get_io_file in ijedi_fv3_restart_mod.f90
  int ioFile(const std::string &name, const int nlev, const bool isTracer)
  {
    auto contains = [&name](const char *s) { return name.find(s) != std::string::npos; };
    int file = kCore;
    if (isTracer) file = kTrcr;
    if (nlev == 1) file = kSfcd;
    if (name == psName) file = kSfcd;
    if (name == "geopotential_at_surface") file = kCore;
    if (name == "eastward_wind_at_surface") file = kSfcw;
    if (name == "northward_wind_at_surface") file = kSfcw;
    if (contains("orog")) file = kOrog;
    if (contains("fraction_of_land")) file = kOrog;
    if (contains("cold")) file = kCold;
    if (name == "stc" || name == "soilMoistureVolumetric" || name == "tslb" || name == "smois")
    {
      file = kSfcd;
    }
    if (name == "equivalent_reflectivity_factor") file = kPhys;
    return file;
  }

  std::string ioName(const std::string &name, const eckit::LocalConfiguration &ioNames)
  {
    return ioNames.has(name) ? ioNames.getString(name) : name;
  }

  double ioScale(const std::string &name, const eckit::LocalConfiguration &ioScaling)
  {
    return ioScaling.has(name) ? ioScaling.getDouble(name) : 1.0;
  }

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
  void sortByFile(std::vector<RestartVar> &vars)
  {
    std::stable_sort(vars.begin(), vars.end(),
                     [](const RestartVar &a, const RestartVar &b) { return a.file < b.file; });
  }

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

  VarShape inquireVarShape(const int ncid, const int varid, const std::string &name)
  {
    VarShape s;
    int status = nc_inq_varndims(ncid, varid, &s.ndims);
    if (status == NC_NOERR) status = nc_inq_vartype(ncid, varid, &s.type);
    if (status != NC_NOERR)
    {
      s.error = "cannot inquire variable " + name + ": " + nc_strerror(status);
      return s;
    }
    if (s.ndims < 2 || s.ndims > 4)
    {
      s.error = "variable " + name + " has " + std::to_string(s.ndims) +
                " dimensions; expected 2, 3 or 4";
      return s;
    }
    std::vector<int> dimids(s.ndims);
    std::vector<size_t> lens(s.ndims);
    nc_inq_vardimid(ncid, varid, dimids.data());
    for (int d = 0; d < s.ndims; ++d) nc_inq_dimlen(ncid, dimids[d], &lens[d]);
    s.nx = lens[s.ndims - 1];
    s.ny = lens[s.ndims - 2];
    if (s.ndims == 4)
    {
      if (lens[0] != 1)
      {
        s.error = "variable " + name + ": leading dimension must be 1, is " +
                  std::to_string(lens[0]);
      }
      s.nz = lens[1];
    } else if (s.ndims == 3) {
      s.nz = lens[0];
    }
    return s;
  }

  std::string checkVarShape(const VarShape &s, const std::string &name, const RegionalGrid &g,
                            const int nlev)
  {
    if (!s.error.empty()) return s.error;
    if (s.nx < static_cast<size_t>(g.nx()) || s.ny < static_cast<size_t>(g.ny()) ||
        s.nz != static_cast<size_t>(nlev))
    {
      return "variable " + name + " is " + std::to_string(s.nx) + " x " + std::to_string(s.ny) +
             " x " + std::to_string(s.nz) + "; expected at least " + std::to_string(g.nx()) +
             " x " + std::to_string(g.ny()) + " with " + std::to_string(nlev) + " levels";
    }
    if (s.type != NC_FLOAT && s.type != NC_DOUBLE)
    {
      return "variable " + name + " has netCDF type " + std::to_string(s.type) +
             "; expected float or double";
    }
    return "";
  }

  // Start and count of levels [level, level + nlev) of the leading nx x ny block
  void slabStartCount(const int ndims, const size_t level, const size_t nlev, const size_t nx,
                      const size_t ny, std::vector<size_t> &start, std::vector<size_t> &count)
  {
    start.assign(ndims, 0);
    count.assign(ndims, 1);
    count[ndims - 1] = nx;
    count[ndims - 2] = ny;
    if (ndims >= 3)
    {
      start[ndims - 3] = level;
      count[ndims - 3] = nlev;
    }
  }

  // -------------------------------------------------------------------------------------------------
  template <typename T> MPI_Datatype mpiType();
  template <> MPI_Datatype mpiType<float>() { return MPI_FLOAT; }
  template <> MPI_Datatype mpiType<double>() { return MPI_DOUBLE; }

  // count elements, stride apart, resized to the extent of one element: n of them side by side
  // are n adjacent columns of an x-fastest array with rows stride long.
  MPI_Datatype columnType(const int count, const int stride, const MPI_Datatype base)
  {
    MPI_Aint lb, extent;
    MPI_Type_get_extent(base, &lb, &extent);
    MPI_Datatype tmp, column;
    MPI_Type_vector(count, 1, stride, base, &tmp);
    MPI_Type_create_resized(tmp, 0, extent, &column);
    MPI_Type_commit(&column);
    MPI_Type_free(&tmp);
    return column;
  }

  // Two-phase scatter and gather of a global x-fastest (nx x ny) slab between one owner rank and
  // the compute domains, as in fv3-jedi's m_TwoPhaseScatterGather.f90. A scatter first splits the
  // slab into j-bands among the ranks of the owner's layout column, then each of those splits its
  // band into i-blocks along its layout row. A gather runs the same two steps in reverse.
  class TwoPhaseDecomposition
  {
   public:
    TwoPhaseDecomposition(MPI_Comm comm, const RegionalGrid &g)
        : nx_(g.nx()), ni_(g.ni()), nj_(g.nj())
    {
      int rank, npes;
      MPI_Comm_rank(comm, &rank);
      MPI_Comm_size(comm, &npes);

      // The layout column and row of every rank, from the compute domain starts
      const int mine[4] = {g.isc, g.jsc, g.ni(), g.nj()};
      std::vector<int> all(4 * npes);
      MPI_Allgather(mine, 4, MPI_INT, all.data(), 4, MPI_INT, comm);
      std::map<int, int> iWidth, jHeight;
      for (int r = 0; r < npes; ++r)
      {
        iWidth[all[4 * r]] = all[4 * r + 2];
        jHeight[all[4 * r + 1]] = all[4 * r + 3];
      }
      std::map<int, int> colIndex, rowIndex;
      int offset = 0;
      for (const auto &start : iWidth)
      {
        if (start.first - 1 != offset) fatal(comm, 60, "compute domains do not tile the grid in x");
        colIndex[start.first] = static_cast<int>(colStart_.size());
        colStart_.push_back(offset);
        colWidth_.push_back(start.second);
        offset += start.second;
      }
      if (offset != nx_) fatal(comm, 60, "compute domains do not cover the grid in x");
      offset = 0;
      for (const auto &start : jHeight)
      {
        if (start.first - 1 != offset) fatal(comm, 60, "compute domains do not tile the grid in y");
        rowIndex[start.first] = static_cast<int>(bandCount_.size());
        bandCount_.push_back(nx_ * start.second);
        bandDispl_.push_back(nx_ * offset);
        offset += start.second;
      }
      if (offset != g.ny()) fatal(comm, 60, "compute domains do not cover the grid in y");

      const int ncols = static_cast<int>(colStart_.size());
      const int nrows = static_cast<int>(bandCount_.size());
      if (ncols * nrows != npes) fatal(comm, 60, "compute domains are not a rectangular layout");
      colOf_.resize(npes);
      rowOf_.resize(npes);
      std::vector<int> seen(npes, 0);
      for (int r = 0; r < npes; ++r)
      {
        colOf_[r] = colIndex[all[4 * r]];
        rowOf_[r] = rowIndex[all[4 * r + 1]];
        if (all[4 * r + 2] != colWidth_[colOf_[r]] ||
            all[4 * r + 3] * nx_ != bandCount_[rowOf_[r]] ||
            seen[rowOf_[r] * ncols + colOf_[r]]++ > 0)
        {
          fatal(comm, 60, "compute domains are not a rectangular layout");
        }
      }
      myCol_ = colOf_[rank];
      myRow_ = rowOf_[rank];

      // Rank in rowComm_ is the layout column; rank in colComm_ is the layout row
      MPI_Comm_split(comm, myRow_, myCol_, &rowComm_);
      MPI_Comm_split(comm, myCol_, myRow_, &colComm_);

      bandColumn_[0] = columnType(nj_, nx_, MPI_FLOAT);
      bandColumn_[1] = columnType(nj_, nx_, MPI_DOUBLE);
      localColumn_[0] = columnType(nj_, ni_, MPI_FLOAT);
      localColumn_[1] = columnType(nj_, ni_, MPI_DOUBLE);
    }

    ~TwoPhaseDecomposition()
    {
      for (int k = 0; k < 2; ++k)
      {
        MPI_Type_free(&bandColumn_[k]);
        MPI_Type_free(&localColumn_[k]);
      }
      MPI_Comm_free(&rowComm_);
      MPI_Comm_free(&colComm_);
    }

    TwoPhaseDecomposition(const TwoPhaseDecomposition &) = delete;
    TwoPhaseDecomposition &operator=(const TwoPhaseDecomposition &) = delete;

    size_t bandSize() const { return static_cast<size_t>(nx_) * nj_; }

    // Owner's slab -> j-bands of the ranks in the owner's column
    template <typename T>
    void scatterPhase1(const int owner, const T *slab, T *band, MPI_Request *req) const
    {
      *req = MPI_REQUEST_NULL;
      if (myCol_ != colOf_[owner]) return;
      MPI_Iscatterv(slab, bandCount_.data(), bandDispl_.data(), mpiType<T>(), band, nx_ * nj_,
                    mpiType<T>(), rowOf_[owner], colComm_, req);
    }

    // j-band of the owner's column -> compute domains along each row
    template <typename T>
    void scatterPhase2(const int owner, const T *band, T *local, MPI_Request *req) const
    {
      MPI_Iscatterv(band, colWidth_.data(), colStart_.data(), bandColumn<T>(), local, ni_,
                    localColumn<T>(), colOf_[owner], rowComm_, req);
    }

    // Compute domains along each row -> j-band of the owner's column
    template <typename T>
    void gatherPhase1(const int owner, const T *local, T *band, MPI_Request *req) const
    {
      MPI_Igatherv(local, ni_, localColumn<T>(), band, colWidth_.data(), colStart_.data(),
                   bandColumn<T>(), colOf_[owner], rowComm_, req);
    }

    // j-bands of the ranks in the owner's column -> owner's slab
    template <typename T>
    void gatherPhase2(const int owner, const T *band, T *slab, MPI_Request *req) const
    {
      *req = MPI_REQUEST_NULL;
      if (myCol_ != colOf_[owner]) return;
      MPI_Igatherv(band, nx_ * nj_, mpiType<T>(), slab, bandCount_.data(), bandDispl_.data(),
                   mpiType<T>(), rowOf_[owner], colComm_, req);
    }

   private:
    template <typename T> MPI_Datatype bandColumn() const
    {
      return bandColumn_[std::is_same<T, float>::value ? 0 : 1];
    }
    template <typename T> MPI_Datatype localColumn() const
    {
      return localColumn_[std::is_same<T, float>::value ? 0 : 1];
    }

    int nx_, ni_, nj_;
    int myCol_, myRow_;
    std::vector<int> colOf_, rowOf_;        // layout column and row of each rank
    std::vector<int> colStart_, colWidth_;  // per layout column, 0-based
    std::vector<int> bandCount_, bandDispl_;  // per layout row, in slab elements
    MPI_Comm rowComm_, colComm_;
    MPI_Datatype bandColumn_[2], localColumn_[2];
  };

  // Batch slot b of a workspace, as an array of n values of type T
  template <typename T> T *slot(std::vector<double> &ws, const size_t b, const size_t n)
  {
    return reinterpret_cast<T *>(ws.data()) + b * n;
  }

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

  std::vector<SlabOwner> distributeIoWork(MPI_Comm comm, const int npes,
                                          const std::vector<int> &nlev)
  {
    int n2d = 0, n3dSmall = 0, n3d = 0;
    for (const int nz : nlev)
    {
      if (nz > 10)
        ++n3d;
      else if (nz > 1)
        n3dSmall += nz;
      else
        ++n2d;
    }
    if (npes < n2d + n3dSmall + n3d)
    {
      fatal(comm, 61, "the regional restart I/O needs at least " +
                          std::to_string(n2d + n3dSmall + n3d) + " MPI ranks for these fields (" +
                          std::to_string(n2d) + " 2D variables + " + std::to_string(n3dSmall) +
                          " levels of 3D variables with 2-10 levels + " + std::to_string(n3d) +
                          " 3D variables with more than 10 levels), but runs on " +
                          std::to_string(npes) + ". Use more ranks or the FMS path.");
    }

    std::vector<int> ranksPer3d(n3d, 0);
    if (n3d > 0)
    {
      const int spare = npes - n2d - n3dSmall;
      for (int k = 0; k < n3d; ++k) ranksPer3d[k] = spare / n3d + (k < spare % n3d ? 1 : 0);
    }

    std::vector<SlabOwner> slots(npes);
    int nn = 0;
    int i3d = 0;
    for (size_t v = 0; v < nlev.size(); ++v)
    {
      const int nz = nlev[v];
      if (nz > 10)
      {
        const int nranks = std::min(ranksPer3d[i3d++], nz);
        const int per = nz / nranks;
        const int extra = nz - per * nranks;
        int next = 0;
        for (int k = 0; k < nranks && nn < npes; ++k, ++nn)
        {
          slots[nn].var = static_cast<int>(v);
          slots[nn].lbegin = next;
          slots[nn].lend = next + per - 1 + (k < extra ? 1 : 0);
          next = slots[nn].lend + 1;
        }
      } else {
        for (int k = 0; k < nz && nn < npes; ++k, ++nn)
        {
          slots[nn].var = static_cast<int>(v);
          slots[nn].lbegin = k;
          slots[nn].lend = k;
        }
      }
    }
    return slots;
  }

  // The I/O slots are spread over the nodes: slot s is world rank spread[s], with the first ranks
  // of all nodes first, then the second ones, and so on.
  struct IoPlan
  {
    std::vector<SlabOwner> slots;
    std::vector<int> spread;
    int numNodes = 1;
    SlabOwner mine;
  };

  IoPlan planIo(MPI_Comm comm, const std::vector<int> &nlev)
  {
    int rank, npes;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &npes);

    MPI_Comm nodeComm;
    MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &nodeComm);
    int localRank;
    MPI_Comm_rank(nodeComm, &localRank);
    MPI_Comm_free(&nodeComm);
    std::vector<int> localRanks(npes);
    MPI_Allgather(&localRank, 1, MPI_INT, localRanks.data(), 1, MPI_INT, comm);

    IoPlan plan;
    plan.numNodes = static_cast<int>(std::count(localRanks.begin(), localRanks.end(), 0));
    plan.spread.resize(npes);
    std::iota(plan.spread.begin(), plan.spread.end(), 0);
    std::stable_sort(plan.spread.begin(), plan.spread.end(),
                     [&localRanks](int a, int b) { return localRanks[a] < localRanks[b]; });
    plan.slots = distributeIoWork(comm, npes, nlev);
    const size_t mySlot = std::find(plan.spread.begin(), plan.spread.end(), rank) -
                          plan.spread.begin();
    plan.mine = plan.slots[mySlot];
    return plan;
  }

  // Every slab (variable, level) with its owner, in slot order
  struct Slab
  {
    int var;
    int level;
    int owner;
  };

  std::vector<Slab> slabList(const IoPlan &plan)
  {
    std::vector<Slab> slabs;
    for (size_t s = 0; s < plan.slots.size(); ++s)
    {
      for (int l = plan.slots[s].lbegin; l <= plan.slots[s].lend; ++l)
      {
        slabs.push_back({plan.slots[s].var, l, plan.spread[s]});
      }
    }
    return slabs;
  }

  // Slabs scattered or gathered at once: one per node, optionally capped
  size_t batchSize(const IoPlan &plan, const int maxBatch)
  {
    int batch = std::max(1, plan.numNodes);
    if (maxBatch > 0) batch = std::min(batch, maxBatch);
    return static_cast<size_t>(batch);
  }

  // -------------------------------------------------------------------------------------------------
  // Fill the regional boundary-condition nodes from the nearest compute-domain point. The atlas
  // nodes after the ngrid owned ones are the FV3 halo points in the order of
  // fv3_geom_nodes_to_atlas_nodes; the ones outside the grid are boundary conditions owned by this
  // rank, which no halo exchange fills. The other halo nodes are left to the halo exchange.
  void fillRegionalBoundary(const RegionalGrid &g, atlas::array::ArrayView<double, 2> &view)
  {
    const bool rightEdge = (g.iec == g.npx - 1);
    const bool upperEdge = (g.jec == g.npy - 1);
    const int nlev = view.shape(1);
    atlas::idx_t node = static_cast<atlas::idx_t>(g.nLocal());
    auto fill = [&](const int i, const int j)
    {
      const int ic = std::min(std::max(i, 1), g.nx());
      const int jc = std::min(std::max(j, 1), g.ny());
      if (ic >= g.isc && ic <= g.iec && jc >= g.jsc && jc <= g.jec && node < view.shape(0))
      {
        const atlas::idx_t src = (jc - g.jsc) * g.ni() + (ic - g.isc);
        for (int k = 0; k < nlev; ++k) view(node, k) = view(src, k);
      }
      ++node;
    };
    for (int j = g.jsc; j <= g.jec; ++j) fill(g.isc - 1, j);
    if (rightEdge)
    {
      for (int j = g.jsc; j <= g.jec; ++j) fill(g.iec + 1, j);
    }
    for (int i = g.isc; i <= g.iec; ++i) fill(i, g.jsc - 1);
    if (upperEdge)
    {
      for (int i = g.isc; i <= g.iec; ++i) fill(i, g.jec + 1);
    }
    fill(g.isc - 1, g.jsc - 1);
    if (upperEdge) fill(g.isc - 1, g.jec + 1);
    if (rightEdge && upperEdge) fill(g.iec + 1, g.jec + 1);
    if (rightEdge) fill(g.iec + 1, g.jsc - 1);
  }

  // -------------------------------------------------------------------------------------------------
  // FMS-style checksum: the integer sum of the bit patterns, wrapping on overflow
  uint64_t checksum(const float *a, const size_t n)
  {
    uint64_t sum = 0;
    for (size_t k = 0; k < n; ++k)
    {
      int32_t bits;
      std::memcpy(&bits, &a[k], sizeof(bits));
      sum += static_cast<uint64_t>(static_cast<int64_t>(bits));
    }
    return sum;
  }

  uint64_t checksum(const double *a, const size_t n)
  {
    uint64_t sum = 0;
    for (size_t k = 0; k < n; ++k)
    {
      uint64_t bits;
      std::memcpy(&bits, &a[k], sizeof(bits));
      sum += bits;
    }
    return sum;
  }

  // As Fortran's (Z16) edit descriptor
  std::string checksumString(const uint64_t sum)
  {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%16" PRIX64, sum);
    return buf;
  }

  void putText(MPI_Comm comm, const int ncid, const int varid, const char *att,
               const std::string &value, const std::string &path)
  {
    ncCheck(comm, nc_put_att_text(ncid, varid, att, value.size(), value.c_str()),
            "nc_put_att_text", att, path);
  }

  // Define an axis variable of size n, with values 1..n written after nc_enddef
  int defineAxis(MPI_Comm comm, const int ncid, const std::string &name, const size_t n,
                 const char *cartesian, const std::string &path, int *dimid)
  {
    int varid;
    ncCheck(comm, nc_def_dim(ncid, name.c_str(), n, dimid), "nc_def_dim", name, path);
    ncCheck(comm, nc_def_var(ncid, name.c_str(), NC_DOUBLE, 1, dimid, &varid), "nc_def_var",
            name, path);
    putText(comm, ncid, varid, "long_name", name == "Time" ? "Time" : name, path);
    putText(comm, ncid, varid, "units", name == "Time" ? "time level" : "none", path);
    putText(comm, ncid, varid, "cartesian_axis", cartesian, path);
    return varid;
  }

  // Create (or clobber) a restart file and define its metadata, on one rank. The data are written
  // afterwards by the slab owners through a parallel open.
  void createRestartFile(MPI_Comm comm, const std::string &path, const int file,
                         const std::vector<RestartVar> &vars, const size_t vbegin,
                         const size_t vend, const std::vector<int> &types,
                         const std::vector<uint64_t> &sums, const RegionalGrid &g,
                         const FieldsMetadata &fmd, MPI_Info info)
  {
    int ncid;
    ncCheck(comm, nc_create_par(path.c_str(), NC_CLOBBER | NC_NETCDF4, MPI_COMM_SELF, info, &ncid),
            "nc_create_par", "-", path);

    std::vector<std::pair<int, size_t>> axes;  // varid, size
    int xdim, ydim, tdim;
    axes.push_back({defineAxis(comm, ncid, "xaxis_1", g.nx(), "X", path, &xdim),
                    static_cast<size_t>(g.nx())});
    const std::string yname = (file == kCore) ? "yaxis_2" : "yaxis_1";
    axes.push_back({defineAxis(comm, ncid, yname, g.ny(), "Y", path, &ydim),
                    static_cast<size_t>(g.ny())});
    // One z axis per distinct number of levels
    std::map<int, int> zdims;
    for (size_t v = vbegin; v < vend; ++v)
    {
      const int nlev = vars[v].nlev;
      if (nlev > 1 && zdims.find(nlev) == zdims.end())
      {
        const std::string zname = "zaxis_" + std::to_string(zdims.size() + 1);
        int zdim;
        axes.push_back({defineAxis(comm, ncid, zname, nlev, "Z", path, &zdim),
                        static_cast<size_t>(nlev)});
        zdims[nlev] = zdim;
      }
    }
    // A fixed-size Time axis: extending an unlimited one would make the writes collective
    axes.push_back({defineAxis(comm, ncid, "Time", 1, "T", path, &tdim), 1});

    int oldMode;
    nc_set_fill(ncid, NC_NOFILL, &oldMode);
    for (size_t v = vbegin; v < vend; ++v)
    {
      const RestartVar &var = vars[v];
      std::vector<int> dims = {tdim, ydim, xdim};
      std::vector<size_t> chunks = {1, static_cast<size_t>(g.ny()), static_cast<size_t>(g.nx())};
      if (var.nlev > 1)
      {
        dims.insert(dims.begin() + 1, zdims[var.nlev]);
        chunks.insert(chunks.begin() + 1, 1);
      }
      int varid;
      ncCheck(comm, nc_def_var(ncid, var.ioName.c_str(), types[v], dims.size(), dims.data(),
                               &varid), "nc_def_var", var.ioName, path);
      ncCheck(comm, nc_def_var_chunking(ncid, varid, NC_CHUNKED, chunks.data()),
              "nc_def_var_chunking", var.ioName, path);
      putText(comm, ncid, varid, "long_name", var.field, path);
      putText(comm, ncid, varid, "units", fmd.getFieldMetadata(var.field).getVarUnits(), path);
      putText(comm, ncid, varid, "checksum", checksumString(sums[v - vbegin]), path);
    }
    ncCheck(comm, nc_enddef(ncid), "nc_enddef", "-", path);

    for (const auto &axis : axes)
    {
      std::vector<double> values(axis.second);
      std::iota(values.begin(), values.end(), 1.0);
      ncCheck(comm, nc_put_var_double(ncid, axis.first, values.data()), "nc_put_var", "axis",
              path);
    }
    ncCheck(comm, nc_close(ncid), "nc_close", "-", path);
  }

  // Writing into an existing file: add the variables [vbegin, vend) it does not have yet (an output
  // under a new io name), on one rank, through a serial open so that the parallel handle never
  // changes metadata. They take the file's dimensions of matching length, and the storage type of
  // the file's other variables, and are zero-filled so they have storage before the parallel
  // writes.
  void addMissingVariables(MPI_Comm comm, const std::string &path,
                           const std::vector<RestartVar> &vars, const size_t vbegin,
                           const size_t vend, const RegionalGrid &g, const FieldsMetadata &fmd)
  {
    int ncid;
    ncCheck(comm, nc_open(path.c_str(), NC_WRITE, &ncid), "nc_open (add variables)", "-", path);
    std::vector<bool> isNew(vend - vbegin, false);
    nc_type newType = NC_NAT;
    for (size_t v = vbegin; v < vend; ++v)
    {
      int varid;
      if (nc_inq_varid(ncid, vars[v].ioName.c_str(), &varid) == NC_NOERR)
      {
        if (newType == NC_NAT)
        {
          ncCheck(comm, nc_inq_vartype(ncid, varid, &newType), "nc_inq_vartype", vars[v].ioName,
                  path);
        }
      } else {
        isNew[v - vbegin] = true;
      }
    }
    if (std::find(isNew.begin(), isNew.end(), true) == isNew.end())
    {
      ncCheck(comm, nc_close(ncid), "nc_close (add variables)", "-", path);
      return;
    }
    if (newType != NC_FLOAT && newType != NC_DOUBLE) newType = NC_DOUBLE;  // model precision

    int ndimsFile;
    ncCheck(comm, nc_inq_ndims(ncid, &ndimsFile), "nc_inq_ndims", "-", path);
    std::vector<int> dimids(ndimsFile);
    ncCheck(comm, nc_inq_dimids(ncid, &ndimsFile, dimids.data(), 0), "nc_inq_dimids", "-", path);
    ncCheck(comm, nc_redef(ncid), "nc_redef", "-", path);
    int oldMode;
    nc_set_fill(ncid, NC_NOFILL, &oldMode);
    for (size_t v = vbegin; v < vend; ++v)
    {
      if (!isNew[v - vbegin]) continue;
      const RestartVar &var = vars[v];
      int xdim = -1, ydim = -1, zdim = -1, tdim = -1;
      for (const int dimid : dimids)
      {
        char name[NC_MAX_NAME + 1];
        size_t len;
        ncCheck(comm, nc_inq_dim(ncid, dimid, name, &len), "nc_inq_dim", var.ioName, path);
        const std::string dname(name);
        const std::string prefix = dname.substr(0, 5);
        if (xdim < 0 && prefix == "xaxis" && len == static_cast<size_t>(g.nx())) xdim = dimid;
        if (ydim < 0 && prefix == "yaxis" && len == static_cast<size_t>(g.ny())) ydim = dimid;
        if (zdim < 0 && prefix == "zaxis" && len == static_cast<size_t>(var.nlev)) zdim = dimid;
        if (dname == "Time") tdim = dimid;
      }
      if (xdim < 0 || ydim < 0 || tdim < 0 || (var.nlev > 1 && zdim < 0))
      {
        fatal(comm, 52, "cannot add variable " + var.ioName + " to file " + path +
                            ": no matching dimensions");
      }
      oops::Log::info() << "fv3 regional restart: adding new variable " << var.ioName
                        << " to existing file " << path << std::endl;
      std::vector<int> dims = {tdim, ydim, xdim};
      std::vector<size_t> chunks = {1, static_cast<size_t>(g.ny()), static_cast<size_t>(g.nx())};
      if (var.nlev > 1)
      {
        dims.insert(dims.begin() + 1, zdim);
        chunks.insert(chunks.begin() + 1, 1);
      }
      int varid;
      ncCheck(comm, nc_def_var(ncid, var.ioName.c_str(), newType, dims.size(), dims.data(), &varid),
              "nc_def_var", var.ioName, path);
      ncCheck(comm, nc_def_var_chunking(ncid, varid, NC_CHUNKED, chunks.data()),
              "nc_def_var_chunking", var.ioName, path);
      putText(comm, ncid, varid, "long_name", var.field, path);
      putText(comm, ncid, varid, "units", fmd.getFieldMetadata(var.field).getVarUnits(), path);
    }
    ncCheck(comm, nc_enddef(ncid), "nc_enddef", "-", path);
    for (size_t v = vbegin; v < vend; ++v)
    {
      if (!isNew[v - vbegin]) continue;
      const RestartVar &var = vars[v];
      int varid, ndims;
      ncCheck(comm, nc_inq_varid(ncid, var.ioName.c_str(), &varid), "nc_inq_varid", var.ioName,
              path);
      ncCheck(comm, nc_inq_varndims(ncid, varid, &ndims), "nc_inq_varndims", var.ioName, path);
      std::vector<size_t> start, count;
      slabStartCount(ndims, 0, var.nlev, g.nx(), g.ny(), start, count);
      const std::vector<float> zeros(g.nGlobal() * var.nlev, 0.0f);
      ncCheck(comm, nc_put_vara_float(ncid, varid, start.data(), count.data(), zeros.data()),
              "nc_put_vara (zeros)", var.ioName, path);
    }
    ncCheck(comm, nc_close(ncid), "nc_close (add variables)", "-", path);
  }

  // -------------------------------------------------------------------------------------------------
}  // namespace

// -------------------------------------------------------------------------------------------------

void readFV3RegionalRestart(const Geometry &geom, const IoFV3RestartParameters &params,
                            atlas::FieldSet &x, const eckit::LocalConfiguration &ioNames,
                            const eckit::LocalConfiguration &ioScaling)
{
  const RegionalGrid g = regionalGrid(geom);
  const MPI_Comm comm = MPI_Comm_f2c(geom.comm().communicator());
  int rank;
  MPI_Comm_rank(comm, &rank);
  const std::vector<std::string> paths = restartFilePaths(params);
  const FieldsMetadata &fmd = geom.getFieldMetadata();

  // Variables to read. Without ps in the files, ps is computed from delp, which is read in its
  // place (into a work array when delp itself is not a field).
  const bool psFromDelp = x.has(psName) && !params.psinfile.value();
  const bool haveDelp = x.has(delpName);
  std::vector<RestartVar> vars;
  for (const auto &field : x)
  {
    const std::string name = field.name();
    if (name == psName && psFromDelp) continue;
    const int nlev = field.shape(1);
    vars.push_back({name, ioName(name, ioNames),
                    ioFile(name, nlev, fmd.getFieldMetadata(name).getIsTracer()), nlev, true});
  }
  if (psFromDelp && !haveDelp)
  {
    vars.push_back({delpName, ioName(delpName, ioNames),
                    ioFile(delpName, g.npz, fmd.getFieldMetadata(delpName).getIsTracer()), g.npz,
                    false});
  }
  sortByFile(vars);
  const int nvars = static_cast<int>(vars.size());
  std::vector<int> nlevs;
  for (const RestartVar &v : vars) nlevs.push_back(v.nlev);

  const IoPlan plan = planIo(comm, nlevs);
  const std::vector<Slab> slabs = slabList(plan);
  const int myVar = plan.mine.var;
  const int myLbegin = plan.mine.lbegin;
  const size_t nGlobal = g.nGlobal();

  // Slab owners read their levels whole, in the file's precision
  std::vector<float> slabF;
  std::vector<double> slabD;
  int myType = 0;
  MPI_Comm readComm;
  MPI_Comm_split(comm, myVar >= 0 ? vars[myVar].file : MPI_UNDEFINED, rank, &readComm);
  if (myVar >= 0)
  {
    const RestartVar &v = vars[myVar];
    const std::string &path = paths[v.file];
    MPI_Info info;
    MPI_Info_create(&info);
    MPI_Info_set(info, "romio_cb_read", "disable");
    int ncid;
    // Parallel open (no HDF5 file locking), else a plain open for formats it does not support
    int status = nc_open_par(path.c_str(), NC_NOWRITE, readComm, info, &ncid);
    const bool parallel = (status == NC_NOERR);
    if (!parallel) status = nc_open(path.c_str(), NC_NOWRITE, &ncid);
    ncCheck(comm, status, "nc_open", v.ioName, path);
    int varid;
    ncCheck(comm, nc_inq_varid(ncid, v.ioName.c_str(), &varid), "nc_inq_varid", v.ioName, path);
    if (parallel)
    {
      ncCheck(comm, nc_var_par_access(ncid, varid, NC_INDEPENDENT), "nc_var_par_access",
              v.ioName, path);
    }
    const VarShape shape = inquireVarShape(ncid, varid, v.ioName);
    const std::string error = checkVarShape(shape, v.ioName, g, v.nlev);
    if (!error.empty()) fatal(comm, 48, error + " in file " + path);
    myType = shape.type;

    const size_t nmine = plan.mine.lend - myLbegin + 1;
    std::vector<size_t> start, count;
    if (myType == NC_FLOAT)
      slabF.resize(nmine * nGlobal);
    else
      slabD.resize(nmine * nGlobal);
    for (size_t l = 0; l < nmine; ++l)
    {
      slabStartCount(shape.ndims, myLbegin + l, 1, g.nx(), g.ny(), start, count);
      if (myType == NC_FLOAT)
        status = nc_get_vara_float(ncid, varid, start.data(), count.data(), &slabF[l * nGlobal]);
      else
        status = nc_get_vara_double(ncid, varid, start.data(), count.data(), &slabD[l * nGlobal]);
      ncCheck(comm, status, "nc_get_vara", v.ioName, path);
    }
    ncCheck(comm, nc_close(ncid), "nc_close", v.ioName, path);
    MPI_Info_free(&info);
  }
  if (readComm != MPI_COMM_NULL) MPI_Comm_free(&readComm);

  // Every rank needs the precision of every variable: it is the precision of its scatter
  std::vector<int> types(nvars, 0);
  if (myVar >= 0) types[myVar] = myType;
  MPI_Allreduce(MPI_IN_PLACE, types.data(), nvars, MPI_INT, MPI_MAX, comm);

  // Scatter the slabs to the compute domains, a batch of them at a time
  std::vector<double> delpWork(psFromDelp && !haveDelp ? g.nLocal() * g.npz : 0);
  {
    const TwoPhaseDecomposition decomp(comm, g);
    const size_t batch = batchSize(plan, params.max_io_batch_size.value());
    const size_t bandSize = decomp.bandSize();
    const size_t nLocal = g.nLocal();
    std::vector<double> bandWork(batch * bandSize);
    std::vector<double> localWork(batch * nLocal);
    std::vector<MPI_Request> reqs(batch);

    for (size_t b0 = 0; b0 < slabs.size(); b0 += batch)
    {
      const size_t nb = std::min(batch, slabs.size() - b0);
      for (size_t b = 0; b < nb; ++b)
      {
        const Slab &s = slabs[b0 + b];
        const size_t offset = static_cast<size_t>(s.level - myLbegin) * nGlobal;
        if (types[s.var] == NC_FLOAT)
        {
          decomp.scatterPhase1<float>(s.owner, s.owner == rank ? &slabF[offset] : nullptr,
                                      slot<float>(bandWork, b, bandSize), &reqs[b]);
        } else {
          decomp.scatterPhase1<double>(s.owner, s.owner == rank ? &slabD[offset] : nullptr,
                                       slot<double>(bandWork, b, bandSize), &reqs[b]);
        }
      }
      MPI_Waitall(nb, reqs.data(), MPI_STATUSES_IGNORE);
      for (size_t b = 0; b < nb; ++b)
      {
        const Slab &s = slabs[b0 + b];
        if (types[s.var] == NC_FLOAT)
        {
          decomp.scatterPhase2<float>(s.owner, slot<float>(bandWork, b, bandSize),
                                      slot<float>(localWork, b, nLocal), &reqs[b]);
        } else {
          decomp.scatterPhase2<double>(s.owner, slot<double>(bandWork, b, bandSize),
                                       slot<double>(localWork, b, nLocal), &reqs[b]);
        }
      }
      MPI_Waitall(nb, reqs.data(), MPI_STATUSES_IGNORE);

      // Into the fields (owned nodes come first, i fastest), in model precision, scaled
      for (size_t b = 0; b < nb; ++b)
      {
        const Slab &s = slabs[b0 + b];
        const RestartVar &v = vars[s.var];
        const double scale = ioScale(v.field, ioScaling);
        const float *localF = slot<float>(localWork, b, nLocal);
        const double *localD = slot<double>(localWork, b, nLocal);
        const bool isFloat = (types[s.var] == NC_FLOAT);
        if (v.inFieldset)
        {
          auto view = atlas::array::make_view<double, 2>(x.field(v.field));
          for (size_t n = 0; n < nLocal; ++n)
          {
            view(n, s.level) = scale * (isFloat ? localF[n] : localD[n]);
          }
        } else {
          double *dst = &delpWork[s.level * nLocal];
          for (size_t n = 0; n < nLocal; ++n) dst[n] = scale * (isFloat ? localF[n] : localD[n]);
        }
      }
    }
  }

  // Compute ps from delp
  if (psFromDelp)
  {
    auto ps = atlas::array::make_view<double, 2>(x.field(psName));
    const size_t nLocal = g.nLocal();
    for (size_t n = 0; n < nLocal; ++n) ps(n, 0) = g.ptop;
    if (haveDelp)
    {
      const auto delp = atlas::array::make_view<const double, 2>(x.field(delpName));
      for (size_t n = 0; n < nLocal; ++n)
        for (int k = 0; k < g.npz; ++k) ps(n, 0) += delp(n, k);
    } else {
      for (int k = 0; k < g.npz; ++k)
        for (size_t n = 0; n < nLocal; ++n) ps(n, 0) += delpWork[k * nLocal + n];
    }
  }

  for (auto &field : x)
  {
    auto view = atlas::array::make_view<double, 2>(field);
    fillRegionalBoundary(g, view);
  }
}

// -------------------------------------------------------------------------------------------------

void writeFV3RegionalRestart(const Geometry &geom, const IoFV3RestartParameters &params,
                             const atlas::FieldSet &x, const eckit::LocalConfiguration &ioNames,
                             const eckit::LocalConfiguration &ioScaling)
{
  const RegionalGrid g = regionalGrid(geom);
  const MPI_Comm comm = MPI_Comm_f2c(geom.comm().communicator());
  int rank;
  MPI_Comm_rank(comm, &rank);
  const std::vector<std::string> paths = restartFilePaths(params);
  const FieldsMetadata &fmd = geom.getFieldMetadata();

  // Writing into existing files keeps their variables' precision, and writes only the fields
  // listed in "fields to write", if any. ps is not in the model's restart files there; when
  // creating files it is written to sfc_data, as in the FMS path.
  const bool intoExisting = params.write_into_existing_files.value();
  const std::string resolution =
      intoExisting ? std::string("native") : params.default_output_resolution.value();
  if (resolution != "native" && resolution != "32bit" && resolution != "64bit")
  {
    throw eckit::UserError("fv3 restart: unrecognized \"default output resolution\" " +
                           resolution + "; valid options are native, 32bit and 64bit", Here());
  }
  std::vector<std::string> fieldsToWrite;
  if (intoExisting && params.fields_to_write.value())
  {
    fieldsToWrite = *params.fields_to_write.value();
  }

  std::vector<RestartVar> vars;
  for (int i = 0; i < x.size(); ++i)
  {
    const atlas::Field &field = x.field(i);
    const std::string name = field.name();
    if (intoExisting && name == psName) continue;
    if (!fieldsToWrite.empty() &&
        std::find(fieldsToWrite.begin(), fieldsToWrite.end(), name) == fieldsToWrite.end())
    {
      continue;
    }
    const int nlev = field.shape(1);
    vars.push_back({name, ioName(name, ioNames),
                    ioFile(name, nlev, fmd.getFieldMetadata(name).getIsTracer()), nlev, true});
  }
  sortByFile(vars);
  const int nvars = static_cast<int>(vars.size());

  // Whether each file exists, decided on one rank so that every rank takes the same branch
  std::vector<int> fileExists(paths.size(), 0);
  std::vector<int64_t> fileSize(paths.size(), 0);
  if (rank == 0)
  {
    for (const RestartVar &v : vars)
    {
      struct stat st;
      if (stat(paths[v.file].c_str(), &st) == 0)
      {
        fileExists[v.file] = 1;
        fileSize[v.file] = st.st_size;
      }
    }
  }
  MPI_Bcast(fileExists.data(), fileExists.size(), MPI_INT, 0, comm);
  MPI_Bcast(fileSize.data(), fileSize.size(), MPI_INT64_T, 0, comm);
  const std::string fieldsStr = fieldsToWrite.empty() ? "ALL fields" : "specified fields";
  for (size_t v = 0; v < vars.size(); ++v)
  {
    const int file = vars[v].file;
    if (v > 0 && vars[v - 1].file == file) continue;
    const std::string &path = paths[file];
    if (fileExists[file] && fileSize[file] == 0)
    {
      if (intoExisting)
      {
        throw eckit::UserError("fv3 restart: \"write into existing files\" but file is empty: " +
                               path, Here());
      }
      fileExists[file] = 0;  // created from scratch
    }
    if (intoExisting && !fileExists[file])
    {
      throw eckit::UserError("fv3 restart: \"write into existing files\" but file does not exist: "
                             + path, Here());
    }
    std::string action;
    if (intoExisting)
      action = "Replace " + fieldsStr + " in existing file.";
    else if (fileExists[file])
      action = "Clobber existing file and write " + fieldsStr + " (" + resolution + ").";
    else
      action = "Create new file and write " + fieldsStr + " (" + resolution + ").";
    oops::Log::info() << action << " " << path << std::endl;
  }

  // Storage precision of each variable: the existing file's, else from "default output resolution"
  // (native is the model's double precision)
  std::vector<int> types(nvars, resolution == "32bit" ? NC_FLOAT : NC_DOUBLE);
  if (intoExisting) std::fill(types.begin(), types.end(), 0);

  std::vector<int> nlevs;
  for (const RestartVar &v : vars) nlevs.push_back(v.nlev);
  if (nvars > 0)
  {
    const IoPlan plan = planIo(comm, nlevs);
    const std::vector<Slab> slabs = slabList(plan);
    const int myVar = plan.mine.var;
    const int myLbegin = plan.mine.lbegin;
    const size_t nmine = myVar >= 0 ? plan.mine.lend - myLbegin + 1 : 0;
    const size_t nGlobal = g.nGlobal();

    // The slab owners of each file, and the variables of that file [vbegin, vend)
    MPI_Comm writeComm;
    MPI_Comm_split(comm, myVar >= 0 ? vars[myVar].file : MPI_UNDEFINED, rank, &writeComm);
    size_t vbegin = 0, vend = 0;
    std::string path;
    if (myVar >= 0)
    {
      path = paths[vars[myVar].file];
      vbegin = myVar;
      while (vbegin > 0 && vars[vbegin - 1].file == vars[myVar].file) --vbegin;
      vend = myVar;
      while (vend < vars.size() && vars[vend].file == vars[myVar].file) ++vend;
    }

    // Writing into existing files: the owners open each file once, in parallel, and check it
    // before anything is gathered or changed. It stays open until its data are written.
    int ncid = -1;
    MPI_Info info = MPI_INFO_NULL;
    if (myVar >= 0)
    {
      MPI_Info_create(&info);
      MPI_Info_set(info, "romio_cb_write", "disable");
    }
    if (intoExisting && myVar >= 0)
    {
      const RestartVar &v = vars[myVar];
      int writeRank;
      MPI_Comm_rank(writeComm, &writeRank);
      if (writeRank == 0) addMissingVariables(comm, path, vars, vbegin, vend, g, fmd);
      MPI_Barrier(writeComm);
      ncCheck(comm, nc_open_par(path.c_str(), NC_WRITE, writeComm, info, &ncid), "nc_open_par",
              v.ioName, path);
      int varid;
      int status = nc_inq_varid(ncid, v.ioName.c_str(), &varid);
      if (status != NC_NOERR)
      {
        fatal(comm, 48, "variable " + v.ioName + " is not in " + path);
      }
      const VarShape shape = inquireVarShape(ncid, varid, v.ioName);
      const std::string error = checkVarShape(shape, v.ioName, g, v.nlev);
      if (!error.empty()) fatal(comm, 48, error + " in file " + path);
      types[myVar] = shape.type;
      // Collective: all owners of the file go through its variables in the same order
      for (size_t w = vbegin; w < vend; ++w)
      {
        status = nc_inq_varid(ncid, vars[w].ioName.c_str(), &varid);
        if (status == NC_NOERR) status = nc_var_par_access(ncid, varid, NC_INDEPENDENT);
        ncCheck(comm, status, "nc_var_par_access", vars[w].ioName, path);
      }
    }
    if (intoExisting)
    {
      MPI_Allreduce(MPI_IN_PLACE, types.data(), nvars, MPI_INT, MPI_MAX, comm);
    }

    // Gather the compute domains into the owners' slabs, in the file's precision
    std::vector<float> slabF;
    std::vector<double> slabD;
    if (myVar >= 0)
    {
      if (types[myVar] == NC_FLOAT)
        slabF.resize(nmine * nGlobal);
      else
        slabD.resize(nmine * nGlobal);
    }
    {
      const TwoPhaseDecomposition decomp(comm, g);
      const size_t batch = batchSize(plan, params.max_io_batch_size.value());
      const size_t bandSize = decomp.bandSize();
      const size_t nLocal = g.nLocal();
      std::vector<double> bandWork(batch * bandSize);
      std::vector<double> localWork(batch * nLocal);
      std::vector<MPI_Request> reqs(batch);

      for (size_t b0 = 0; b0 < slabs.size(); b0 += batch)
      {
        const size_t nb = std::min(batch, slabs.size() - b0);
        for (size_t b = 0; b < nb; ++b)
        {
          const Slab &s = slabs[b0 + b];
          const RestartVar &v = vars[s.var];
          double scale = ioScale(v.field, ioScaling);
          if (scale == 0.0) scale = 1.0;
          const auto view = atlas::array::make_view<const double, 2>(x.field(v.field));
          if (types[s.var] == NC_FLOAT)
          {
            float *local = slot<float>(localWork, b, nLocal);
            for (size_t n = 0; n < nLocal; ++n) local[n] = view(n, s.level) / scale;
            decomp.gatherPhase1<float>(s.owner, local, slot<float>(bandWork, b, bandSize),
                                       &reqs[b]);
          } else {
            double *local = slot<double>(localWork, b, nLocal);
            for (size_t n = 0; n < nLocal; ++n) local[n] = view(n, s.level) / scale;
            decomp.gatherPhase1<double>(s.owner, local, slot<double>(bandWork, b, bandSize),
                                        &reqs[b]);
          }
        }
        MPI_Waitall(nb, reqs.data(), MPI_STATUSES_IGNORE);
        for (size_t b = 0; b < nb; ++b)
        {
          const Slab &s = slabs[b0 + b];
          const size_t offset = static_cast<size_t>(s.level - myLbegin) * nGlobal;
          if (types[s.var] == NC_FLOAT)
          {
            decomp.gatherPhase2<float>(s.owner, slot<float>(bandWork, b, bandSize),
                                       s.owner == rank ? &slabF[offset] : nullptr, &reqs[b]);
          } else {
            decomp.gatherPhase2<double>(s.owner, slot<double>(bandWork, b, bandSize),
                                        s.owner == rank ? &slabD[offset] : nullptr, &reqs[b]);
          }
        }
        MPI_Waitall(nb, reqs.data(), MPI_STATUSES_IGNORE);
      }
    }

    if (myVar >= 0)
    {
      int writeRank;
      MPI_Comm_rank(writeComm, &writeRank);

      // Checksums of the variables of the file, summed over its owners
      std::vector<uint64_t> sums(vend - vbegin, 0);
      sums[myVar - vbegin] = (types[myVar] == NC_FLOAT) ? checksum(slabF.data(), slabF.size())
                                                        : checksum(slabD.data(), slabD.size());
      MPI_Allreduce(MPI_IN_PLACE, sums.data(), sums.size(), MPI_UINT64_T, MPI_SUM, writeComm);

      if (!intoExisting)
      {
#if NC_VERSION_MAJOR > 4 || (NC_VERSION_MAJOR == 4 && NC_VERSION_MINOR >= 9)
        // Align the chunks to the Lustre stripe size
        nc_set_alignment(0, params.lustre_stripe_size.value());
#endif
        // Stripe the file over a share of 32 OSTs proportional to its levels
        const int totalLevels = std::accumulate(nlevs.begin(), nlevs.end(), 0);
        const int fileLevels = std::accumulate(nlevs.begin() + vbegin, nlevs.begin() + vend, 0);
        const int osts = std::max(1, static_cast<int>(std::lround(32.0 * fileLevels /
                                                                  totalLevels)));
        MPI_Info_set(info, "striping_factor", std::to_string(osts).c_str());
        MPI_Info_set(info, "striping_unit",
                     std::to_string(params.lustre_stripe_size.value()).c_str());
        if (writeRank == 0)
        {
          createRestartFile(comm, path, vars[myVar].file, vars, vbegin, vend, types, sums, g, fmd,
                            info);
        }
        MPI_Barrier(writeComm);
        // Have every node's file system client see the new file before HDF5 opens it
        {
          std::ifstream touch(path);
        }
        MPI_Barrier(writeComm);
        ncCheck(comm, nc_open_par(path.c_str(), NC_WRITE, writeComm, info, &ncid), "nc_open_par",
                vars[myVar].ioName, path);
      }

      // Every owner of the file goes through all its variables; only the owner of a variable's
      // levels writes data, the others write nothing.
      for (size_t w = vbegin; w < vend; ++w)
      {
        int varid, ndims;
        ncCheck(comm, nc_inq_varid(ncid, vars[w].ioName.c_str(), &varid), "nc_inq_varid",
                vars[w].ioName, path);
        ncCheck(comm, nc_var_par_access(ncid, varid, NC_INDEPENDENT), "nc_var_par_access",
                vars[w].ioName, path);
        ncCheck(comm, nc_inq_varndims(ncid, varid, &ndims), "nc_inq_varndims", vars[w].ioName,
                path);
        std::vector<size_t> start(ndims, 0), count(ndims, 0);
        if (static_cast<int>(w) == myVar)
        {
          slabStartCount(ndims, myLbegin, nmine, g.nx(), g.ny(), start, count);
        }
        const float dummyF = 0.0f;
        const double dummyD = 0.0;
        int status;
        if (types[w] == NC_FLOAT)
        {
          status = nc_put_vara_float(ncid, varid, start.data(), count.data(),
                                     static_cast<int>(w) == myVar ? slabF.data() : &dummyF);
        } else {
          status = nc_put_vara_double(ncid, varid, start.data(), count.data(),
                                      static_cast<int>(w) == myVar ? slabD.data() : &dummyD);
        }
        ncCheck(comm, status, "nc_put_vara", vars[w].ioName, path);
      }
      ncCheck(comm, nc_close(ncid), "nc_close", "-", path);
      MPI_Info_free(&info);

      // Writing into an existing file: update the checksums through a serial open, after the
      // parallel close. Metadata are never changed on the parallel handle.
      if (intoExisting)
      {
        MPI_Barrier(writeComm);
        if (writeRank == 0)
        {
          ncCheck(comm, nc_open(path.c_str(), NC_WRITE, &ncid), "nc_open", "-", path);
          ncCheck(comm, nc_redef(ncid), "nc_redef", "-", path);
          for (size_t w = vbegin; w < vend; ++w)
          {
            int varid;
            ncCheck(comm, nc_inq_varid(ncid, vars[w].ioName.c_str(), &varid), "nc_inq_varid",
                    vars[w].ioName, path);
            putText(comm, ncid, varid, "checksum", checksumString(sums[w - vbegin]), path);
          }
          ncCheck(comm, nc_enddef(ncid), "nc_enddef", "-", path);
          ncCheck(comm, nc_close(ncid), "nc_close", "-", path);
        }
      }
      MPI_Comm_free(&writeComm);
    }
  }

  // Date and time in coupler.res, as the FMS path writes it
  if (rank == 0 && !params.skip_coupler_file.value())
  {
    std::FILE *f = std::fopen(paths[kCplr].c_str(), "w");
    if (f == nullptr) throw eckit::WriteError("fv3 restart: cannot write " + paths[kCplr], Here());
    std::fprintf(f, "%6d        %s\n", params.calendar_type.value(),
                 "(Calendar: no_calendar=0, thirty_day_months=1, julian=2, gregorian=3, noleap=4)");
    std::fprintf(f, "%6d%6d%6d%6d%6d%6d        %s\n", 0, 0, 0, 0, 0, 0,
                 "Model start time:   year, month, day, hour, minute, second");
    std::fprintf(f, "%6d%6d%6d%6d%6d%6d        %s\n", 0, 0, 0, 0, 0, 0,
                 "Current model time: year, month, day, hour, minute, second");
    std::fclose(f);
  }
}

// -------------------------------------------------------------------------------------------------

}  // namespace ijedi
