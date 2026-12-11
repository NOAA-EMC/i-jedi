#include "ijedi/Io/fv3-restart/FV3RegionalRestartUtils.h"

#include <netcdf_par.h>

#include <algorithm>
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <map>
#include <numeric>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "eckit/exception/Exceptions.h"

#include "oops/util/abor1_cpp.h"
#include "oops/util/Logger.h"

#include "ijedi/Geometry/Geometry.h"
#include "ijedi/Io/fv3-restart/IoFV3Restart.h"

namespace ijedi
{
namespace fv3regional
{
namespace
{
  // -------------------------------------------------------------------------------------------------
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

  // The slab owners of each I/O slot (see SlabOwner)
  std::vector<SlabOwner> distributeIoWork(const int npes, const std::vector<int> &nlev)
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
      ABORT("the regional restart I/O needs at least " +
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
}  // namespace

  // -------------------------------------------------------------------------------------------------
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
      ABORT(msg);
    }
  }

  // -------------------------------------------------------------------------------------------------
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

  bool isTracer(const std::string &name)
  {
    static const std::unordered_set<std::string> tracers = {
      "aerosol_ice_number_concentration",
      "aerosol_water_number_concentration",
      "cloud_area_fraction_in_atmosphere_layer",
      "cloud_droplet_number_concentration",
      "cloud_ice_number_concentration",
      "cloud_liquid_ice",
      "cloud_liquid_water",
      "convective_cloud_area_fraction",
      "ech4",
      "fraction_of_convective_cloud_that_is_ice",
      "fraction_of_large_scale_cloud_that_is_ice",
      "graupel",
      "graupel_number_concentration",
      "hail",
      "hail_number_concentration",
      "initial_mass_fraction_of_convective_cloud_condensate",
      "initial_mass_fraction_of_large_scale_cloud_condensate",
      "mass_fraction_of_convective_cloud_ice_water",
      "mass_fraction_of_convective_cloud_liquid_water",
      "mass_fraction_of_dust001_in_air",
      "mass_fraction_of_dust002_in_air",
      "mass_fraction_of_dust003_in_air",
      "mass_fraction_of_dust004_in_air",
      "mass_fraction_of_dust005_in_air",
      "mass_fraction_of_hydrophilic_black_carbon_in_air",
      "mass_fraction_of_hydrophilic_organic_carbon_in_air",
      "mass_fraction_of_hydrophobic_black_carbon_in_air",
      "mass_fraction_of_hydrophobic_organic_carbon_in_air",
      "mass_fraction_of_large_scale_cloud_ice_water",
      "mass_fraction_of_large_scale_cloud_liquid_water",
      "mass_fraction_of_nitrate001_in_air",
      "mass_fraction_of_nitrate002_in_air",
      "mass_fraction_of_nitrate003_in_air",
      "mass_fraction_of_sea_salt001_in_air",
      "mass_fraction_of_sea_salt002_in_air",
      "mass_fraction_of_sea_salt003_in_air",
      "mass_fraction_of_sea_salt004_in_air",
      "mass_fraction_of_sea_salt005_in_air",
      "mass_fraction_of_so2_in_air",
      "mass_fraction_of_sulfate_in_air",
      "mole_fraction_of_ozone_in_air",
      "odd_oxygen_mixing_ratio",
      "ozone_mass_mixing_ratio",
      "pm25ac",
      "pm25at",
      "pm25co",
      "rain_number_concentration",
      "rain_water",
      "relative_humidity",
      "saturation_water_vapor_mixing_ratio_wrt_moist_air",
      "sgs_tke",
      "snow_number_concentration",
      "snow_water",
      "volume_extinction_in_air_due_to_aerosol_particles_lambda1",
      "volume_extinction_in_air_due_to_aerosol_particles_lambda2",
      "volume_extinction_in_air_due_to_aerosol_particles_lambda3",
      "volume_mixing_ratio_of_co",
      "volume_mixing_ratio_of_hcho",
      "volume_mixing_ratio_of_no",
      "volume_mixing_ratio_of_no2",
      "volume_mixing_ratio_of_o3",
      "volume_mixing_ratio_of_oh",
      "water_vapor_mixing_ratio_wrt_dry_air",
      "water_vapor_mixing_ratio_wrt_moist_air",
    };
    return tracers.count(name) > 0;
  }

  int ioFile(const std::string &name, const int nlev)
  {
    auto contains = [&name](const char *s) { return name.find(s) != std::string::npos; };
    int file = kCore;
    if (isTracer(name)) file = kTrcr;
    if (nlev == 1) file = kSfcd;
    if (name == psName) file = kSfcd;
    if (name == "geopotential_at_surface") file = kCore;
    if (name == "eastward_wind_at_surface_adjacent_layer") file = kSfcw;
    if (name == "northward_wind_at_surface_adjacent_layer") file = kSfcw;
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

  void sortByFile(std::vector<RestartVar> &vars)
  {
    std::stable_sort(vars.begin(), vars.end(),
                     [](const RestartVar &a, const RestartVar &b) { return a.file < b.file; });
  }

  // -------------------------------------------------------------------------------------------------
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
    plan.slots = distributeIoWork(npes, nlev);
    const size_t mySlot = std::find(plan.spread.begin(), plan.spread.end(), rank) -
                          plan.spread.begin();
    plan.mine = plan.slots[mySlot];
    return plan;
  }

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

  size_t batchSize(const IoPlan &plan, const int maxBatch)
  {
    int batch = std::max(1, plan.numNodes);
    if (maxBatch > 0) batch = std::min(batch, maxBatch);
    return static_cast<size_t>(batch);
  }

  // -------------------------------------------------------------------------------------------------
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

  void createRestartFile(MPI_Comm comm, const std::string &path, const int file,
                         const std::vector<RestartVar> &vars, const size_t vbegin,
                         const size_t vend, const std::vector<int> &types,
                         const std::vector<uint64_t> &sums, const RegionalGrid &g, MPI_Info info)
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

  void addMissingVariables(MPI_Comm comm, const std::string &path,
                           const std::vector<RestartVar> &vars, const size_t vbegin,
                           const size_t vend, const RegionalGrid &g)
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
        ABORT("cannot add variable " + var.ioName + " to file " + path +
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
      int format;
      ncCheck(comm, nc_inq_format(ncid, &format), "nc_inq_format", "-", path);
      if (format == NC_FORMAT_NETCDF4 || format == NC_FORMAT_NETCDF4_CLASSIC)
      {
        ncCheck(comm, nc_def_var_chunking(ncid, varid, NC_CHUNKED, chunks.data()),
                "nc_def_var_chunking", var.ioName, path);
      }
      putText(comm, ncid, varid, "long_name", var.field, path);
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
      const std::vector<float> zeros(g.nGlobal(), 0.0f);
      for (int level = 0; level < var.nlev; ++level)
      {
        slabStartCount(ndims, level, 1, g.nx(), g.ny(), start, count);
        ncCheck(comm, nc_put_vara_float(ncid, varid, start.data(), count.data(), zeros.data()),
                "nc_put_vara (zeros)", var.ioName, path);
      }
    }
    ncCheck(comm, nc_close(ncid), "nc_close (add variables)", "-", path);
  }

  // -------------------------------------------------------------------------------------------------
}  // namespace fv3regional
}  // namespace ijedi
