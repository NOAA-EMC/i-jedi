#include <netcdf.h>

#include <algorithm>
#include <map>
#include <ostream>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/functionspace/NodeColumns.h"
#include "atlas/option.h"

#include "eckit/exception/Exceptions.h"

#include "oops/util/Logger.h"
#include "oops/util/Timer.h"

#include "ijedi/Geometry/Geometry.h"
#include "ijedi/Geometry/mom6/GeometryMOM6.h"
#include "ijedi/Io/mom6/FillMaskedCells.h"
#include "ijedi/Io/mom6/IoMOM6.h"
#include "ijedi/Io/mom6/ReadMOM6Netcdf.h"
#include "ijedi/Io/mom6/VelocityStagger.h"
#include "ijedi/Io/mom6/WriteMOM6Netcdf.h"
#include "ijedi/Io/utils/GridIndex.h"
#include "ijedi/Io/utils/IndexedFieldNames.h"
#include "ijedi/Io/utils/Netcdf.h"

namespace ijedi
{
  namespace
  {
    // True if x holds any eastward/northward velocity component.
    bool hasVelocity(const atlas::FieldSet & x)
    {
      for (const auto & pair : mom6::velocityPairs())
        if (x.has(pair.first) || x.has(pair.second)) return true;
      return false;
    }

    // Gather the geometry rotation and mask onto the full structured grid on
    // root (collective).  Points outside the JEDI mesh are land: mask 0, no
    // rotation.
    mom6::VelocityGridInfo gatherVelocityGrid(const Geometry & geom)
    {
      const auto modelData = geom.modelData();
      mom6::VelocityGridInfo info;
      info.ni = modelData.getInt("ni");
      info.nj = modelData.getInt("nj");
      info.nz = modelData.getInt("nz");
      info.hasFold = modelData.getBool("has northern fold");

      const atlas::FieldSet & gf = geom.fields();
      const auto fs = atlas::functionspace::NodeColumns(gf.field("cos_rot").functionspace());
      auto localGidx = atlas::array::make_view<atlas::gidx_t, 1>(gridIndex(fs));
      atlas::Field gidx = fs.createField<double>(atlas::option::name("__gidx")
                                                 | atlas::option::levels(1));
      {
        auto v = atlas::array::make_view<double, 2>(gidx);
        for (atlas::idx_t n = 0; n < fs.nodes().size(); ++n)
          v(n, 0) = static_cast<double>(localGidx(n));
      }
      auto gather = [&](const atlas::Field & f) {
        atlas::Field g = fs.createField<double>(atlas::option::name(f.name())
                                                | atlas::option::levels(f.shape(1))
                                                | atlas::option::global());
        fs.gather(f, g);
        return g;
      };
      const atlas::Field gIdx = gather(gidx);
      const atlas::Field gCos = gather(gf.field("cos_rot"));
      const atlas::Field gSin = gather(gf.field("sin_rot"));
      const atlas::Field gMask = gather(gf.field("mask3d"));

      if (geom.getComm().rank() == 0) {
        const size_t nh = static_cast<size_t>(info.nj) * info.ni;
        info.cosRot.assign(nh, 1.0);
        info.sinRot.assign(nh, 0.0);
        info.mask3d.assign(static_cast<size_t>(info.nz) * nh, 0.0);
        auto vIdx = atlas::array::make_view<double, 2>(gIdx);
        auto vCos = atlas::array::make_view<double, 2>(gCos);
        auto vSin = atlas::array::make_view<double, 2>(gSin);
        auto vMask = atlas::array::make_view<double, 2>(gMask);
        for (atlas::idx_t n = 0; n < gIdx.shape(0); ++n) {
          const size_t flat = static_cast<size_t>(vIdx(n, 0)) - 1;
          info.cosRot[flat] = vCos(n, 0);
          info.sinRot[flat] = vSin(n, 0);
          for (int k = 0; k < info.nz; ++k)
            info.mask3d[static_cast<size_t>(k) * nh + flat] = vMask(n, k);
        }
      }
      return info;
    }

    // ---------------------------------------------------------------------------------------------
    // Indexed fields (see IndexedFieldNames.h): field f of x is slice index-1 along the index
    // dimension of the file variable(s) fileVars (one per level)
    struct IndexedField {
      int field;
      IndexedFieldName name;
    };

    std::vector<IndexedField> findIndexedFields(const atlas::FieldSet & x,
                                                const eckit::Configuration & fileionames) {
      std::vector<IndexedField> found;
      for (int f = 0; f < x.size(); ++f) {
        IndexedField idx{f, {}};
        if (resolveIndexedFieldName(fileionames, x.field(f).name(), x.field(f).shape(1),
                                    idx.name)) {
          found.push_back(idx);
        }
      }
      return found;
    }

    // Where the file variables of the indexed fields are: per variable, the first of the files
    // that holds it (-1: none; files that do not exist are skipped), with, per file, the length
    // of its index dimension and the names of its y and x dimensions. Rank 0 inquires, then
    // broadcasts; all ranks throw together if a variable is missing (when required) or an index
    // is out of range.
    struct IndexedLayout {
      std::vector<std::string> vars;   // unique file variables
      std::vector<int> fileOfVar;      // per variable: index in the file list, or -1
      std::vector<int> nIndex;         // per file: length of the index dimension (0: none)
      std::vector<int> yDim, xDim;     // per file: position in the candidate lists below
    };
    const std::vector<std::string> & yDimCandidates() {
      static const std::vector<std::string> c = {"lath", "yh", "yaxis_1", "ny", "nj"};
      return c;
    }
    const std::vector<std::string> & xDimCandidates() {
      static const std::vector<std::string> c = {"lonh", "xh", "xaxis_1", "nx", "ni"};
      return c;
    }

    IndexedLayout locateIndexedFields(const std::vector<IndexedField> & fields,
                                      const std::vector<std::string> & files,
                                      const std::string & indexDim, bool requireAll,
                                      const eckit::mpi::Comm & comm) {
      IndexedLayout lay;
      std::map<std::string, int> maxIndex;
      for (const auto & f : fields) {
        for (const auto & v : f.name.fileVars) {
          if (!maxIndex.count(v)) {
            lay.vars.push_back(v);
            maxIndex[v] = 0;
          }
          maxIndex[v] = std::max(maxIndex[v], f.name.index);
        }
      }
      const int nv = lay.vars.size(), nf = files.size();
      lay.fileOfVar.assign(nv, -1);
      lay.nIndex.assign(nf, 0);
      lay.yDim.assign(nf, -1);
      lay.xDim.assign(nf, -1);
      std::string error;
      if (comm.rank() == 0) {
        // A file that cannot be opened is skipped (on write, the ocean file may not exist yet),
        // but named if a variable is then not found: e.g. an ice file that was not staged
        std::string unopened;
        for (int i = 0; i < nf; ++i) {
          int ncid = -1;
          if (nc_open(files[i].c_str(), NC_NOWRITE, &ncid) != NC_NOERR) {
            unopened += (unopened.empty() ? "" : ", ") + files[i];
            continue;
          }
          int dimid = -1;
          size_t len = 0;
          if (nc_inq_dimid(ncid, indexDim.c_str(), &dimid) == NC_NOERR
              && nc_inq_dimlen(ncid, dimid, &len) == NC_NOERR) lay.nIndex[i] = len;
          for (size_t c = 0; c < yDimCandidates().size(); ++c) {
            if (lay.yDim[i] < 0 && nc_inq_dimid(ncid, yDimCandidates()[c].c_str(), &dimid)
                == NC_NOERR) lay.yDim[i] = c;
            if (lay.xDim[i] < 0 && nc_inq_dimid(ncid, xDimCandidates()[c].c_str(), &dimid)
                == NC_NOERR) lay.xDim[i] = c;
          }
          for (int v = 0; v < nv; ++v) {
            int varid = -1;
            if (lay.fileOfVar[v] < 0 && nc_inq_varid(ncid, lay.vars[v].c_str(), &varid)
                == NC_NOERR) lay.fileOfVar[v] = i;
          }
          nc_close(ncid);
        }
        for (int v = 0; v < nv && error.empty(); ++v) {
          const int i = lay.fileOfVar[v];
          if (i < 0) {
            if (requireAll) {
              error = "no variable " + lay.vars[v] + " in the files";
              if (!unopened.empty()) error += " (cannot open " + unopened + ")";
            }
            continue;
          }
          if (lay.nIndex[i] < maxIndex[lay.vars[v]]) {
            error = files[i] + ": " + lay.vars[v] + " needs index " +
                    std::to_string(maxIndex[lay.vars[v]]) + " of dimension " + indexDim +
                    ", which has length " + std::to_string(lay.nIndex[i]);
          } else if (lay.yDim[i] < 0 || lay.xDim[i] < 0) {
            error = files[i] + ": no horizontal dimensions";
          }
        }
      }
      int failed = error.empty() ? 0 : 1;
      comm.broadcast(failed, 0);
      if (failed) {
        throw eckit::UserError("IoMOM6 (indexed field io names): " + (comm.rank() == 0 ? error
                               : std::string("check failed on rank 0")), Here());
      }
      comm.broadcast(lay.fileOfVar.begin(), lay.fileOfVar.end(), 0);
      comm.broadcast(lay.nIndex.begin(), lay.nIndex.end(), 0);
      comm.broadcast(lay.yDim.begin(), lay.yDim.end(), 0);
      comm.broadcast(lay.xDim.begin(), lay.xDim.end(), 0);
      return lay;
    }

    // The file variables of file i, each a field with one level per index
    atlas::FieldSet readIndexedVariables(const IndexedLayout & lay, int i,
                                         const std::vector<std::string> & files,
                                         const std::string & indexDim,
                                         const atlas::FunctionSpace & functionSpace,
                                         const GeometryMOM6 & geom) {
      const atlas::functionspace::NodeColumns fs(functionSpace);
      atlas::FieldSet vfs;
      std::vector<std::string> names;
      for (size_t v = 0; v < lay.vars.size(); ++v) {
        if (lay.fileOfVar[v] != i) continue;
        vfs.add(fs.createField<double>(atlas::option::name(lay.vars[v])
                                       | atlas::option::levels(lay.nIndex[i])));
        names.push_back(lay.vars[v]);
      }
      if (vfs.size() > 0) {
        readMOM6NetcdfBlocks({files[i]}, vfs, names, std::vector<double>(names.size(), 0.0),
                             geom, {indexDim});
      }
      return vfs;
    }
  }  // namespace

  // -------------------------------------------------------------------------------------------------
  static IoMaker<IoMOM6> makerIoMOM6_("mom6");
  // -------------------------------------------------------------------------------------------------
  IoMOM6::IoMOM6(const Geometry &geom, const Parameters_ &params)
      : IoBase(geom, params.toConfiguration()),
        geom_(geom)
  {
    util::Timer timer(classname(), "IoMOM6");
    oops::Log::trace() << classname() << " constructor starting" << std::endl;

    const std::string datapath = params.datapath.value();

    writeFilepath_ = datapath + "/" + params.ocn_file.value();
    readFilepaths_.push_back(writeFilepath_);

    const auto addFile = [&](const boost::optional<std::string> & opt) {
      if (opt) readFilepaths_.push_back(datapath + "/" + *opt);
    };
    addFile(params.ice_file.value());
    addFile(params.fix_file.value());

    const std::string velocityGrid = params.velocity_grid.value();
    if (velocityGrid != "tracer" && velocityGrid != "native")
      throw eckit::UserError(classname() + ": velocity grid must be tracer or native, got "
                             + velocityGrid, Here());
    nativeVelocity_ = (velocityGrid == "native");

    if (params.thickness_from_volume.value())
      thicknessFromVolume_ = *params.thickness_from_volume.value();

    if (params.index_dimension.value()) indexDimension_ = *params.index_dimension.value();

    oops::Log::trace() << classname() << " constructor done" << std::endl;
  }

  // -------------------------------------------------------------------------------------------------
  void IoMOM6::read(atlas::FieldSet &x, const eckit::LocalConfiguration &fileionames,
                    const eckit::LocalConfiguration &fileioscaling) const
  {
    util::Timer timer(classname(), "read state");
    oops::Log::trace() << classname() << " read state starting" << std::endl;

    // Indexed fields (see IndexedFieldNames.h) are read after the others
    const std::vector<IndexedField> indexed = findIndexedFields(x, fileionames);
    std::vector<bool> isIndexed(x.size(), false);
    for (const auto & f : indexed) isIndexed[f.field] = true;

    // Resolve variable names and scalings for all fields ("thickness from volume" fields are
    // read from their volume variable)
    std::vector<std::string> fileVarNames;
    std::vector<double> scalings;
    for (int f = 0; f < x.size(); ++f) {
      const std::string jediName = x.field(f).name();
      const auto volume = thicknessFromVolume_.find(jediName);
      if (isIndexed[f]) {
        fileVarNames.push_back("");
      } else if (volume != thicknessFromVolume_.end()) {
        fileVarNames.push_back(volume->second);
      } else {
        fileVarNames.push_back(fileionames.has(jediName)
                               ? fileionames.getString(jediName) : "");
      }
      scalings.push_back(fileioscaling.has(jediName)
                         ? fileioscaling.getDouble(jediName) : 0.0);
    }

    // Delegate to the NetCDF reader.  On a MOM6 geometry every task reads only
    // its MOM6 block and scatters it to its JEDI points; otherwise root reads
    // whole variables and scatters them.
    const auto * mom6Geom = dynamic_cast<const GeometryMOM6 *>(&geom_.geometryImpl());
    if (mom6Geom != nullptr) {
      readMOM6NetcdfBlocks(readFilepaths_, x, fileVarNames, scalings, *mom6Geom);
    } else if (hasVelocity(x)) {
      const mom6::VelocityGridInfo velGrid = gatherVelocityGrid(geom_);
      readMOM6Netcdf(readFilepaths_, x, fileVarNames, scalings, geom_.getComm(), &velGrid);
    } else {
      readMOM6Netcdf(readFilepaths_, x, fileVarNames, scalings, geom_.getComm());
    }

    // Indexed fields: each task reads its block of the file variables (one level per index),
    // then level l of a field is slice index-1 of its variable of level l
    if (!indexed.empty()) {
      if (mom6Geom == nullptr)
        throw eckit::UserError(classname() + ": indexed field io names need a MOM6 geometry",
                               Here());
      if (indexDimension_.empty())
        throw eckit::UserError(classname() + ": indexed field io names need \"index dimension\"",
                               Here());
      const IndexedLayout lay = locateIndexedFields(indexed, readFilepaths_, indexDimension_,
                                                    true, geom_.getComm());
      std::map<std::string, atlas::Field> vars;
      for (size_t i = 0; i < readFilepaths_.size(); ++i) {
        const atlas::FieldSet vfs = readIndexedVariables(lay, i, readFilepaths_, indexDimension_,
                                                         x.field(0).functionspace(), *mom6Geom);
        for (const auto & v : vfs) vars[v.name()] = v;
      }
      for (const auto & f : indexed) {
        auto view = atlas::array::make_view<double, 2>(x.field(f.field));
        const double scale = scalings[f.field];
        for (size_t l = 0; l < f.name.fileVars.size(); ++l) {
          const auto vview = atlas::array::make_view<const double, 2>(
            vars.at(f.name.fileVars[l]));
          for (atlas::idx_t n = 0; n < view.shape(0); ++n) {
            view(n, l) = vview(n, f.name.index - 1);
            if (scale != 0.0) view(n, l) *= scale;
          }
        }
      }
    }

    // Apply boundary conditions to masked (land) cells: nearest-neighbour extrapolation or
    // zero, depending on the variable (see FillMaskedCells)
    applyBoundaryConditions(x, geom_.fields().field("mask3d"));

    // Per-cell volumes -> thicknesses per ice area (as soca reads the CICE history files)
    divideVolumesByIceFraction(x);

    oops::Log::trace() << classname() << " read state done" << std::endl;
  }

  // -------------------------------------------------------------------------------------------------
  void IoMOM6::divideVolumesByIceFraction(atlas::FieldSet &x) const
  {
    bool any = false;
    for (const auto & entry : thicknessFromVolume_) any = any || x.has(entry.first);
    if (!any) return;
    if (!x.has("sea_ice_area_fraction"))
      throw eckit::UserError(classname() + ": \"thickness from volume\" needs "
                             "sea_ice_area_fraction in the variables read", Here());

    const auto fraction = atlas::array::make_view<const double, 2>(x["sea_ice_area_fraction"]);
    for (const auto & entry : thicknessFromVolume_) {
      if (!x.has(entry.first)) continue;
      auto thickness = atlas::array::make_view<double, 2>(x[entry.first]);
      for (atlas::idx_t n = 0; n < thickness.shape(0); ++n)
        for (atlas::idx_t k = 0; k < thickness.shape(1); ++k)
          thickness(n, k) = fraction(n, 0) > 0.0 ? thickness(n, k) / fraction(n, 0) : 0.0;
      oops::Log::info() << classname() << ": " << entry.first << " <- " << entry.second
                        << " / sea_ice_area_fraction" << std::endl;
    }
  }

  // -------------------------------------------------------------------------------------------------
  void IoMOM6::write(const atlas::FieldSet &x, const eckit::LocalConfiguration &fileionames,
                     const eckit::LocalConfiguration &fileioscaling) const
  {
    util::Timer timer(classname(), "write state");
    oops::Log::trace() << classname() << " write state starting" << std::endl;

    // Get geometry info
    const auto modelData = geom_.modelData();
    const int ni = modelData.getInt("ni");
    const int nj = modelData.getInt("nj");
    const int nz = modelData.getInt("nz");

    // Indexed fields (see IndexedFieldNames.h) update, in place, the existing file (ocean, ice
    // or fix) that holds their variables, so that the indexes and variables JEDI does not hold
    // keep their values; this is done first, as the ocean file may be created below
    const auto * mom6Geom = dynamic_cast<const GeometryMOM6 *>(&geom_.geometryImpl());
    const std::vector<IndexedField> indexed = findIndexedFields(x, fileionames);
    std::vector<bool> isIndexed(x.size(), false);
    for (const auto & f : indexed) isIndexed[f.field] = true;
    if (!indexed.empty()) {
      if (mom6Geom == nullptr)
        throw eckit::UserError(classname() + ": indexed field io names need a MOM6 geometry",
                               Here());
      if (indexDimension_.empty())
        throw eckit::UserError(classname() + ": indexed field io names need \"index dimension\"",
                               Here());
      const IndexedLayout lay = locateIndexedFields(indexed, readFilepaths_, indexDimension_,
                                                    true, geom_.getComm());
      for (size_t i = 0; i < readFilepaths_.size(); ++i) {
        atlas::FieldSet vfs = readIndexedVariables(lay, i, readFilepaths_, indexDimension_,
                                                   x.field(0).functionspace(), *mom6Geom);
        if (vfs.size() == 0) continue;
        for (const auto & f : indexed) {
          const auto view = atlas::array::make_view<const double, 2>(x.field(f.field));
          for (size_t l = 0; l < f.name.fileVars.size(); ++l) {
            if (!vfs.has(f.name.fileVars[l])) continue;
            auto vview = atlas::array::make_view<double, 2>(vfs.field(f.name.fileVars[l]));
            for (atlas::idx_t n = 0; n < view.shape(0); ++n)
              vview(n, f.name.index - 1) = view(n, l);
          }
        }
        std::vector<std::string> names;
        for (const auto & v : vfs) names.push_back(v.name());
        updateNetcdf(readFilepaths_[i], vfs, names,
                     NetcdfLayout{{yDimCandidates()[lay.yDim[i]], xDimCandidates()[lay.xDim[i]]},
                                  {indexDimension_}},
                     geom_.getComm());
      }
    }

    // Resolve variable names for the other fields
    std::vector<std::string> fileVarNames;
    bool anyPlain = false;
    for (int f = 0; f < x.size(); ++f) {
      const std::string jediName = x.field(f).name();
      fileVarNames.push_back(!isIndexed[f] && fileionames.has(jediName)
                             ? fileionames.getString(jediName) : "");
      anyPlain = anyPlain || !isIndexed[f];
    }
    if (!anyPlain) {
      oops::Log::trace() << classname() << " write state done" << std::endl;
      return;
    }

    // Delegate to the NetCDF writer.  On a MOM6 geometry every task writes its
    // own MOM6 block (parallel NetCDF-4); otherwise root gathers and writes.
    if (mom6Geom != nullptr) {
      writeMOM6NetcdfBlocks(writeFilepath_, x, fileVarNames, nz, *mom6Geom, nativeVelocity_);
    } else if (nativeVelocity_ && hasVelocity(x)) {
      const mom6::VelocityGridInfo velGrid = gatherVelocityGrid(geom_);
      writeMOM6Netcdf(writeFilepath_, x, fileVarNames, ni, nj, nz, geom_.getComm(),
                      true, &velGrid);
    } else {
      writeMOM6Netcdf(writeFilepath_, x, fileVarNames, ni, nj, nz, geom_.getComm());
    }

    oops::Log::trace() << classname() << " write state done" << std::endl;
  }
  // -------------------------------------------------------------------------------------------------
  bool IoMOM6::updatesFilesInPlace(const atlas::FieldSet &x,
                                   const eckit::LocalConfiguration &fileionames) const
  {
    return !findIndexedFields(x, fileionames).empty();
  }
  // -------------------------------------------------------------------------------------------------
  void IoMOM6::print(std::ostream &os) const
  {
    os << classname() << " Io for MOM6 ocean, sea ice, and fix files";
    if (!indexDimension_.empty()) os << " (index dimension " << indexDimension_ << ")";
  }
  // -------------------------------------------------------------------------------------------------
}  // namespace ijedi
