#include "ijedi/State/SeaIceRepair.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "eckit/exception/Exceptions.h"
#include "oops/util/Logger.h"

#include "ijedi/State/State.h"

namespace ijedi
{

  namespace
  {
    // CICE6 / Icepack constants (icepack_parameters.F90) and the mushy-layer liquidus
    // (icepack_mushy_physics.F90)
    constexpr double rhoi = 917.0;
    constexpr double rhos = 330.0;
    constexpr double rhow = 1026.0;
    constexpr double cpIce = 2106.0;
    constexpr double cpOcn = 4218.0;
    constexpr double lfresh = 3.34e5;
    constexpr double az1 = -18.48, bz1 = 0.0, az2 = -10.3085, bz2 = 62.4;
    constexpr double tb = -7.6362968855167352;
    // below these, an enthalpy is that of real ice / snow
    constexpr double qMinIce = -1.0e6;
    constexpr double qMinSnow = -0.5 * rhos * lfresh;

    // Freezing temperature of sea water, tfrz_option = 'mushy' (icepack_therm_shared.F90)
    double freezingTemperature(const double sss) {
      return sss / (-18.48 + (18.48 / 1000.0) * sss);
    }

    // Brine salinity of the liquidus at temperature t (icepack_mushy_physics.F90)
    double liquidusBrineSalinity(const double t) {
      if (t > 0.0) return 0.0;
      if (t > tb) return (t + bz1 / az1) / (t / 1000.0 + (1.0 + bz1 / 1000.0) / az1);
      return (t + bz2 / az2) / (t / 1000.0 + (1.0 + bz2 / 1000.0) / az2);
    }

    // Mushy-layer enthalpy q(T, S) (icepack_mushy_physics.F90, enthalpy_mush)
    double mushyEnthalpy(const double t, const double s) {
      const double sbr = liquidusBrineSalinity(t);
      const double phi = s / std::max(sbr, s);
      return phi * (cpOcn * rhow - cpIce * rhoi) * t + rhoi * cpIce * t
             - (1.0 - phi) * rhoi * lfresh;
    }

    // Snow enthalpy at temperature t
    double snowEnthalpy(const double t) {
      return -rhos * (lfresh - cpIce * std::min(t, 0.0));
    }

    // Snow temperature of enthalpy q (icepack_therm_vertical.F90, init_vertical_profile)
    double snowTemperature(const double q) {
      return (lfresh + q / rhos) / cpIce;
    }

    // Liquidus temperature of brine salinity s (icepack_mushy_physics.F90,
    // liquidus_temperature_mush)
    double liquidusTemperature(const double s) {
      static const double sbLiq = liquidusBrineSalinity(tb);
      if (s <= sbLiq) return s / (az1 * (1.0 - s / 1000.0)) - bz1 / az1;
      return s / (az2 * (1.0 - s / 1000.0)) - bz2 / az2;
    }

    // CICE's limits on the temperatures it starts its thermodynamics from (icepack Tmin, Tsmelt)
    constexpr double tMin = -100.0;
    constexpr double tsMelt = 0.0;

    typedef atlas::array::ArrayView<double, 2> View;

    // The view of field name, or none (a null pointer) when the FieldSet has no such field
    std::vector<View> views(atlas::FieldSet & fs, const std::vector<std::string> & names,
                            bool & all) {
      std::vector<View> out;
      all = true;
      for (const auto & name : names) {
        if (!fs.has(name)) {
          all = false;
          return {};
        }
        out.push_back(atlas::array::make_view<double, 2>(fs.field(name)));
      }
      return out;
    }

    std::vector<std::string> names(const std::string & prefix, const std::string & suffix,
                                   const int ncat) {
      std::vector<std::string> out;
      for (int k = 1; k <= ncat; ++k) out.push_back(prefix + std::to_string(k) + suffix);
      return out;
    }
  }  // namespace

  // -----------------------------------------------------------------------------------------------

  void SeaIceRepairReport::allReduce(const eckit::mpi::Comm & comm) {
    for (long * v : {&negative, &overfull, &emptied, &noVolume, &newTracers, &noTracers,
                     &snowNoEnthalpy, &thin, &rebinned, &bounded}) {
      comm.allReduceInPlace(*v, eckit::mpi::sum());
    }
  }

  // -----------------------------------------------------------------------------------------------

  std::string SeaIceRepairReport::str() const {
    std::ostringstream os;
    os << negative << " negative values set to 0, " << overfull << " cells with total area > 1 "
       << "scaled, " << emptied << " categories emptied, " << noVolume
       << " categories with area and no volume given volume (" << newTracers
       << " of them given tracers), " << noTracers
       << " categories with ice and no tracers given tracers, " << snowNoEnthalpy
       << " categories with snow and no snow enthalpy given it, " << thin
       << " categories raised to the minimum thickness, " << rebinned
       << " categories moved to the category of their thickness, " << bounded
       << " tracer values brought inside CICE's limits";
    return os.str();
  }

  // -----------------------------------------------------------------------------------------------

  SeaIceRepairReport repairSeaIce(atlas::FieldSet & fs, const int ncat, const int nilyr,
                                  const int nslyr, const SeaIceRepairParameters & params) {
    SeaIceRepairReport r;
    bool hasA, hasV, hasVs;
    std::vector<View> a = views(fs, names("sea_ice_category", "_area_fraction", ncat), hasA);
    std::vector<View> v = views(fs, names("sea_ice_category", "_volume", ncat), hasV);
    std::vector<View> vs = views(fs, names("sea_ice_snow_category", "_volume", ncat), hasVs);
    if (!hasA || !hasV || !hasVs) return r;   // not a per-category sea-ice state

    bool hasTsfc, hasQi, hasSi, hasQs;
    std::vector<View> tsfc = views(fs, names("sea_ice_category", "_surface_temperature", ncat),
                                   hasTsfc);
    std::vector<View> qi = views(fs, names("sea_ice_category", "_enthalpy", ncat), hasQi);
    std::vector<View> si = views(fs, names("sea_ice_category", "_ice_salinity", ncat), hasSi);
    std::vector<View> qs = views(fs, names("sea_ice_snow_category", "_enthalpy", ncat), hasQs);
    // area tracers zeroed with an emptied category and area-weighted when categories merge
    std::vector<std::vector<View>> areaTracers;
    for (const char * suffix : {"_pond_area_fraction", "_pond_depth", "_pond_lid_thickness"}) {
      bool has;
      std::vector<View> t = views(fs, names("sea_ice_category", suffix, ncat), has);
      if (has) areaTracers.push_back(t);
    }
    if (hasQi) ASSERT(qi[0].shape(1) == nilyr);
    if (hasSi) ASSERT(si[0].shape(1) == nilyr);
    if (hasQs) ASSERT(qs[0].shape(1) == nslyr);
    const bool hasSss = fs.has("sea_water_salinity");
    std::vector<View> sssView;
    if (hasSss) sssView.push_back(atlas::array::make_view<double, 2>(fs.field("sea_water_salinity")));

    const std::vector<double> & bounds = params.categoryBounds.value();
    if (static_cast<int>(bounds.size()) != ncat + 1) {
      throw eckit::UserError("sea ice repair: category bounds needs " + std::to_string(ncat + 1)
                             + " values", Here());
    }
    std::vector<double> hmid(ncat);
    for (int k = 0; k < ncat; ++k) {
      const double top = k + 1 < ncat ? bounds[k + 1] : bounds[k] + 1.0;
      hmid[k] = 0.5 * (bounds[k] + top);
    }
    const double minArea = params.minArea.value();
    const double himin = params.hiMin.value();
    const double sref = params.iceRefSalinity.value();

    const atlas::idx_t nnodes = a[0].shape(0);
    for (atlas::idx_t n = 0; n < nnodes; ++n) {
      const double sss = hasSss ? sssView[0](n, 0) : params.seaSurfaceSalinity.value();
      const double tf = freezingTemperature(std::max(sss, 0.0));
      const double qnew = mushyEnthalpy(tf, sref);

      auto hasTracers = [&](const int k) {
        if (!hasQi) return true;   // no enthalpy in the State: nothing to give
        for (int l = 0; l < nilyr; ++l) if (qi[k](n, l) < qMinIce) return true;
        return false;
      };
      auto empty = [&](const int k) {
        a[k](n, 0) = v[k](n, 0) = vs[k](n, 0) = 0.0;
        for (auto & t : areaTracers) t[k](n, 0) = 0.0;
        for (int l = 0; hasQi && l < nilyr; ++l) qi[k](n, l) = 0.0;
        for (int l = 0; hasSi && l < nilyr; ++l) si[k](n, l) = 0.0;
        for (int l = 0; hasQs && l < nslyr; ++l) qs[k](n, l) = 0.0;
      };

      double total = 0.0;
      for (int k = 0; k < ncat; ++k) {
        for (double * x : {&a[k](n, 0), &v[k](n, 0), &vs[k](n, 0)}) {
          if (*x < 0.0) {
            *x = 0.0;
            ++r.negative;
          }
        }
        total += a[k](n, 0);
      }
      if (total > 1.0 + 1.0e-12) {
        ++r.overfull;
        for (int k = 0; k < ncat; ++k) a[k](n, 0) /= total;
      }

      for (int k = 0; k < ncat; ++k) {
        if (a[k](n, 0) < minArea) {
          if (a[k](n, 0) > 0.0 || v[k](n, 0) > 0.0 || vs[k](n, 0) > 0.0) ++r.emptied;
          empty(k);
          continue;
        }
        if (v[k](n, 0) > 0.0) {
          if (v[k](n, 0) < a[k](n, 0) * himin) {
            v[k](n, 0) = a[k](n, 0) * himin;
            ++r.thin;
          }
          if (hasTracers(k)) continue;
          ++r.noTracers;
        } else {
          ++r.noVolume;
          v[k](n, 0) = a[k](n, 0) * hmid[k];
          vs[k](n, 0) = 0.0;
          if (hasTracers(k)) continue;
          ++r.newTracers;
        }
        // the nearest category with ice and tracers
        int src = -1;
        for (int dk = 1; dk < ncat && src < 0; ++dk) {
          for (int kk : {k - dk, k + dk}) {
            if (src < 0 && kk >= 0 && kk < ncat && v[kk](n, 0) > 0.0 && hasTracers(kk)) {
              src = kk;
            }
          }
        }
        if (src >= 0) {
          if (hasTsfc) tsfc[k](n, 0) = tsfc[src](n, 0);
          for (int l = 0; l < nilyr; ++l) {
            qi[k](n, l) = qi[src](n, l);
            if (hasSi) si[k](n, l) = si[src](n, l);
          }
          for (int l = 0; hasQs && l < nslyr; ++l) qs[k](n, l) = qs[src](n, l);
        } else {
          if (hasTsfc) tsfc[k](n, 0) = tf;
          for (int l = 0; l < nilyr; ++l) {
            qi[k](n, l) = qnew;
            if (hasSi) si[k](n, l) = sref;
          }
          for (int l = 0; hasQs && l < nslyr; ++l) qs[k](n, l) = snowEnthalpy(tf);
        }
      }

      // snow without snow enthalpy: snow at min(Tsfc, 0) (CICE aborts on snow above melting)
      if (hasQs) {
        for (int k = 0; k < ncat; ++k) {
          if (a[k](n, 0) <= 0.0 || vs[k](n, 0) <= 0.0) continue;
          bool cold = false;
          for (int l = 0; l < nslyr; ++l) cold = cold || qs[k](n, l) < qMinSnow;
          if (cold) continue;
          ++r.snowNoEnthalpy;
          const double t = hasTsfc ? tsfc[k](n, 0) : tf;
          for (int l = 0; l < nslyr; ++l) qs[k](n, l) = snowEnthalpy(t);
        }
      }

      // categories whose thickness left their range move whole to the category of their
      // thickness, merged with what is there (as CICE's rebin)
      auto mix = [](double x1, double w1, double x2, double w2) {
        return w1 + w2 > 0.0 ? (x1 * w1 + x2 * w2) / (w1 + w2) : 0.0;
      };
      for (int pass = 0; pass < ncat; ++pass) {
        bool moved = false;
        for (int k = 0; k < ncat; ++k) {
          if (a[k](n, 0) <= 0.0) continue;
          const double h = v[k](n, 0) / a[k](n, 0);
          int to = k;
          if (k + 1 < ncat && h > bounds[k + 1]) to = k + 1;
          if (k > 0 && h < bounds[k]) to = k - 1;
          if (to == k) continue;
          moved = true;
          ++r.rebinned;
          const double a1 = a[k](n, 0), a2 = a[to](n, 0), v1 = v[k](n, 0), v2 = v[to](n, 0);
          const double s1 = vs[k](n, 0), s2 = vs[to](n, 0);
          if (hasTsfc) tsfc[to](n, 0) = mix(tsfc[k](n, 0), a1, tsfc[to](n, 0), a2);
          for (auto & t : areaTracers) t[to](n, 0) = mix(t[k](n, 0), a1, t[to](n, 0), a2);
          for (int l = 0; hasQi && l < nilyr; ++l)
            qi[to](n, l) = mix(qi[k](n, l), v1, qi[to](n, l), v2);
          for (int l = 0; hasSi && l < nilyr; ++l)
            si[to](n, l) = mix(si[k](n, l), v1, si[to](n, l), v2);
          for (int l = 0; hasQs && l < nslyr; ++l) {
            qs[to](n, l) = s1 + s2 > 0.0 ? mix(qs[k](n, l), s1, qs[to](n, l), s2)
                                         : qs[k](n, l);
          }
          a[to](n, 0) = a1 + a2;
          v[to](n, 0) = v1 + v2;
          vs[to](n, 0) = s1 + s2;
          empty(k);
        }
        if (!moved) break;
      }

      // tracers inside the range CICE starts its thermodynamics from (init_vertical_profile
      // aborts on snow above melting or snow and ice below Tmin; warm mushy ice is reset to
      // just below melting, as done here)
      auto bound = [&r](double & x, const double lo, const double hi) {
        if (x < lo) {
          x = lo;
          ++r.bounded;
        } else if (x > hi) {
          x = hi;
          ++r.bounded;
        }
      };
      for (int k = 0; k < ncat; ++k) {
        if (a[k](n, 0) <= 0.0) continue;
        if (hasTsfc) bound(tsfc[k](n, 0), tMin, tsMelt);
        if (v[k](n, 0) > 0.0) {
          for (int l = 0; l < nilyr; ++l) {
            double sal = sref;
            if (hasSi) {
              bound(si[k](n, l), 0.0, 1.0e3);
              sal = si[k](n, l);
            }
            if (hasQi) {
              bound(qi[k](n, l), mushyEnthalpy(tMin, sal),
                    cpOcn * rhow * liquidusTemperature(sal) - 1.0);
            }
          }
        }
        if (hasQs && vs[k](n, 0) > 0.0) {
          for (int l = 0; l < nslyr; ++l) {
            const double t = snowTemperature(qs[k](n, l));
            if (t > tsMelt || t < tMin) {
              qs[k](n, l) = snowEnthalpy(std::max(std::min(t, tsMelt), tMin));
              ++r.bounded;
            }
          }
        }
      }
    }

    for (atlas::idx_t i = 0; i < fs.size(); ++i) fs[i].set_dirty();
    return r;
  }

  // -----------------------------------------------------------------------------------------------

  void registerSeaIceRepair(const SeaIceRepairParameters & params, const int ncat,
                            const int nilyr, const int nslyr, const eckit::mpi::Comm & comm) {
    const SeaIceRepairParameters p(params);
    const eckit::mpi::Comm * c = &comm;
    oops::Log::info() << "ijedi: State += Increment repairs the per-category sea ice ("
                      << ncat << " categories, " << nilyr << " ice layers, " << nslyr
                      << " snow layers): " << p.toConfiguration() << std::endl;
    State::setPostIncrementHook([p, ncat, nilyr, nslyr, c](State & x) {
      SeaIceRepairReport r = repairSeaIce(x.fieldSet(), ncat, nilyr, nslyr, p);
      r.allReduce(*c);
      oops::Log::info() << "ijedi sea ice repair: " << r.str() << std::endl;
    });
  }

  // -----------------------------------------------------------------------------------------------

}  // namespace ijedi
