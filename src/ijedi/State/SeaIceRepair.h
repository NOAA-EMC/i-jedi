#pragma once

#include <string>
#include <vector>

#include "atlas/field.h"
#include "eckit/mpi/Comm.h"

#include "oops/util/parameters/OptionalParameter.h"
#include "oops/util/parameters/Parameter.h"
#include "oops/util/parameters/Parameters.h"

namespace ijedi
{

  // -----------------------------------------------------------------------------------------------

  /// Parameters of the sea-ice repair ("sea ice repair" of the MOM6 geometry)
  class SeaIceRepairParameters : public oops::Parameters
  {
    OOPS_CONCRETE_PARAMETERS(SeaIceRepairParameters, Parameters)
   public:
    oops::Parameter<double> minArea{"min area",
      "categories with a smaller area fraction are emptied", 1.0e-6, this};
    oops::Parameter<std::vector<double>> categoryBounds{"category bounds",
      "thickness bounds of the categories (ncat + 1 values, m)",
      {0.0, 0.64, 1.39, 2.47, 4.57, 1000.0}, this};
    oops::Parameter<double> hiMin{"hi min",
      "minimum thickness of a category with ice (Icepack hi_min, m)", 0.01, this};
    oops::Parameter<double> iceRefSalinity{"ice reference salinity",
      "salinity of new ice (Icepack ice_ref_salinity, ppt)", 4.0, this};
    oops::Parameter<double> seaSurfaceSalinity{"sea surface salinity",
      "salinity of the freezing temperature of new ice, when the State has no "
      "sea_water_salinity (ppt)", 34.0, this};
  };

  // -----------------------------------------------------------------------------------------------

  /// Counts of what repairSeaIce changed ((node, category) pairs, or nodes for overfull)
  struct SeaIceRepairReport {
    long negative = 0;        // negative area, ice or snow volume set to 0
    long overfull = 0;        // nodes whose categories' areas summed to more than 1, scaled
    long emptied = 0;         // categories with an area below the minimum, emptied
    long noVolume = 0;        // categories with area and no ice volume: volume given
    long newTracers = 0;      // of those, categories that had no ice tracers: tracers given
    long noTracers = 0;       // categories with ice volume and no ice tracers: tracers given
    long snowNoEnthalpy = 0;  // categories with snow and no snow enthalpy: given it
    long thin = 0;            // categories thinner than hi min: volume raised to it
    long rebinned = 0;        // categories moved to the category of their thickness
    long bounded = 0;         // tracer values outside CICE's limits (snow above melting, ...)
    void allReduce(const eckit::mpi::Comm &);
    std::string str() const;
  };

  // -----------------------------------------------------------------------------------------------

  /// Makes an analysed (State + Increment) per-category sea-ice state one CICE can restart from.
  /// A port of the CICE-DA ice model's repairState, without Icepack (its constants are those of
  /// CICE6 with the mushy-layer thermodynamics, ktherm = 2). On the fields of the State:
  ///   sea_ice_category<k>_area_fraction, sea_ice_category<k>_volume and
  ///   sea_ice_snow_category<k>_volume (required for k = 1..ncat, otherwise nothing is done);
  ///   sea_ice_category<k>_surface_temperature, _enthalpy, _ice_salinity, the pond fields and
  ///   sea_ice_snow_category<k>_enthalpy (each used if present).
  /// - area, ice and snow volume >= 0, and the areas of a node scaled to sum to 1 at most
  /// - a category with an area below min area is emptied (area, volumes, ponds, enthalpies and
  ///   salinities zero, surface temperature kept)
  /// - a category with area and no ice volume gets the volume area * (middle of its thickness
  ///   range), no snow; its tracers, if it has none (every ice enthalpy above -1e6 J/m^3), are
  ///   those of the nearest category of the node with ice, or else new ice at Tf(sss) with the
  ///   reference salinity (mushy enthalpy), snow at Tf
  /// - a category with ice volume and no tracers gets tracers the same way
  /// - a category with snow and a snow enthalpy above -rhos Lfresh / 2 gets the snow enthalpy at
  ///   min(Tsfc, 0)
  /// - a category thinner than hi min gets the volume area * hi min
  /// - a category whose thickness is outside its range moves whole to the neighbouring category,
  ///   merged with it (area-weighted Tsfc and ponds, volume-weighted ice enthalpy and salinity,
  ///   snow-volume-weighted snow enthalpy), as CICE's rebin
  /// Every node is repaired (halos included). Returns the counts of this task.
  SeaIceRepairReport repairSeaIce(atlas::FieldSet &, int ncat, int nilyr, int nslyr,
                                  const SeaIceRepairParameters &);

  /// Registers repairSeaIce as the post-increment hook of ijedi::State (State += Increment), with
  /// a log of the counts summed over the tasks of comm
  void registerSeaIceRepair(const SeaIceRepairParameters &, int ncat, int nilyr, int nslyr,
                            const eckit::mpi::Comm &);

  // -----------------------------------------------------------------------------------------------

}  // namespace ijedi
