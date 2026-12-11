#include "ijedi/FieldMetadata/FieldsMetadata.h"

#include <map>
#include <string>
#include <unordered_set>
#include <utility>

#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"

// -------------------------------------------------------------------------------------------------

namespace ijedi
{

  namespace {

    using mist::fmd::Intrinsic;
    using mist::fmd::Masking;
    using mist::fmd::ValueType;
    using mist::fmd::VerticalLevels;

    // The i-jedi variables that are not in the JEDI conventions of mist, declared as the
    // conventions are (mist/utils/FieldConventions.cc). All are masked when their grid has a mask.
    const std::map<std::string, Intrinsic> & additions() {
      constexpr Intrinsic continuous3D{ValueType::Continuous, VerticalLevels::Model,
                                       Masking::ByGrid};
      constexpr Intrinsic continuous2D{ValueType::Continuous, VerticalLevels::One, Masking::ByGrid};
      constexpr Intrinsic categorical3D{ValueType::Categorical, VerticalLevels::Model,
                                        Masking::ByGrid};
      constexpr Intrinsic categorical2D{ValueType::Categorical, VerticalLevels::One,
                                        Masking::ByGrid};

      static const std::map<std::string, Intrinsic> additions{
        // Fields on several levels: the model levels, or a fixed number (see levelOverrides)
        {"aerosol_ice_number_concentration", continuous3D},
        {"aerosol_water_number_concentration", continuous3D},
        {"brightness_temperature", continuous3D},
        {"brightness_temperature_assuming_clear_sky", continuous3D},
        {"cloud_droplet_number_concentration", continuous3D},
        {"convective_cloud_area_fraction", continuous3D},
        {"eastward_sea_water_velocity", continuous3D},
        {"ech4", continuous3D},
        {"fraction_of_convective_cloud_that_is_ice", continuous3D},
        {"fraction_of_large_scale_cloud_that_is_ice", continuous3D},
        {"initial_mass_fraction_of_convective_cloud_condensate", continuous3D},
        {"initial_mass_fraction_of_large_scale_cloud_condensate", continuous3D},
        {"integrated_layer_ozone_in_air", continuous3D},
        {"latent_heat_vaporization", continuous3D},
        {"layer_thickness", continuous3D},
        {"mass_fraction_of_convective_cloud_ice_water", continuous3D},
        {"mass_fraction_of_convective_cloud_liquid_water", continuous3D},
        {"mass_fraction_of_large_scale_cloud_ice_water", continuous3D},
        {"mass_fraction_of_large_scale_cloud_liquid_water", continuous3D},
        {"mass_fraction_of_so2_in_air", continuous3D},
        {"northward_sea_water_velocity", continuous3D},
        {"odd_oxygen_mixing_ratio", continuous3D},
        {"pm25ac", continuous3D},
        {"pm25at", continuous3D},
        {"pm25co", continuous3D},
        {"sea_water_absolute_salinity", continuous3D},
        {"sea_water_conservative_temperature", continuous3D},
        {"sea_water_practical_salinity", continuous3D},
        {"sgs_tke", continuous3D},
        {"smois", continuous3D},
        {"soilMoistureVolumetric", continuous3D},
        {"stc", continuous3D},
        {"transmittances_of_atmosphere_layer", continuous3D},
        {"tslb", continuous3D},
        {"volume_mixing_ratio_of_co", continuous3D},
        {"volume_mixing_ratio_of_hcho", continuous3D},
        {"volume_mixing_ratio_of_no", continuous3D},
        {"volume_mixing_ratio_of_no2", continuous3D},
        {"volume_mixing_ratio_of_o3", continuous3D},
        {"volume_mixing_ratio_of_oh", continuous3D},
        {"weightingfunction_of_atmosphere_layer", continuous3D},

        // Fields on one level
        {"barotropic_eastward_sea_water_velocity", continuous2D},
        {"barotropic_northward_sea_water_velocity", continuous2D},
        {"bulk_ice_salinity", continuous2D},
        {"emissions_of_co_due_to_anthropogenic", continuous2D},
        {"emissions_of_co_due_to_anthropogenic_agriculture", continuous2D},
        {"emissions_of_co_due_to_anthropogenic_energy", continuous2D},
        {"emissions_of_co_due_to_anthropogenic_industry", continuous2D},
        {"emissions_of_co_due_to_anthropogenic_rco", continuous2D},
        {"emissions_of_co_due_to_anthropogenic_shipping", continuous2D},
        {"emissions_of_co_due_to_anthropogenic_solvents", continuous2D},
        {"emissions_of_co_due_to_anthropogenic_transportation", continuous2D},
        {"emissions_of_co_due_to_anthropogenic_waste", continuous2D},
        {"emissions_of_hcho_due_to_anthropogenic", continuous2D},
        {"emissions_of_hcho_due_to_anthropogenic_agriculture", continuous2D},
        {"emissions_of_hcho_due_to_anthropogenic_energy", continuous2D},
        {"emissions_of_hcho_due_to_anthropogenic_industry", continuous2D},
        {"emissions_of_hcho_due_to_anthropogenic_rco", continuous2D},
        {"emissions_of_hcho_due_to_anthropogenic_shipping", continuous2D},
        {"emissions_of_hcho_due_to_anthropogenic_solvents", continuous2D},
        {"emissions_of_hcho_due_to_anthropogenic_transportation", continuous2D},
        {"emissions_of_hcho_due_to_anthropogenic_waste", continuous2D},
        {"emissions_of_no_due_to_anthropogenic", continuous2D},
        {"emissions_of_no_due_to_anthropogenic_agriculture", continuous2D},
        {"emissions_of_no_due_to_anthropogenic_energy", continuous2D},
        {"emissions_of_no_due_to_anthropogenic_industry", continuous2D},
        {"emissions_of_no_due_to_anthropogenic_rco", continuous2D},
        {"emissions_of_no_due_to_anthropogenic_shipping", continuous2D},
        {"emissions_of_no_due_to_anthropogenic_solvents", continuous2D},
        {"emissions_of_no_due_to_anthropogenic_transportation", continuous2D},
        {"emissions_of_no_due_to_anthropogenic_waste", continuous2D},
        {"filtered_orography", continuous2D},
        {"fraction_of_ice", continuous2D},
        {"fraction_of_lake", continuous2D},
        {"fraction_of_land", continuous2D},
        {"fraction_of_landice", continuous2D},
        {"fraction_of_ocean", continuous2D},
        {"isotropic_variance_of_filtered_topography", continuous2D},
        {"KCBL_before_moist", continuous2D},
        {"latitude", continuous2D},
        {"longitude", continuous2D},
        {"lower_index_where_Kh_greater_than_2", continuous2D},
        {"mass_content_of_cloud_ice_in_atmosphere_column", continuous2D},
        {"mass_content_of_cloud_liquid_water_in_atmosphere_column", continuous2D},
        {"mass_content_of_graupel_in_atmosphere_column", continuous2D},
        {"mass_content_of_hail_in_atmosphere_column", continuous2D},
        {"mass_content_of_rain_in_atmosphere_column", continuous2D},
        {"mass_content_of_snow_in_atmosphere_column", continuous2D},
        {"mesoscale_representation_error", continuous2D},
        {"mom6_mld", continuous2D},
        {"observable_domain_mask", continuous2D},
        {"optical_thickness_of_atmosphere_layer", continuous2D},
        {"planetary_boundary_layer_height", continuous2D},
        {"pressure_level_at_peak_of_weightingfunction", continuous2D},
        {"raw_orography", continuous2D},
        {"rossby_radius", continuous2D},
        {"sea_floor_depth_below_sea_surface", continuous2D},
        {"sea_ice_area_fraction", continuous2D},
        {"sea_ice_category_area_fraction", continuous2D},
        {"sea_ice_category_thickness", continuous2D},
        {"sea_ice_snow_thickness", continuous2D},
        {"sea_ice_thickness", continuous2D},
        {"sheleg", continuous2D},
        {"snow_ice_surface_temperature", continuous2D},
        {"snowDensity", continuous2D},
        {"soilm", continuous2D},
        {"soilt", continuous2D},
        {"surface_buoyancy_scale", continuous2D},
        {"surface_eastward_sea_water_velocity", continuous2D},
        {"surface_emissivity", continuous2D},
        {"surface_exchange_coefficient_for_heat", continuous2D},
        {"surface_exchange_coefficient_for_moisture", continuous2D},
        {"surface_exchange_coefficient_for_momentum", continuous2D},
        {"surface_northward_sea_water_velocity", continuous2D},
        {"surface_roughness_length", continuous2D},
        {"surface_temp_before_moist", continuous2D},
        {"surface_velocity_scale", continuous2D},
        {"toa_outgoing_radiance_per_unit_wavenumber", continuous2D},
        {"totalSnowDepth", continuous2D},
        {"totalSnowDepth_background_error", continuous2D},
        {"totalSnowDepthMeters", continuous2D},
        {"upper_index_where_Kh_greater_than_2", continuous2D},
        {"vfrac", continuous2D},
        {"zorl", continuous2D},

        // Categorical fields
        {"landmask", categorical2D},
        {"landmask3d", categorical3D},
        {"slmsk", categorical2D},
        {"stype", categorical2D},
        {"vtype", categorical2D},
      };
      return additions;
    }

    // Fields in the JEDI conventions that are on the N+1 interfaces of the N model levels
    const char * const interfaceLevels[] = {
      "air_pressure_levels",
      "geometric_height_of_layer_interfaces",
      "geopotential_height_levels",
      "geopotential_levels",
      "height_above_mean_sea_level_levels",
      "hydrostatic_exner_levels",
      "hydrostatic_pressure_levels",
      "ln_air_pressure_at_interface",
    };

    // Fields on a fixed number of soil levels
    const std::pair<const char *, size_t> soilLevels[] = {
      {"smois", 9},
      {"soilMoistureVolumetric", 4},
      {"stc", 4},
      {"tslb", 9},
    };

    // CICE per-category sea-ice fields (CICE restarts, io "cice"). The level dimension is a
    // physical vertical level, so the category is part of the name and the levels are the
    // thermodynamic layers of ice or snow. With k = 1..number of categories:
    //
    //   sea_ice_category<k>_area_fraction           1 level            (CICE aicen)
    //   sea_ice_category<k>_volume                  1 level            (vicen)
    //   sea_ice_snow_category<k>_volume             1 level            (vsnon)
    //   sea_ice_category<k>_surface_temperature     1 level            (Tsfcn)
    //   sea_ice_category<k>_pond_area_fraction      1 level            (apnd)
    //   sea_ice_category<k>_pond_depth              1 level            (hpnd)
    //   sea_ice_category<k>_pond_lid_thickness      1 level            (ipnd)
    //   sea_ice_category<k>_enthalpy                sea ice layers     (qice001, qice002, ...)
    //   sea_ice_category<k>_ice_salinity            sea ice layers     (sice001, sice002, ...)
    //   sea_ice_snow_category<k>_enthalpy           snow layers        (qsno001, ...)
    //
    // The layers are top-down, as the MOM6 levels (levels_are_top_down): level 1 is CICE layer 1
    // (qice001, ...), the top layer of the ice (snow) and the last level is the bottom layer, as
    // in Icepack (icepack_therm_mushy/bl99: k = 1 top ice layer, k = nilyr bottom ice layer, snow
    // layers numbered from the top).
    //
    // The numbers of categories and layers are set by the geometry ("sea ice categories",
    // "sea ice layers", "snow layers", see the MOM6 geometry).
    const char * const seaIceSingleLevel[] = {
      "_area_fraction", "_volume", "_surface_temperature", "_pond_area_fraction", "_pond_depth",
      "_pond_lid_thickness",
    };
    const char * const seaIceLayers[] = {"_enthalpy", "_ice_salinity"};

    std::string seaIceCategory(const int k) { return "sea_ice_category" + std::to_string(k); }
    std::string snowCategory(const int k) { return "sea_ice_snow_category" + std::to_string(k); }

  }  // namespace

  // -----------------------------------------------------------------------------------------------

  mist::fmd::Table fieldMetadataTable()
  {
    const Intrinsic continuousModel{ValueType::Continuous, VerticalLevels::Model, Masking::ByGrid};
    const Intrinsic continuousOne{ValueType::Continuous, VerticalLevels::One, Masking::ByGrid};

    mist::fmd::Table table = mist::fmd::Table::fromConventions();
    for (const auto & [name, intrinsic] : additions()) table.add(name, intrinsic);

    // The table is registered before any geometry is built, so it has the sea-ice variables of
    // every category a geometry may have
    for (int k = 1; k <= maxSeaIceCategories; ++k) {
      for (const char * suffix : seaIceSingleLevel) {
        table.add(seaIceCategory(k) + suffix, continuousOne);
      }
      table.add(snowCategory(k) + "_volume", continuousOne);
      for (const char * suffix : seaIceLayers) {
        table.add(seaIceCategory(k) + suffix, continuousModel);
      }
      table.add(snowCategory(k) + "_enthalpy", continuousModel);
    }
    return table;
  }

  // -----------------------------------------------------------------------------------------------

  std::unordered_map<std::string, size_t> levelOverrides(const int nLevels,
                                                         const eckit::Configuration & modelData)
  {
    std::unordered_map<std::string, size_t> levels;
    for (const char * name : interfaceLevels) levels[name] = nLevels + 1;
    for (const auto & [name, soil] : soilLevels) levels[name] = soil;

    if (modelData.has("sea ice categories")) {
      const int nCategories = modelData.getInt("sea ice categories");
      if (nCategories > maxSeaIceCategories) {
        throw eckit::UserError("ijedi: the geometry has " + std::to_string(nCategories) +
                               " sea ice categories, more than the field metadata has variables "
                               "for (maxSeaIceCategories)", Here());
      }
      const size_t iceLayers = modelData.getInt("sea ice layers");
      const size_t snowLayers = modelData.getInt("snow layers");
      for (int k = 1; k <= nCategories; ++k) {
        for (const char * suffix : seaIceLayers) levels[seaIceCategory(k) + suffix] = iceLayers;
        levels[snowCategory(k) + "_enthalpy"] = snowLayers;
      }
    }
    return levels;
  }

  // -----------------------------------------------------------------------------------------------

  bool isSeaIceLayerVariable(const std::string & name)
  {
    for (int k = 1; k <= maxSeaIceCategories; ++k) {
      for (const char * suffix : seaIceLayers) {
        if (name == seaIceCategory(k) + suffix) return true;
      }
      if (name == snowCategory(k) + "_enthalpy") return true;
    }
    return false;
  }

  // -----------------------------------------------------------------------------------------------

  bool isTracer(const std::string & name) {
    static const std::unordered_set<std::string> tracers = {
      "aerosol_ice_number_concentration",
      "aerosol_water_number_concentration",
      "bulk_ice_salinity",
      "cloud_area_fraction_in_atmosphere_layer",
      "cloud_droplet_number_concentration",
      "cloud_ice_number_concentration",
      "cloud_liquid_ice",
      "cloud_liquid_water",
      "convective_cloud_area_fraction",
      "ech4",
      "emissions_of_co_due_to_anthropogenic",
      "emissions_of_co_due_to_anthropogenic_agriculture",
      "emissions_of_co_due_to_anthropogenic_energy",
      "emissions_of_co_due_to_anthropogenic_industry",
      "emissions_of_co_due_to_anthropogenic_rco",
      "emissions_of_co_due_to_anthropogenic_shipping",
      "emissions_of_co_due_to_anthropogenic_solvents",
      "emissions_of_co_due_to_anthropogenic_transportation",
      "emissions_of_co_due_to_anthropogenic_waste",
      "emissions_of_hcho_due_to_anthropogenic",
      "emissions_of_hcho_due_to_anthropogenic_agriculture",
      "emissions_of_hcho_due_to_anthropogenic_energy",
      "emissions_of_hcho_due_to_anthropogenic_industry",
      "emissions_of_hcho_due_to_anthropogenic_rco",
      "emissions_of_hcho_due_to_anthropogenic_shipping",
      "emissions_of_hcho_due_to_anthropogenic_solvents",
      "emissions_of_hcho_due_to_anthropogenic_transportation",
      "emissions_of_hcho_due_to_anthropogenic_waste",
      "emissions_of_no_due_to_anthropogenic",
      "emissions_of_no_due_to_anthropogenic_agriculture",
      "emissions_of_no_due_to_anthropogenic_energy",
      "emissions_of_no_due_to_anthropogenic_industry",
      "emissions_of_no_due_to_anthropogenic_rco",
      "emissions_of_no_due_to_anthropogenic_shipping",
      "emissions_of_no_due_to_anthropogenic_solvents",
      "emissions_of_no_due_to_anthropogenic_transportation",
      "emissions_of_no_due_to_anthropogenic_waste",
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
      "mom6_mld",
      "odd_oxygen_mixing_ratio",
      "ozone_mass_mixing_ratio",
      "pm25ac",
      "pm25at",
      "pm25co",
      "rain_number_concentration",
      "rain_water",
      "relative_humidity",
      "saturation_water_vapor_mixing_ratio_wrt_moist_air",
      "sea_ice_area_fraction",
      "sea_ice_snow_thickness",
      "sea_ice_thickness",
      "sea_surface_height_above_geoid",
      "sea_surface_salinity",
      "sea_water_absolute_salinity",
      "sea_water_cell_thickness",
      "sea_water_conservative_temperature",
      "sea_water_potential_temperature",
      "sea_water_practical_salinity",
      "sea_water_salinity",
      "seaice_fraction",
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
      "water_vapor_mixing_ratio_wrt_moist_air_at_2m",
    };
    return tracers.count(name) > 0;
  }

  // -----------------------------------------------------------------------------------------------

}  // namespace ijedi

// -------------------------------------------------------------------------------------------------
