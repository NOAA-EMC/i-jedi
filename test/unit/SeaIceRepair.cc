/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <cmath>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"
#include "eckit/config/LocalConfiguration.h"
#include "eckit/testing/Test.h"

#include "ijedi/State/SeaIceRepair.h"

namespace {

constexpr int ncat = 5, nilyr = 7, nslyr = 1, nnodes = 9;
constexpr double qIce = -3.0e8;   // enthalpy of cold sea ice (J m-3)

atlas::Field makeField(const std::string & name, const int levels) {
  atlas::Field f(name, atlas::array::make_datatype<double>(),
                 atlas::array::make_shape(nnodes, levels));
  atlas::array::make_view<double, 2>(f).assign(0.0);
  return f;
}

std::string cat(const std::string & prefix, const int k, const std::string & suffix) {
  return prefix + std::to_string(k) + suffix;
}

atlas::FieldSet makeState() {
  atlas::FieldSet fs;
  for (int k = 1; k <= ncat; ++k) {
    for (const char * s : {"_area_fraction", "_volume", "_surface_temperature",
                           "_pond_area_fraction", "_pond_depth", "_pond_lid_thickness"}) {
      fs.add(makeField(cat("sea_ice_category", k, s), 1));
    }
    fs.add(makeField(cat("sea_ice_snow_category", k, "_volume"), 1));
    fs.add(makeField(cat("sea_ice_category", k, "_enthalpy"), nilyr));
    fs.add(makeField(cat("sea_ice_category", k, "_ice_salinity"), nilyr));
    fs.add(makeField(cat("sea_ice_snow_category", k, "_enthalpy"), nslyr));
  }
  return fs;
}

// Category k (1-based) of node n: area, ice volume, snow volume and, with ice, cold tracers
void setCategory(atlas::FieldSet & fs, const int n, const int k, const double a, const double v,
                 const double vs = 0.0, const bool tracers = true) {
  atlas::array::make_view<double, 2>(fs[cat("sea_ice_category", k, "_area_fraction")])(n, 0) = a;
  atlas::array::make_view<double, 2>(fs[cat("sea_ice_category", k, "_volume")])(n, 0) = v;
  atlas::array::make_view<double, 2>(fs[cat("sea_ice_snow_category", k, "_volume")])(n, 0) = vs;
  atlas::array::make_view<double, 2>(fs[cat("sea_ice_category", k, "_surface_temperature")])(n, 0)
    = -10.0;
  if (!tracers) return;
  auto qi = atlas::array::make_view<double, 2>(fs[cat("sea_ice_category", k, "_enthalpy")]);
  auto si = atlas::array::make_view<double, 2>(fs[cat("sea_ice_category", k, "_ice_salinity")]);
  for (int l = 0; l < nilyr; ++l) {
    qi(n, l) = qIce + 1.0e6 * k;   // distinct per category
    si(n, l) = 5.0;
  }
}

double get(const atlas::FieldSet & fs, const std::string & name, const int n, const int l = 0) {
  return atlas::array::make_view<const double, 2>(fs[name])(n, l);
}

bool close(const double a, const double b, const double tol = 1.0e-10) {
  return std::abs(a - b) <= tol * std::max(1.0, std::abs(b));
}

CASE("repairSeaIce/cases") {
  atlas::FieldSet fs = makeState();
  // 0: a negative area
  setCategory(fs, 0, 1, -0.1, 0.0, 0.0, false);
  // 1: total area 1.2, every thickness in its range before and after the scaling
  setCategory(fs, 1, 1, 0.5, 0.15);
  setCategory(fs, 1, 2, 0.4, 0.4);
  setCategory(fs, 1, 3, 0.3, 0.6);
  // 2: area and no volume nor tracers, no other ice: new ice
  setCategory(fs, 2, 1, 0.3, 0.0, 0.0, false);
  // 3: thinner than hi min
  setCategory(fs, 3, 1, 0.5, 0.001);
  // 4: category 1 thicker than its range (1 m): merged into category 2
  setCategory(fs, 4, 1, 0.2, 0.2);
  setCategory(fs, 4, 2, 0.1, 0.1);
  // 5: area below the minimum: emptied
  setCategory(fs, 5, 3, 1.0e-8, 1.0e-8);
  // 6: snow without snow enthalpy
  setCategory(fs, 6, 1, 0.5, 0.25, 0.05);
  // 7: area and no volume, ice in category 3: volume of the middle of category 2, tracers of 3
  setCategory(fs, 7, 2, 0.2, 0.0, 0.0, false);
  setCategory(fs, 7, 3, 0.3, 0.6);
  // 8: snow above melting, a surface above melting, ice warmer than its liquidus
  setCategory(fs, 8, 2, 0.5, 0.5, 0.1);
  atlas::array::make_view<double, 2>(fs["sea_ice_snow_category2_enthalpy"])(8, 0)
    = -330.0 * 3.34e5 + 1.0e4;
  atlas::array::make_view<double, 2>(fs["sea_ice_category2_surface_temperature"])(8, 0) = 0.5;
  atlas::array::make_view<double, 2>(fs["sea_ice_category2_enthalpy"])(8, 0) = 0.0;

  ijedi::SeaIceRepairParameters params;
  params.validateAndDeserialize(eckit::LocalConfiguration());
  const ijedi::SeaIceRepairReport r = ijedi::repairSeaIce(fs, ncat, nilyr, nslyr, params);

  EXPECT(r.negative == 1);
  EXPECT(r.overfull == 1);
  EXPECT(r.emptied == 1);
  EXPECT(r.noVolume == 2);
  EXPECT(r.newTracers == 2);
  EXPECT(r.thin == 1);
  EXPECT(r.rebinned == 1);
  EXPECT(r.snowNoEnthalpy == 1);
  EXPECT(r.bounded == 3);

  // 0
  EXPECT(get(fs, "sea_ice_category1_area_fraction", 0) == 0.0);
  // 1: the areas sum to 1
  double total = 0.0;
  for (int k = 1; k <= ncat; ++k) total += get(fs, cat("sea_ice_category", k, "_area_fraction"), 1);
  EXPECT(close(total, 1.0));
  EXPECT(close(get(fs, "sea_ice_category1_area_fraction", 1), 0.5 / 1.2));
  // 2: new ice of 0.32 m, salinity 4, at the freezing point of 34 ppt sea water (mushy)
  const double tf = 34.0 / (-18.48 + 18.48e-3 * 34.0);
  EXPECT(close(get(fs, "sea_ice_category1_volume", 2), 0.3 * 0.32));
  EXPECT(close(get(fs, "sea_ice_category1_ice_salinity", 2, 3), 4.0));
  EXPECT(close(get(fs, "sea_ice_category1_surface_temperature", 2), tf));
  EXPECT(get(fs, "sea_ice_category1_enthalpy", 2, 0) < -1.0e6);
  EXPECT(close(get(fs, "sea_ice_snow_category1_enthalpy", 2), -330.0 * (3.34e5 - 2106.0 * tf)));
  // 3: hi min 0.01 m
  EXPECT(close(get(fs, "sea_ice_category1_volume", 3), 0.5 * 0.01));
  // 4: merged into category 2, volume-weighted enthalpy
  EXPECT(get(fs, "sea_ice_category1_area_fraction", 4) == 0.0);
  EXPECT(close(get(fs, "sea_ice_category2_area_fraction", 4), 0.3));
  EXPECT(close(get(fs, "sea_ice_category2_volume", 4), 0.3));
  EXPECT(close(get(fs, "sea_ice_category2_enthalpy", 4, 2),
               (0.2 * (qIce + 1.0e6) + 0.1 * (qIce + 2.0e6)) / 0.3));
  // 5
  EXPECT(get(fs, "sea_ice_category3_area_fraction", 5) == 0.0);
  EXPECT(get(fs, "sea_ice_category3_enthalpy", 5, 0) == 0.0);
  // 6: snow at the surface temperature (-10 C)
  EXPECT(close(get(fs, "sea_ice_snow_category1_enthalpy", 6), -330.0 * (3.34e5 + 2106.0 * 10.0)));
  // 7: category 2 gets the middle of its range and category 3's tracers
  EXPECT(close(get(fs, "sea_ice_category2_volume", 7), 0.2 * 0.5 * (0.64 + 1.39)));
  EXPECT(close(get(fs, "sea_ice_category2_enthalpy", 7, 6), qIce + 3.0e6));
  // 8: snow at 0 C, surface at 0 C, ice just below its melting enthalpy (5 ppt: -0.2747 C)
  EXPECT(close(get(fs, "sea_ice_snow_category2_enthalpy", 8), -330.0 * 3.34e5));
  EXPECT(get(fs, "sea_ice_category2_surface_temperature", 8) == 0.0);
  const double tl = 5.0 / (-18.48 * (1.0 - 5.0e-3));
  EXPECT(close(get(fs, "sea_ice_category2_enthalpy", 8, 0), 4218.0 * 1026.0 * tl - 1.0));
}

CASE("repairSeaIce/no_category_fields") {
  atlas::FieldSet fs;
  fs.add(makeField("sea_ice_area_fraction", 1));
  atlas::array::make_view<double, 2>(fs["sea_ice_area_fraction"])(0, 0) = -1.0;
  ijedi::SeaIceRepairParameters params;
  params.validateAndDeserialize(eckit::LocalConfiguration());
  const ijedi::SeaIceRepairReport r = ijedi::repairSeaIce(fs, ncat, nilyr, nslyr, params);
  EXPECT(r.negative == 0);
  EXPECT(get(fs, "sea_ice_area_fraction", 0) == -1.0);
}

}  // namespace

int main(int argc, char ** argv) { return eckit::testing::run_tests(argc, argv); }
