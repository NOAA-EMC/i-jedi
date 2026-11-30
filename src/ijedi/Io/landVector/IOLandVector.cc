/*
 * (C) Copyright 2025- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <netcdf.h>

#include <map>
#include <algorithm>
#include <cmath>
#include <ostream>
#include <string>
#include <vector>


#include "atlas/grid.h"
#include "atlas/array.h"
#include "atlas/field.h"
#include "atlas/functionspace.h"

#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"
#include "oops/util/Logger.h"
#include "oops/util/Timer.h"
#include "oops/util/FieldSetHelpers.h"
#include "oops/util/stringFunctions.h"

#include "oops/util/DateTime.h"
#include "oops/util/Duration.h"
//#include "oops/base/GeometryData.h"

#include "ijedi/FieldMetadata/FieldsMetadata.h"
#include "ijedi/Increment/Increment.h"
#include "ijedi/State/State.h"

//#include "fv3jedi/Utilities/fv3jedi_vertical_remap.h"

#include "ijedi/Geometry/Geometry.h"
#include "ijedi/Io/landVector/IOLandVector.h"



namespace ijedi {
// -------------------------------------------------------------------------------------------------
static IoMaker<IOLandVector> makerIOLandVector_("landVector");
// -------------------------------------------------------------------------------------------------
static inline void nc_rc(const int return_code, const std::string & operation) {
  if (return_code != NC_NOERR) {
    ABORT("IOLandVector netCDF operation \'" + operation + "\' failed with error: "
          + nc_strerror(return_code));
  }
}

IOLandVector::IOLandVector(const Geometry & geom, const Parameters_ & params) 
  : IoBase(geom, params.toConfiguration()), geom_(geom), params_(params) {
    
    // 1. All ranks participate natively in the parallel layout built during initialization
    // 2. No `writeFunctionSpace_` or `interpolator_` members needed!
    oops::Log::trace() << classname() << " Constructor configured for land vector." << std::endl;
}
// -------------------------------------------------------------------------------------------------
IOLandVector::~IOLandVector() {
  oops::Log::trace() << classname() << " destructor done" << std::endl;
}


void IOLandVector::read(atlas::FieldSet &x, const eckit::LocalConfiguration &fileionames,
                            const eckit::LocalConfiguration &fileioscaling) const 
{
  util::Timer timer(classname(), "read");
  oops::Log::trace() << classname() << " read started" << std::endl;

  // geom FunctionSpace handle
  auto fs = geom_.functionSpace();
  const size_t numLocs = fs.size();

  auto globalIdx = atlas::array::make_view<atlas::gidx_t, 1>(fs.global_index());

  // Allocate fieldsSerial with global option
  atlas::FieldSet fieldsSerial;
  for (const auto & field : x) {
    atlas::Field fSerial = fs.createField<double>(atlas::option::name(field.name())
        | atlas::option::levels(field.levels()) | atlas::option::global());
    fieldsSerial.add(fSerial);
  }
  
  size_t global_numLocs = 0; 
  if (geom_.getComm().rank() == 0) {
      global_numLocs = static_cast<size_t>(fieldsSerial[0].shape(0));  //fSerial.shape(0));
  //geom_.getComm().broadcast(global_numLocs, 0);
  
    // read fields from file 
    const std::string pathFile = params_.datapath.value() + "/" + params_.filename.value();
    // open file to read fields from  
    int fileId;
    nc_rc(nc_open(pathFile.c_str(), NC_NOWRITE, &fileId), "nc_open " + pathFile);
  
    // land vector var examples:
    //   temperature_2m(time, location) ;
    //   soil_moisture_vol(time, soil_levels, location) ;
    //   snow_level_ice(time, snow_levels, location) ;
    //   interface_depth(time, snso_levels, location) ;
    //   albedo_diffuse(time, radiation_bands, location) ;
    //   time=1; (only) location is mandatory
  
    // Get location dimension ID and size
    int dimidloc;
    nc_rc(nc_inq_dimid(fileId, params_.locationName.value().c_str(),
  			   &dimidloc), "nc_inq_dimid location");
    size_t dimSize;
    nc_rc(nc_inq_dimlen(fileId, dimidloc, &dimSize), "nc_inq_dimlen location");
      
    ASSERT(dimSize == global_numLocs);  
    
    // Read the fields from the file
    for (auto & field : fieldsSerial) {  // x) {
      // Get IO name for this field
      std::string fieldName = field.name();
      if (fileionames.has(fieldName)) 
        fieldName = fileionames.getString(field.name());
  
      // Get the variable ID for this field
      int varId;
      nc_rc(nc_inq_varid(fileId, fieldName.c_str(), &varId), "nc_inq_varid " + fieldName);
  
      // Get number of dimensions + their IDs
      int ndims;
      int vardimids[NC_MAX_VAR_DIMS];
      nc_rc(nc_inq_var(fileId, varId,
                       nullptr,   // var name (unused)
                       nullptr,   // type (unused)
                       &ndims, vardimids,
                       nullptr),  // attributes (unused)
            "nc_inq_var");
  
      // nc var shape either [time=1, layer/band, locations] or [time=1, locations]
      // field.shape(1) = layer/band size or 1
      int numLayers = field.shape(1);
      std::vector<double> values(global_numLocs * numLayers); 
  
      nc_rc(nc_get_var_double(fileId, varId, values.data()), "nc_get_var_double " + fieldName);
      
      // copy field data (rank 2)   //TODO: check if rank 1 ever used
      auto fieldView = atlas::array::make_view<double, 2>(field);
      for (size_t k = 0; k < numLayers; ++k) {
        for (size_t i = 0; i < global_numLocs; ++i) {  //numLocs; ++i) { 
  	// const size_t idx0 = static_cast<size_t>(globalIdx(i) - 1);
          fieldView(i, k) = values[ k * global_numLocs + i];  //idx0];
        }
      }
    }
    // Close file
    nc_rc(nc_close(fileId), "nc_close");

  }

  // Scatter the data & then fill ghost nodes.
  // Zero the distributed fields first. 
  for (auto & field : x) {
    auto v = atlas::array::make_view<double, 2>(field);
    v.assign(0.0);
  }

  int fi = 0;
  for (auto & field : x) {
    fs.scatter(fieldsSerial[fi], field);
    ++fi;
  }
    
  // Halo exchange to fill ghost nodes 
  for (auto & field : x) {
    field.set_dirty();
    fs.haloExchange(field);
  }

  oops::Log::trace() << classname() << " read done" << std::endl;
 
}

void IOLandVector::write(const atlas::FieldSet & fieldsVector,
                             const eckit::LocalConfiguration & fileionames,
                             const eckit::LocalConfiguration & fileioscaling) const
{

  util::Timer timer(classname(), "write");
  oops::Log::trace() << classname() << " write started" << std::endl;
  
  auto fs = geom_.functionSpace();
  const size_t numLocs = fs.size();
	
  auto globalIdx = atlas::array::make_view<atlas::gidx_t, 1>(fs.global_index());
	
  // Create serial FunctionSpace on rank 0
  atlas::FieldSet fieldsSerial;
  for (const auto & field : fieldsVector) {
    // Pass the matching metadata/options from the target field
    atlas::Field fSerial = fs.createField<double>(
        atlas::option::name(field.name()) 
	| atlas::option::levels(field.levels())
	| atlas::option::global());
    fieldsSerial.add(fSerial);
  }

  // Gather distributed data smoothly from all parallel ranks back into Rank 0
  fs.gather(fieldsVector, fieldsSerial);

  size_t global_numLocs = static_cast<size_t>(fieldsSerial[0].shape(0));

  // Resolve the valid time dynamically: TODO: fix this
  util::DateTime validTime;
  if (fieldsVector.metadata().has("date time")) {
    validTime = util::DateTime(fieldsVector.metadata().get<std::string>("date time"));
  } else if (fieldsVector.metadata().has("timestamp")) {
    validTime = util::DateTime(fieldsVector.metadata().get<std::string>("timestamp"));
  } else if (params_.dateTime.value() != boost::none) {
    validTime = util::DateTime(params_.dateTime.value().value());
  } else {
    oops::Log::warning() << "Using default DateTime placeholder for file writing." << std::endl;
    validTime = util::DateTime("2026-07-01T12:00:00Z");
  }

  // Write to disk exclusively on rank 0
  if (geom_.getComm().rank() == 0) {
    this->writeVectorFields(fieldsSerial, global_numLocs, fileionames, fileioscaling);  //, fullconfig);
  }
  oops::Log::trace() << classname() << " write done" << std::endl;

}

void IOLandVector::writeVectorFields(const atlas::FieldSet & fields,
                                             //const util::DateTime & time,
                                             size_t num_locations,
                                             const eckit::LocalConfiguration & ioNames,
                                             const eckit::LocalConfiguration & ioScaling) const
{ 
	
  // land vector file has dimensions:
  // time = 1, soil_levels=4, snow_levels=3, snso_levels=7, radiation_bands=2
  //   temperature_2m(time, location) ;
  //   soil_moisture_vol(time, soil_levels, location) ;
  //   snow_level_ice(time, snow_levels, location) ;
  //   interface_depth(time, snso_levels, location) ;
  //   albedo_diffuse(time, radiation_bands, location) ;
  // use ufs land driver output format here.
	
  int nTim = 1;
  int soil_levels = 4;
  int snow_levels = 3; 
  int snso_levels = 7;
  int radiation_bands = 2;

  // netcdf ids for above dims
  int fileId, fIv, locId, timId, soilId, snowId, snsoId, radbandId;
  // fields id map
  std::map<std::string, int> fieldIvs;

  // num layers to write out (if different from the id dims)
  num_layers = params_.num_layers.value(); 
  std::string pathFile = params_.datapath.value() + "/" + params_.filename.value();

  bool update_existing_file = params_.update_existing_file.value();

  if (update_existing_file) { 

      nc_rc(nc_open(pathFile.c_str(), NC_WRITE, &fileId), "nc_open" + pathFile);
      oops::Log::trace() << "nc file opened for write " << pathFile << std::endl;

      // Ensure the fields that will be written have correct dims
      for (auto& field : fields) {

        // Get IO name for this field
        std::string fieldName = field.name();
        if (ioNames.has(fieldName)) {
          fieldName = ioNames.getString(field.name());
        }

        ASSERT(field.shape(0) == num_locations);  // Ensure the field has the expected number of locations

	    // Get the variable ID for this field
        nc_rc(nc_inq_varid(fileId, fieldName.c_str(), &fIv), "Inquire var id " + fieldName);
        // Insert field into the fieldIvs map
        fieldIvs[field.name()] = fIv;

      }
  } else {
      // Create a file to write fields into
      nc_rc(nc_create(pathFile.c_str(), NC_CLOBBER | NC_NETCDF4, &fileId), "nc_create" + pathFile);
      oops::Log::trace() << "nc created" << pathFile << std::endl;

      // Set float precision for fields
      const int floatPrecision = params_.floatPrecision.value();
      const int ncPrec = (floatPrecision == 4) ? NC_FLOAT : NC_DOUBLE;

      const auto & dateTimeOpt = params_.dateTime.value();
      util::DateTime time;
      if (dateTimeOpt != boost::none) {
        time = util::DateTime(dateTimeOpt.value());
      } else {
        ABORT("invalid datetime for write");
      }

      //Get time in seconds since epoch
      const util::DateTime epoch("1970-01-01T00:00:00Z");
      const util::Duration duration = time - epoch;
      int seconds_since_epoch = duration.toSeconds();

	  nc_rc(nc_def_dim(fileId, params_.timeName.value().c_str(), nTim, &timId), "nc_def_dim (time)");
	  nc_rc(nc_def_dim(fileId, params_.locationName.value().c_str(), num_locations, &locId), "nc_def_dim (location)");
	  nc_rc(nc_def_dim(fileId, "soil_levels", soil_levels, &soilId), "nc_def_dim (soil_levels)");
	  nc_rc(nc_def_dim(fileId, "snow_levels", snow_levels, &snowId), "nc_def_dim (snow_levels)");
	  nc_rc(nc_def_dim(fileId, "snso_levels", snso_levels, &snsoId), "nc_def_dim (snso_levels)");
      nc_rc(nc_def_dim(fileId, "radiation_bands", radiation_bands, &radbandId), "nc_def_dim (radiation_bands)");
	
      // Write the dimension variables: only time for now
      nc_rc(nc_def_var(fileId, params_.timeName.value().c_str(), NC_INT, 1, &timId, &fIv),
            "nc_def_var (tim)");
      nc_rc(nc_put_att_text(fileId, fIv, "long name", strlen("time"), "time"),
            "nc_put_att_text (long name time)");
      nc_rc(nc_put_att_text(fileId, fIv, "units", strlen("seconds since 1970-01-01 00:00:00"), "seconds since 1970-01-01 00:00:00"),
            "nc_put_att_text (units time)");
      fieldIvs[params_.timeName.value()] = fIv;

      // Define some categories of dimension IDs for fields
      // --------------------------------------------------
      
      // Define all the fields that will be written
      for (auto& field : fields) {
        
        // Get IO name for this field
        std::string fieldName = field.name();
        if (ioNames.has(fieldName)) {
          fieldName = ioNames.getString(field.name());
        }

        ASSERT(field.shape(0) == num_locations);  // Ensure the field has the expected number of locations

        // Get dimensions for this field 
        //const auto &dims = field.shape();

        std::vector<int> fieldDims; // = {timId, locId};  // only one layer written out
        // Create field and unpack data into it
	    //else if (field.rank() == 2) {   // TODO: check this
		if (field.shape(1) == 1) {
          fieldDims = {timId, locId};
        } else if (field.shape(1) == 2) {
          fieldDims = {timId, radbandId, locId};
	    } else if (field.shape(1) == 3) {
	       fieldDims = {timId, snowId, locId};
		} else if (field.shape(1) == 4) {
	       fieldDims = {timId, soilId, locId};
		} else if (field.shape(1) == 7) {
	       fieldDims = {timId, snsoId, locId};
        } else {
            ABORT("IOLandVector::writeVectorField - " + fieldName + " with unsupported dimension size: " + std::to_string(field.shape(1));
        }

        // Define the field in the file
        nc_rc(nc_def_var(fileId, fieldName.c_str(), ncPrec, fieldDims.size(), fieldDims.data(), &fIv), "nc_def_var " + fieldName);

        // Fallback defaults if metadata keys are missing
        std::string unitsStr = "unknown";
        std::string longNameStr = field.name();

        // Extract values dynamically if Atlas has them populated
        if (field.metadata().has("units")) {
          unitsStr = field.metadata().get<std::string>("units");
        }
        if (field.metadata().has("long_name")) {
          longNameStr = field.metadata().get<std::string>("long_name");
        }

        const char * units = unitsStr.c_str();
        const char * longNameC = longNameStr.c_str();

        // Write to NetCDF
        nc_rc(nc_put_att_text(fileId, fIv, "units", strlen(units), units), "nc_put_att_text " + fieldName + " units");
        nc_rc(nc_put_att_text(fileId, fIv, "long_name", strlen(longNameC), longNameC), 
              "nc_put_att_text " + fieldName + " long_name");

        // Insert field into the fieldIvs map
        fieldIvs[field.name()] = fIv;
      }
      // End definition mode
      nc_rc(nc_enddef(fileId), "nc_enddef");

      // Write coordinate data 
      nc_rc(nc_put_var_int(fileId, fieldIvs[params_.timeName.value()], &seconds_since_epoch), "nc_put_var_int (time)");
  }
  
  // Write the fields into the file
  for (auto& field : fields) {
 
    // Create field and unpack data into it
    auto fieldView = atlas::array::make_view<double, 2>(field);
    // Vector to hold the packed field
    std::vector<double> values(field.size());
    for (size_t k = 0; k < field.shape(1); ++k) {
      for (size_t i = 0; i < field.shape(0); ++i) {
        values[ k*num_locations + i ] = fieldView(i, k);
      }
    }
    nc_rc(nc_put_var_double(fileId, fieldIvs[field.name()], values.data()), "nc_put_var_double " + field.name());

    // Write the field to the file
    //nc_rc(nc_put_var_double(fileId, fieldIvs[field.name()], values.data()), "nc_put_var_double " + field.name());
  }

  // Close netCDF file
  nc_rc(nc_close(fileId), "nc_close");
}

// -------------------------------------------------------------------------------------------------

void IOLandVector::print(std::ostream & os) const {
  os << classname() << " IO for land vector using Atlas PointCloud FunctionSpace";
}

// -------------------------------------------------------------------------------------------------

}  // namespace fv3jed
