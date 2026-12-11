#include "ijedi/Io/unstructured/IoUnstructured.h"

#include <string>
#include <vector>

#include "atlas/array.h"
#include "atlas/field.h"

#include "oops/base/Variables.h"

#include "oops/util/FieldSetHelpers.h"
#include "oops/util/Logger.h"
#include "oops/util/Timer.h"

#include "ijedi/Geometry/Geometry.h"

namespace ijedi {

// -------------------------------------------------------------------------------------------------

static IoMaker<IoUnstructured> makerIoUnstructured_("unstructured");

// -------------------------------------------------------------------------------------------------

IoUnstructured::IoUnstructured(const Geometry &geom, const Parameters_ &params)
    : IoBase(geom, params.toConfiguration()), geometry_(geom), params_(params)
{}

// -------------------------------------------------------------------------------------------------

void IoUnstructured::read(atlas::FieldSet &x, const eckit::LocalConfiguration &fileionames,
                          const eckit::LocalConfiguration &fileioscaling) const {
  util::Timer timer(classname(), "read state");
  oops::Log::trace() << classname() << " read state starting" << std::endl;

  // Names in the file (renamed through field io names) and level counts of the existing fields
  std::vector<std::string> fileNames;
  std::vector<size_t> varSizes;
  for (const auto & field : x) {
    fileNames.push_back(fileionames.getString(field.name(), field.name()));
    varSizes.push_back(field.levels());
  }
  oops::Log::info() << "Reading variables: " << oops::Variables(fileNames) << std::endl;

  // Read into a temporary fieldset, then copy into the fields of x so that they keep their
  // names and metadata
  atlas::FieldSet fileFields;
  util::readFieldSet(geometry_.comm(), geometry_.functionSpace(), varSizes, fileNames,
                     params_.toConfiguration(), fileFields);
  for (size_t jvar = 0; jvar < fileNames.size(); ++jvar) {
    atlas::Field field = x[jvar];
    const atlas::Field fileField = fileFields.field(fileNames[jvar]);
    auto view = atlas::array::make_view<double, 2>(field);
    const auto fileView = atlas::array::make_view<const double, 2>(fileField);
    for (atlas::idx_t jnode = 0; jnode < field.shape(0); ++jnode) {
      for (atlas::idx_t jlev = 0; jlev < field.shape(1); ++jlev) {
        view(jnode, jlev) = fileView(jnode, jlev);
      }
    }
    field.set_dirty(fileField.dirty());
  }
  oops::Log::trace() << classname() << " read state done" << std::endl;
}

// -------------------------------------------------------------------------------------------------

void IoUnstructured::write(const atlas::FieldSet &x, const eckit::LocalConfiguration &fileionames,
                           const eckit::LocalConfiguration &fileioscaling) const {
  util::Timer timer(classname(), "write state");
  oops::Log::trace() << classname() << " write state starting" << std::endl;
  util::writeFieldSet(geometry_.comm(), params_.toConfiguration(), x);
  oops::Log::trace() << classname() << " write state done" << std::endl;
}

// -------------------------------------------------------------------------------------------------

void IoUnstructured::print(std::ostream &os) const {
  os << classname() << " oops utils implementation of read/write for unstructured grids";
}

}  // namespace ijedi
