#include "ijedi/Io/utils/GridIndex.h"

#include "atlas/functionspace/NodeColumns.h"
#include "atlas/mesh/Nodes.h"

namespace ijedi {

atlas::Field gridIndex(const atlas::FunctionSpace & fs) {
  if (fs.type() == "NodeColumns") {
    const atlas::functionspace::NodeColumns nodeColumns(fs);
    const atlas::mesh::Nodes & nodes = nodeColumns.nodes();
    if (nodes.has_field(gridIndexFieldName)) return nodes.field(gridIndexFieldName);
  }
  return fs.global_index();
}

}  // namespace ijedi
