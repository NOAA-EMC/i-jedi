#pragma once

#include "atlas/field/Field.h"
#include "atlas/functionspace/FunctionSpace.h"

namespace ijedi {

/// Name of the optional mesh node field (gidx_t, one value per node) holding the 1-based C-order
/// flat index of a node on the structured file grid, e.g. jG * ni + iG + 1 for MOM6/CICE.
///
/// It is needed when the nodes of a function space are only a subset of the file grid (MOM6:
/// ocean + land fringe). Since atlas 0.46, NodeColumns::gather places each node at
/// (global index - 1) in a buffer sized by the number of nodes, so the atlas global index must
/// be contiguous 1..N and can no longer double as the position on the file grid.
constexpr const char * gridIndexFieldName = "ijedi_grid_index";

/// The 1-based flat index of each node of fs on the structured file grid: the
/// gridIndexFieldName node field of a NodeColumns function space if its mesh has one, the atlas
/// global index otherwise (function spaces covering the whole file grid).
atlas::Field gridIndex(const atlas::FunctionSpace & fs);

}  // namespace ijedi
