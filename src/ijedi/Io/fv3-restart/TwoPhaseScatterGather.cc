#include "ijedi/Io/fv3-restart/TwoPhaseScatterGather.h"

#include <map>
#include <vector>

#include "oops/util/abor1_cpp.h"
#include "oops/util/Timer.h"

namespace ijedi
{
namespace fv3regional
{
namespace
{
  // -------------------------------------------------------------------------------------------------
  // count elements, stride apart, resized to the extent of one element: n of them side by side
  // are n adjacent columns of an x-fastest array with rows stride long.
  MPI_Datatype columnType(const int count, const int stride, const MPI_Datatype base)
  {
    MPI_Aint lb, extent;
    MPI_Type_get_extent(base, &lb, &extent);
    MPI_Datatype tmp, column;
    MPI_Type_vector(count, 1, stride, base, &tmp);
    MPI_Type_create_resized(tmp, 0, extent, &column);
    MPI_Type_commit(&column);
    MPI_Type_free(&tmp);
    return column;
  }
}  // namespace

  // -------------------------------------------------------------------------------------------------
  TwoPhaseDecomposition::TwoPhaseDecomposition(MPI_Comm comm, const RegionalGrid &g)
      : nx_(g.nx()), ni_(g.ni()), nj_(g.nj())
  {
    util::Timer timer("ijedi::fv3regional", "TwoPhaseDecomposition");
    int rank, npes;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &npes);

    // The layout column and row of every rank, from the compute domain starts
    const int mine[4] = {g.isc, g.jsc, g.ni(), g.nj()};
    std::vector<int> all(4 * npes);
    MPI_Allgather(mine, 4, MPI_INT, all.data(), 4, MPI_INT, comm);
    std::map<int, int> iWidth, jHeight;
    for (int r = 0; r < npes; ++r)
    {
      iWidth[all[4 * r]] = all[4 * r + 2];
      jHeight[all[4 * r + 1]] = all[4 * r + 3];
    }
    std::map<int, int> colIndex, rowIndex;
    int offset = 0;
    for (const auto &start : iWidth)
    {
      if (start.first - 1 != offset) ABORT("compute domains do not tile the grid in x");
      colIndex[start.first] = static_cast<int>(colStart_.size());
      colStart_.push_back(offset);
      colWidth_.push_back(start.second);
      offset += start.second;
    }
    if (offset != nx_) ABORT("compute domains do not cover the grid in x");
    offset = 0;
    for (const auto &start : jHeight)
    {
      if (start.first - 1 != offset) ABORT("compute domains do not tile the grid in y");
      rowIndex[start.first] = static_cast<int>(bandCount_.size());
      bandCount_.push_back(nx_ * start.second);
      bandDispl_.push_back(nx_ * offset);
      offset += start.second;
    }
    if (offset != g.ny()) ABORT("compute domains do not cover the grid in y");

    const int ncols = static_cast<int>(colStart_.size());
    const int nrows = static_cast<int>(bandCount_.size());
    if (ncols * nrows != npes) ABORT("compute domains are not a rectangular layout");
    colOf_.resize(npes);
    rowOf_.resize(npes);
    std::vector<int> seen(npes, 0);
    for (int r = 0; r < npes; ++r)
    {
      colOf_[r] = colIndex[all[4 * r]];
      rowOf_[r] = rowIndex[all[4 * r + 1]];
      if (all[4 * r + 2] != colWidth_[colOf_[r]] ||
          all[4 * r + 3] * nx_ != bandCount_[rowOf_[r]] ||
          seen[rowOf_[r] * ncols + colOf_[r]]++ > 0)
      {
        ABORT("compute domains are not a rectangular layout");
      }
    }
    myCol_ = colOf_[rank];
    myRow_ = rowOf_[rank];

    // Rank in rowComm_ is the layout column; rank in colComm_ is the layout row
    MPI_Comm_split(comm, myRow_, myCol_, &rowComm_);
    MPI_Comm_split(comm, myCol_, myRow_, &colComm_);

    bandColumn_[0] = columnType(nj_, nx_, MPI_FLOAT);
    bandColumn_[1] = columnType(nj_, nx_, MPI_DOUBLE);
    localColumn_[0] = columnType(nj_, ni_, MPI_FLOAT);
    localColumn_[1] = columnType(nj_, ni_, MPI_DOUBLE);
  }

  TwoPhaseDecomposition::~TwoPhaseDecomposition()
  {
    for (int k = 0; k < 2; ++k)
    {
      MPI_Type_free(&bandColumn_[k]);
      MPI_Type_free(&localColumn_[k]);
    }
    MPI_Comm_free(&rowComm_);
    MPI_Comm_free(&colComm_);
  }

  // -------------------------------------------------------------------------------------------------
}  // namespace fv3regional
}  // namespace ijedi
