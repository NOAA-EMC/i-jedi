#pragma once

#include <mpi.h>

#include <cstddef>
#include <type_traits>
#include <vector>

#include "ijedi/Io/fv3-restart/FV3RegionalRestartUtils.h"

namespace ijedi
{
namespace fv3regional
{
  // -------------------------------------------------------------------------------------------------
  template <typename T> MPI_Datatype mpiType();
  template <> inline MPI_Datatype mpiType<float>() { return MPI_FLOAT; }
  template <> inline MPI_Datatype mpiType<double>() { return MPI_DOUBLE; }

  // Two-phase scatter and gather of a global x-fastest (nx x ny) slab between one owner rank and
  // the compute domains, as in fv3-jedi's m_TwoPhaseScatterGather.f90. A scatter first splits the
  // slab into j-bands among the ranks of the owner's layout column, then each of those splits its
  // band into i-blocks along its layout row. A gather runs the same two steps in reverse.
  class TwoPhaseDecomposition
  {
   public:
    TwoPhaseDecomposition(MPI_Comm comm, const RegionalGrid &g);
    ~TwoPhaseDecomposition();

    TwoPhaseDecomposition(const TwoPhaseDecomposition &) = delete;
    TwoPhaseDecomposition &operator=(const TwoPhaseDecomposition &) = delete;

    size_t bandSize() const { return static_cast<size_t>(nx_) * nj_; }

    // Owner's slab -> j-bands of the ranks in the owner's column
    template <typename T>
    void scatterPhase1(const int owner, const T *slab, T *band, MPI_Request *req) const
    {
      *req = MPI_REQUEST_NULL;
      if (myCol_ != colOf_[owner]) return;
      MPI_Iscatterv(slab, bandCount_.data(), bandDispl_.data(), mpiType<T>(), band, nx_ * nj_,
                    mpiType<T>(), rowOf_[owner], colComm_, req);
    }

    // j-band of the owner's column -> compute domains along each row
    template <typename T>
    void scatterPhase2(const int owner, const T *band, T *local, MPI_Request *req) const
    {
      MPI_Iscatterv(band, colWidth_.data(), colStart_.data(), bandColumn<T>(), local, ni_,
                    localColumn<T>(), colOf_[owner], rowComm_, req);
    }

    // Compute domains along each row -> j-band of the owner's column
    template <typename T>
    void gatherPhase1(const int owner, const T *local, T *band, MPI_Request *req) const
    {
      MPI_Igatherv(local, ni_, localColumn<T>(), band, colWidth_.data(), colStart_.data(),
                   bandColumn<T>(), colOf_[owner], rowComm_, req);
    }

    // j-bands of the ranks in the owner's column -> owner's slab
    template <typename T>
    void gatherPhase2(const int owner, const T *band, T *slab, MPI_Request *req) const
    {
      *req = MPI_REQUEST_NULL;
      if (myCol_ != colOf_[owner]) return;
      MPI_Igatherv(band, nx_ * nj_, mpiType<T>(), slab, bandCount_.data(), bandDispl_.data(),
                   mpiType<T>(), rowOf_[owner], colComm_, req);
    }

   private:
    template <typename T> MPI_Datatype bandColumn() const
    {
      return bandColumn_[std::is_same<T, float>::value ? 0 : 1];
    }
    template <typename T> MPI_Datatype localColumn() const
    {
      return localColumn_[std::is_same<T, float>::value ? 0 : 1];
    }

    int nx_, ni_, nj_;
    int myCol_, myRow_;
    std::vector<int> colOf_, rowOf_;        // layout column and row of each rank
    std::vector<int> colStart_, colWidth_;  // per layout column, 0-based
    std::vector<int> bandCount_, bandDispl_;  // per layout row, in slab elements
    MPI_Comm rowComm_, colComm_;
    MPI_Datatype bandColumn_[2], localColumn_[2];
  };

  // Batch slot b of a workspace, as an array of n values of type T
  template <typename T> T *slot(std::vector<double> &ws, const size_t b, const size_t n)
  {
    return reinterpret_cast<T *>(ws.data() + b * n);
  }

}  // namespace fv3regional
}  // namespace ijedi
