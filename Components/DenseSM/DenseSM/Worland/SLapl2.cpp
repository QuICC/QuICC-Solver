/**
 * @file SLapl2.cpp
 * @brief Source of the implementation of spherical bilaplacian tau operator
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "DenseSM/Worland/SLapl2.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/slaplWnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

SLapl2::SLapl2(const int rows, const int cols, const Scalar_t alpha,
   const Scalar_t dBeta, const int l, const std::size_t bcId, const FieldComponents::Spectral::Id compId, const ModeId mId) :
    ITauOperator(rows, cols, alpha, dBeta, l, bcId, compId, static_cast<std::size_t>(mId))
{
}

void SLapl2::buildOpImpl(Internal::Matrix& mat, const int rows,
   const int cols) const
{
   const auto bcId = this->mBId;
   const auto comp = this->mCompId;
   const ModeId mId = static_cast<ModeId>(this->mMId);

   if(mId == ModeId::Worland)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * this->rows() + this->mL);

      Internal::Array igrid, iweights;
      this->computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Polynomial::Worland::Wnl W;
      Internal::Matrix opFwd(igrid.size(), this->rows());
      W.compute<Internal::MHDFloat>(opFwd, opFwd.cols(), this->mL, igrid,
            iweights, ev::Set());

      mat = opFwd.transpose() * opBwd;

      // Prune zeros
      for(int i = 0; i < mat.cols(); i++)
      {
         mat.block(i, i, mat.rows() - i, 1).setZero();
      }

      mat = mat*mat;
   }
   else
   {
      throw std::logic_error("DenseSM::Worland::SLapl2: Not yet implemented");
   }
}

} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
