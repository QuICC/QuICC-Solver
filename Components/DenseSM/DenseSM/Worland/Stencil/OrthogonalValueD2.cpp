/**
 * @file OrthogonalValueD2.cpp
 * @brief Source of the implementation of orthogonal Galerkin stencil for value and second derivative boundary condition
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "DenseSM/Worland/Basis/OrthoId.hpp"
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/Stencil/OrthogonalValueD2.hpp"
#include "DenseSM/Worland/Basis/OrthogonalValueD2.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"
#include "Types/Internal/Typedefs.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Stencil {

OrthogonalValueD2::OrthogonalValueD2(const int rows, const int cols, const Scalar_t alpha,
    const Scalar_t dBeta, const int l, const std::size_t nId, const Scalar_t c) :
    IStencilOperator(rows, cols, alpha, dBeta, l, nId, c)
{
}

void OrthogonalValueD2::buildOpImpl(Internal::Matrix& mat, const int rows,
   const int cols) const
{
   Basis::OrthoId oid = static_cast<Basis::OrthoId>(this->mNId);
   if(this->mL == 0 && (oid == Basis::OrthoId::PolSphEnergy))
   {
      mat = Internal::Matrix::Identity(rows,this->rows()-2);
   }
   else
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows() + 3) + this->mL);

      Internal::Array igrid, iweights;
      this->computeQuadrature(igrid, iweights, nR);

      Internal::Matrix opBwd(igrid.size(), this->rows()-2);

      Basis::OrthogonalValueD2 G(this->mL, oid, 1.0);
      G.basis(opBwd, igrid, Internal::Array());

      Polynomial::Worland::Wnl W;
      Internal::Matrix opFwd(igrid.size(), this->rows());
      W.compute<Internal::MHDFloat>(opFwd, opFwd.cols(), this->mL, igrid,
         iweights, ev::Set());

      mat = opFwd.transpose() * opBwd;

      // Prune zeros
      int s = 4;
      for(int i = 0; i < mat.cols()-1; i++)
      {
         mat.block(s+i, i, mat.rows() - (s + i), 1).setZero();
      }
   }
}

} // namespace Stencil
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
