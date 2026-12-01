/**
 * @file OrthogonalR1D1DivR1.cpp
 * @brief Source of the implementation of orthogonal Galerkin stencil for r D 1/r boundary condition
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/Stencil/OrthogonalR1D1DivR1.hpp"
#include "DenseSM/Worland/Basis/OrthogonalR1D1DivR1.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Stencil {

OrthogonalR1D1DivR1::OrthogonalR1D1DivR1(const int rows, const int cols, const Scalar_t alpha,
   const Scalar_t dBeta, const int l, const std::size_t nId, const Scalar_t c) :
    IStencilOperator(rows, cols, alpha, dBeta, l, nId, c)
{
}

void OrthogonalR1D1DivR1::buildOpImpl(Internal::Matrix& mat, const int rows,
   const int cols) const
{
   Basis::OrthoId oid = static_cast<Basis::OrthoId>(this->mNId);
   if(this->mL == 0 && (oid == Basis::OrthoId::TorSphEnergy))
   {
      mat = Internal::Matrix::Identity(rows,this->rows()-1);
   }
   else
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * this->rows() + this->mL);

      Internal::Array igrid, iweights;
      this->computeQuadrature(igrid, iweights, nR);

      Internal::Matrix opBwd(igrid.size(), this->rows()-1);

      Basis::OrthogonalR1D1DivR1 G(this->mL, oid, 1.0);
      G.basis(opBwd, igrid, Internal::Array());

      Polynomial::Worland::Wnl W;
      Internal::Matrix opFwd(igrid.size(), this->rows());
      W.compute<Internal::MHDFloat>(opFwd, opFwd.cols(), this->mL, igrid,
         iweights, ev::Set());

      mat = opFwd.transpose() * opBwd;

      // Prune zeros
      int s = 2;
      for(int i = 0; i < mat.cols()-1; i++)
      {
         mat.block(s+i, i, mat.rows() - (s + i), 1).setZero();
      }
      // Special case for l = 1, n = 0
      if(this->mL == 1)
      {
         mat(1,0) = 0;
      }
   }
}

} // namespace Stencil
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
