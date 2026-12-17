/**
 * @file OrthogonalNoBc.cpp
 * @brief Source of the implementation of orthogonal Galerkin stencil for no boundary condition
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/Basis/OrthogonalNoBc.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Basis {

OrthogonalNoBc::Scalar_t OrthogonalNoBc::basisAlpha(const OrthoId id)
{
   Scalar_t a;
   switch(id)
   {
      case OrthoId::TorSphEnergy:
         a = Scalar_t(0);
         break;
      case OrthoId::ScaSphEnergy:
         a = Scalar_t(0);
         break;
      default:
         throw std::logic_error("Unsupported orthogonalization");
         break;
   };


   return a;
}

OrthogonalNoBc::Scalar_t OrthogonalNoBc::basisDBeta(const OrthoId id)
{
   Scalar_t b(0.5);

   return b;
}

OrthogonalNoBc::OrthogonalNoBc(const int l, const OrthoId oId, const Scalar_t c) :
    IBasisOperator(l, oId, c)
{
}

void OrthogonalNoBc::basis(Internal::Matrix& mat, const Internal::Array& igrid, const Internal::Array& iweights) const
{
   namespace ev = Polynomial::Worland::Evaluator;
   Polynomial::Worland::Wnl bW(basisAlpha(this->mOId), basisDBeta(this->mOId));

   Internal::Array diag(mat.cols());
   for(int i = 0; i < diag.size(); i++)
   {
      diag(i) = 1./this->norm(this->mOId, i, this->mL);
   }
   bW.compute<Internal::MHDFloat>(mat, mat.cols(), this->mL, igrid,
         iweights, ev::Set());
   mat = (mat * diag.asDiagonal());
}

OrthogonalNoBc::Scalar_t OrthogonalNoBc::norm(const OrthoId id, const int in, const int il) const
{
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t c;
   switch(id)
   {
      case OrthoId::TorSphEnergy:
         c = l*(l + 1);
         break;
      case OrthoId::ScaSphEnergy:
         c = 1;
         break;
      default:
         throw std::logic_error("Unsupported orthogonalization");
         break;
   };

   return Internal::Math::sqrt(c);
}

} // namespace Basis
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
