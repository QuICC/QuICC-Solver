/**
 * @file OrthogonalValueD1.cpp
 * @brief Source of the implementation of orthogonal Galerkin stencil for value and first derivative boundary condition
 */

// System includes
//
#include <cassert>
#include <cmath>
#include <stdexcept>

// Project includes
//
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/Basis/OrthogonalValueD1.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Basis {

OrthogonalValueD1::Scalar_t OrthogonalValueD1::basisAlpha(const OrthoId id)
{
   Scalar_t a;
   switch(id)
   {
      case OrthoId::TorSphEnergy:
         a = Scalar_t(4);
         break;
      case OrthoId::PolSphEnergy:
         a = Scalar_t(0);
         break;
      case OrthoId::ScaSphEnergy:
         a = Scalar_t(4);
         break;
      case OrthoId::Lapl2SphEnergy:
         a = Scalar_t(2);
         break;
   };


   return a;
}

OrthogonalValueD1::Scalar_t OrthogonalValueD1::basisDBeta(const OrthoId id)
{
   Scalar_t b(0.5);

   return b;
}

OrthogonalValueD1::OrthogonalValueD1(const int l, const OrthoId oId, const Scalar_t c) :
    IBasisOperator(l, oId, c)
{
}

void OrthogonalValueD1::basis(Internal::Matrix& mat, const Internal::Array& igrid, const Internal::Array& iweights) const
{
   namespace ev = Polynomial::Worland::Evaluator;
   Polynomial::Worland::Wnl bW(basisAlpha(this->mOId), basisDBeta(this->mOId));

   if(this->mOId == OrthoId::TorSphEnergy || this->mOId == OrthoId::ScaSphEnergy || this->mOId == OrthoId::Lapl2SphEnergy)
   {
      Internal::Array diag(mat.cols());
      for(int i = 0; i < diag.size(); i++)
      {
         diag(i) = 1./this->norm(this->mOId, i, this->mL);
      }
      bW.compute<Internal::MHDFloat>(mat, mat.cols(), this->mL, igrid,
            iweights, ev::Set());
      mat = (1.0 - igrid.array().pow(2)).pow(2).matrix().asDiagonal()*(mat * diag.asDiagonal());
   }
   else if(this->mOId == OrthoId::PolSphEnergy)
   {
      Internal::Matrix tmp(igrid.size(), mat.cols()+2);
      bW.compute<Internal::MHDFloat>(tmp, tmp.cols(), this->mL, igrid,
            iweights, ev::Set());

      // Build linear combination
      for(int i = 0; i < mat.cols(); i++)
      {
         mat.col(i) = c1(i, this->mL)*tmp.col(0) + c2(i, this->mL)*tmp.col(i+1) + c3(i, this->mL)*tmp.col(i+2);
      }
   }
}

OrthogonalValueD1::Scalar_t OrthogonalValueD1::norm(const OrthoId id, const int in, const int il) const
{
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t c;
   switch(id)
   {
      case OrthoId::TorSphEnergy:
         c = l*(l + 1);
         break;
      case OrthoId::PolSphEnergy:
         c = (l*(l + 1)*(n + 1)*(n + 2)*Internal::Math::pow(7+2*l+2*n,2)*Internal::Math::pow(5 + 2*l + 2*n,2))/((5 + 2*l + 2*n)*(7 + 2*l + 2*n)*(9 + 2*l + 4*n));
         break;
      case OrthoId::ScaSphEnergy:
         c = 1;
         break;
      case OrthoId::Lapl2SphEnergy:
         c = l*(l+1)*4*(n + 1)*(n + 2)*(5 + 2*l + 2*n)*(3 + 2*l + 2*n);
         break;
   };

   return Internal::Math::sqrt(c);
}

OrthogonalValueD1::Scalar_t OrthogonalValueD1::c1(const int in, const int il) const
{
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t c = 1./Internal::Math::sqrt(2*l + 3);

   Scalar_t norm = this->norm(OrthoId::PolSphEnergy, in, il);

   return c/norm;
}

OrthogonalValueD1::Scalar_t OrthogonalValueD1::c2(const int in, const int il) const
{
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t c = (-(2+n)*(7+2*l+2*n))/((9+2*l+4*n)*Internal::Math::sqrt(7 + 2*l + 4*n));

   Scalar_t norm = this->norm(OrthoId::PolSphEnergy, in, il);

   return c/norm;
}

OrthogonalValueD1::Scalar_t OrthogonalValueD1::c3(const int in, const int il) const
{
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t c = ((1+n)*(5+2*l+2*n))/((9+2*l+4*n)*Internal::Math::sqrt(11 + 2*l + 4*n));

   Scalar_t norm = this->norm(OrthoId::PolSphEnergy, in, il);

   return c/norm;
}

} // namespace Basis
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
