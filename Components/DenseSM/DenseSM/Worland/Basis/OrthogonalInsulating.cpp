/**
 * @file OrthogonalInsulating.cpp
 * @brief Source of the implementation of orthogonal Galerkin stencil for poloidal insulating boundary condition
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/Basis/OrthogonalInsulating.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Basis {

OrthogonalInsulating::Scalar_t OrthogonalInsulating::basisAlpha(const OrthoId id)
{
   Scalar_t a;
   switch(id)
   {
      case OrthoId::PolSphEnergy:
         a = Scalar_t(0);
         break;
      default:
         throw std::logic_error("Unsupported orthogonalization");
         break;
   };


   return a;
}

OrthogonalInsulating::Scalar_t OrthogonalInsulating::basisDBeta(const OrthoId id)
{
   Scalar_t b(0.5);

   return b;
}

OrthogonalInsulating::OrthogonalInsulating(const int l, const OrthoId oId, const Scalar_t c) :
    IBasisOperator(l, oId, c)
{
}

void OrthogonalInsulating::basis(Internal::Matrix& mat, const Internal::Array& igrid, const Internal::Array& iweights) const
{
   namespace ev = Polynomial::Worland::Evaluator;
   Polynomial::Worland::Wnl bW(basisAlpha(this->mOId), basisDBeta(this->mOId));

   if(this->mOId == OrthoId::PolSphEnergy)
   {
      Internal::Matrix tmp(igrid.size(), mat.cols()+1);
      bW.compute<Internal::MHDFloat>(tmp, tmp.cols(), this->mL, igrid,
            iweights, ev::Set());

      // Build linear combination
      for(int i = 0; i < mat.cols(); i++)
      {
         mat.col(i) = c1(i, this->mL)*tmp.col(i) + c2(i, this->mL)*tmp.col(i+1);
      }
   }
}

OrthogonalInsulating::Scalar_t OrthogonalInsulating::norm(const OrthoId id, const int in, const int il) const
{
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t c;
   switch(id)
   {
      case OrthoId::PolSphEnergy:
         c = l*(l + 1)*(n + 1)*(n + 2)*(2*n + 2*l + 1)*(2*n + 2*l + 3)*(4*n + 2*l + 5);
         break;
      default:
         throw std::logic_error("Unsupported orthogonalization");
         break;
   };

   return Internal::Math::sqrt(c);
}

OrthogonalInsulating::Scalar_t OrthogonalInsulating::c1(const int in, const int il) const
{
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t c = -(n + 2)*(2*n + 2*l + 3)/Internal::Math::sqrt(4*n + 2*l + 3);;

   Scalar_t norm = this->norm(OrthoId::PolSphEnergy, in, il);

   return c/norm;
}

OrthogonalInsulating::Scalar_t OrthogonalInsulating::c2(const int in, const int il) const
{
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t c = (n + 1)*(2*n + 2*l + 1)/Internal::Math::sqrt(4*n + 2*l + 7);

   Scalar_t norm = this->norm(OrthoId::PolSphEnergy, in, il);

   return c/norm;
}

} // namespace Basis
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
