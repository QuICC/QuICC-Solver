/**
 * @file OrthogonalValueD2.cpp
 * @brief Source of the implementation of orthogonal Galerkin basis for value and second derivative boundary condition
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/Basis/OrthogonalValueD2.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"
#include "Types/Internal/Typedefs.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Basis {

OrthogonalValueD2::Scalar_t OrthogonalValueD2::basisAlpha(const OrthoId id)
{
   Scalar_t a;
   switch(id)
   {
      case OrthoId::PolSphEnergy:
         a = Scalar_t(1);
         break;
      default:
         throw std::logic_error("Unsupported orthogonalization");
         break;
   };


   return a;
}

OrthogonalValueD2::Scalar_t OrthogonalValueD2::basisDBeta(const OrthoId id)
{
   return Scalar_t(0.5);
}

OrthogonalValueD2::OrthogonalValueD2(const int l, const OrthoId oId, const Scalar_t c) :
    IBasisOperator(l, oId, c)
{
}

void OrthogonalValueD2::basis(Internal::Matrix& mat, const Internal::Array& igrid, const Internal::Array& iweights) const
{
   namespace ev = Polynomial::Worland::Evaluator;
   Polynomial::Worland::Wnl bW(basisAlpha(this->mOId), basisDBeta(this->mOId));

   if(this->mOId == OrthoId::PolSphEnergy)
   {
      Internal::Matrix tmp(igrid.size(), mat.cols()+2);
      bW.compute<Internal::MHDFloat>(tmp, tmp.cols(), this->mL, igrid,
            iweights, ev::Set());

      // Build linear combination
      for(int i = 0; i < mat.cols(); i++)
      {
         mat.col(i) = c1(i, this->mL)*tmp.col(i+2) + c2(i, this->mL)*tmp.col(i+1) + c3(i, this->mL)*tmp.col(i) + c4(i, this->mL)*tmp.col(0);
      }
   }
}

OrthogonalValueD2::Scalar_t OrthogonalValueD2::wnorm(const int in, const int il) const
{
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t c;

   if(in == 0)
   {
      c = 2./((3 + 2*l)*(5 + 2*l));
   }
   else
   {
      c = (2*(n+1))/((5 + 2*l + 4*n)*(3 + 2*l + 2*n));
   
   }

   return Internal::Math::sqrt(c);
}

OrthogonalValueD2::Scalar_t OrthogonalValueD2::norm(const OrthoId id, const int in, const int il) const
{
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t n2 = n * n;
   Scalar_t n3 = n2 * n;
   Scalar_t n4 = n2 * n2;
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t l2 = l * l;
   Scalar_t c;
   if(in == 0)
   {
      switch(id)
      {
         case OrthoId::PolSphEnergy:
            c = (l*(l+1)*36*Internal::Math::pow(1+2*l,2)*(5+2*l)*Internal::Math::pow(7+2*l,3)*(9+2*l)*Internal::Math::pow(11+2*l,2)*(83+80*l+20*l2));
            break;
         default:
            throw std::logic_error("Unsupported orthogonalization");
            break;
      };
   }
   else
   {
      switch(id)
      {
         case OrthoId::PolSphEnergy:
            c = (l*(1+l)*(1+n)*(2+n)*(5+2*l+2*n)*(7+2*l+2*n)*Internal::Math::pow(7+2*l+4*n,2)*(9+2*l+4*n)*Internal::Math::pow(11+2*l+4*n,2))*(6+24*l+24*l2+63*n+116*l*n+28*l2*n+116*n2+84*l*n2+8*l2*n2+56*n3+16*l*n3+8*n4)*(249+240*l+60*l2+495*n+332*l*n+44*l2*n+332*n2+132*l*n2+8*l2*n2+88*n3+16*l*n3+8*n4);
            break;
         default:
            throw std::logic_error("Unsupported orthogonalization");
            break;
      };
   }

   return Internal::Math::sqrt(c);
}

OrthogonalValueD2::Scalar_t OrthogonalValueD2::c1(const int in, const int il) const
{
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t l2 = l * l;
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t c = ((1+n)*(3+2*l+2*(1+n))*(5+2*l+2*(1+n))*(3+2*l+4*(1+n))*(11+4*l2*(2+n)*(1+2*(1+n))+4*l*(2+n)*(3+n)*(-3+4*(1+n))+(1+n)*(3+2*(1+n))*(-11+6*(1+n)+4*Internal::Math::pow(1+n,2))));

   Scalar_t norm = this->norm(OrthoId::PolSphEnergy, in, il)/this->wnorm(in+2, il);

   return c/norm;
}

OrthogonalValueD2::Scalar_t OrthogonalValueD2::c2(const int in, const int il) const
{
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t l2 = l * l;
   Scalar_t l3 = l2 * l;
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t c = (-4*(3+2*l+2*(1+n))*(5+2*l+4*(1+n))*(-21+8*l3*(1+n)*(2+n)*(3+n)+2*l*(2+n)*(3+n)*(-12+(1+n)*(-1+12*(1+n)*(4+n)))+(1+n)*(5+2*(1+n))*(-18+(1+n)*(5+2*(1+n))*(-1+(1+n)*(5+2*(1+n))))+12*l2*(-1+(1+n)*(3+n)*(1+(1+n)*(5+2*(1+n))))));

   Scalar_t norm = this->norm(OrthoId::PolSphEnergy, in, il)/this->wnorm(in+1, il);

   return c/norm;
}

OrthogonalValueD2::Scalar_t OrthogonalValueD2::c3(const int in, const int il) const
{
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t l2 = l * l;
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t c = ((2+n)*(1+2*l+2*(1+n))*(5+2*l+2*(1+n))*(7+2*l+4*(1+n))*(6+4*l2*(3+n)*(3+2*(1+n))+4*l*(3+n)*(4+n)*(1+4*(1+n))+(1+n)*(7+2*(1+n))*(9+2*(1+n)*(7+2*(1+n)))));

   Scalar_t norm = this->norm(OrthoId::PolSphEnergy, in, il)/this->wnorm(in, il);

   return c/norm;
}

OrthogonalValueD2::Scalar_t OrthogonalValueD2::c4(const int in, const int il) const
{
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t c = (-12*(3+2*l+4*(1+n))*(5+2*l+4*(1+n))*(7+2*l+4*(1+n))*(1+2*l*(2+n)+(1+n)*(5+2*(1+n))));

   Scalar_t norm = this->norm(OrthoId::PolSphEnergy, in, il)/this->wnorm(0, il);

   return c/norm;
}

} // namespace Basis
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
