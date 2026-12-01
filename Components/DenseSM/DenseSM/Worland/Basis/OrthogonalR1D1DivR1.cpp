/**
 * @file OrthogonalR1D1DivR1.cpp
 * @brief Source of the implementation of orthogonal Galerkin basis for r D 1/r boundary condition
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/Basis/OrthogonalR1D1DivR1.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Basis {

OrthogonalR1D1DivR1::Scalar_t OrthogonalR1D1DivR1::basisAlpha(const OrthoId id)
{
   Scalar_t a;
   switch(id)
   {
      case OrthoId::TorSphEnergy:
         a = Scalar_t(2);
         break;
      default:
         throw std::logic_error("Unsupported orthogonalization");
         break;
   };


   return a;
}

OrthogonalR1D1DivR1::Scalar_t OrthogonalR1D1DivR1::basisDBeta(const OrthoId id)
{
   Scalar_t b(0.5);

   return b;
}

OrthogonalR1D1DivR1::OrthogonalR1D1DivR1(const int l, const OrthoId oId, const Scalar_t c) :
    IBasisOperator(l, oId, c)
{
}

void OrthogonalR1D1DivR1::basis(Internal::Matrix& mat, const Internal::Array& igrid, const Internal::Array& iweights) const
{
   namespace ev = Polynomial::Worland::Evaluator;
   Polynomial::Worland::Wnl bW(basisAlpha(this->mOId), basisDBeta(this->mOId));

   if(this->mOId == OrthoId::TorSphEnergy)
   {
      Internal::Matrix tmp(igrid.size(), mat.cols()+1);
      bW.compute<Internal::MHDFloat>(tmp, tmp.cols(), this->mL, igrid,
         iweights, ev::Set());

      // Build linear combination
      if(this->mL == 1)
      {
         Scalar_t norm = this->norm(OrthoId::TorSphEnergy, 0, this->mL);
         mat.col(0) = tmp.col(0)*wnorm(0,this->mL)/norm;
      }
      else
      {
         mat.col(0) = c1(0, this->mL)*tmp.col(1) + c2(0, this->mL)*tmp.col(0);
      }
      for(int i = 1; i < mat.cols(); i++)
      {
         mat.col(i) = c1(i, this->mL)*tmp.col(i+1) + c2(i, this->mL)*tmp.col(i) + c3(i, this->mL)*tmp.col(i-1);
      }
   }
}

OrthogonalR1D1DivR1::Scalar_t OrthogonalR1D1DivR1::wnorm(const int in, const int il) const
{
   Scalar_t n = static_cast<Scalar_t>(in);
   Scalar_t l = static_cast<Scalar_t>(il);
   Scalar_t c;

   if(in == 0)
   {
      c = 8./((7 + 2*l)*(3 + 2*l)*(5 + 2*l));
   }
   else
   {
      c = (4*(n+1)*(n+2))/((7 + 2*l + 4*n)*(3 + 2*l + 2*n)*(5 + 2*n + 2*l));
   
   }

   return Internal::Math::sqrt(c);
}

OrthogonalR1D1DivR1::Scalar_t OrthogonalR1D1DivR1::norm(const OrthoId id, const int in, const int il) const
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
      if(il == 1)
      {
         switch(id)
         {
            case OrthoId::TorSphEnergy:
               c = l*(l + 1)/5.;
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
            case OrthoId::TorSphEnergy:
               c = (l*(l+1)*36*Internal::Math::pow(-1+l,2)*(5+2*l)*(7+2*l)*Internal::Math::pow(9+2*l,2)*(23+30*l+10*l2)/(3+2*l));
               break;
            default:
               throw std::logic_error("Unsupported orthogonalization");
               break;
         };
      }
   }
   else
   {
      switch(id)
      {
         case OrthoId::TorSphEnergy:
            c = (l*(l+1)*Internal::Math::pow(5+4*n+2*l,2)*(7+4*n+2*l)*Internal::Math::pow(9+4*n+2*l,2))*((1+n)*(2+n)*(6-12*l+6*l2-25*n+30*l*n+16*l2*n+40*n2+56*l*n2+8*l2*n2+40*n3+16*l*n3+8*n4)*(69+90*l+30*l2+207*n+190*l*n+32*l2*n+208*n2+104*l*n2+8*l2*n2+72*n3+16*l*n3+8*n4)/((3+2*n+2*l)*(5+2*n+2*l)));
            
            break;
         default:
            throw std::logic_error("Unsupported orthogonalization");
            break;
      };
   }

   return Internal::Math::sqrt(c);
}

OrthogonalR1D1DivR1::Scalar_t OrthogonalR1D1DivR1::c1(const int in, const int il) const
{
   const Scalar_t l = static_cast<Scalar_t>(il);
   const Scalar_t l2 = l*l;
   const Scalar_t n = static_cast<Scalar_t>(in);
   const Scalar_t n2 = n*n;
   const Scalar_t n3 = n2*n;
   const Scalar_t n4 = n2*n2;
   const Scalar_t c = ((1+n)*(7+2*l+2*n)*(5+2*l+4*n)*(6-25*n+40*n2+40*n3+8*n4+2*l2*(3+8*n+4*n2)+2*l*(-6+15*n+28*n2+8*n3)));

   Scalar_t norm = this->norm(OrthoId::TorSphEnergy, in, il)/this->wnorm(in+1, il);

   return c/norm;
}

OrthogonalR1D1DivR1::Scalar_t OrthogonalR1D1DivR1::c2(const int in, const int il) const
{
   const Scalar_t l = static_cast<Scalar_t>(il);
   const Scalar_t l2 = l*l; 
   const Scalar_t l3 = l2*l; 
   const Scalar_t n = static_cast<Scalar_t>(in);
   const Scalar_t n2 = n*n;
   const Scalar_t n3 = n2*n;
   const Scalar_t n4 = n2*n2;
   const Scalar_t n5 = n3*n2;
   const Scalar_t n6 = n3*n3;

   Scalar_t c = (-2*(7+2*l+4*n)*(2*l3*(15+46*n+36*n2+8*n3)+l2*(81+498*n+660*n2+312*n3+48*n4)+l*(-21+628*n+1506*n2+1220*n3+408*n4+48*n5)+2*(-45+21*n+398*n2+567*n3+326*n4+84*n5+8*n6)));

   Scalar_t norm = this->norm(OrthoId::TorSphEnergy, in, il)/this->wnorm(in, il);

   return c/norm;
}

OrthogonalR1D1DivR1::Scalar_t OrthogonalR1D1DivR1::c3(const int in, const int il) const
{
   const Scalar_t l = static_cast<Scalar_t>(il);
   const Scalar_t l2 = l*l; 
   const Scalar_t l3 = l2*l; 
   const Scalar_t n = static_cast<Scalar_t>(in);
   const Scalar_t n2 = n*n;
   const Scalar_t n3 = n2*n;
   const Scalar_t n4 = n2*n2;
   Scalar_t c = ((2+n)*(1+2*l+2*n)*(9+2*l+4*n)*(69+207*n+208*n2+72*n3+8*n4+l2*(30+32*n+8*n2)+2*l*(45+95*n+52*n2+8*n3)));

   Scalar_t norm = this->norm(OrthoId::TorSphEnergy, in, il)/this->wnorm(in-1, il);

   return c/norm;
}

} // namespace Basis
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
