/**
 * @file ExpSrRk4.cpp
 * @brief Implementation of a stiffness resililent exponential Runge-Kutta scheme of
 * order 3 (classical order 4)
 */

// System includes
//

// Project includes
//
#include "Timestep/Exponential/ExpSrRk4.hpp"
#include "QuICC/Timestep/Id/ExpSrRk4.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

// Scheme ID
std::size_t ExpSrRk4::id() const
{
   return Id::ExpSrRk4::id();
}

// Scheme requires 1 substep
int ExpSrRk4::steps() const
{
   return 3;
}

// Scheme accuracy order
int ExpSrRk4::order() const
{
   return 4;
}

// Scheme max phi order
int ExpSrRk4::maxPhiOrder() const
{
   return 4;
}

// Scheme has embedded lower order scheme?
bool ExpSrRk4::hasEmbedded() const
{
   return false;
}

// Name of the scheme
std::string ExpSrRk4::name() const
{
   return Id::ExpSrRk4().tag();
}

double ExpSrRk4::c(const int i) const
{
   double val = 0;
   if(i == 1)
   {
      val = (10. - std::sqrt(10.))/15.;
   }
   else if(i == 2)
   {
      val = (10. + std::sqrt(10.))/15.;
   }
   else
   {
      throw std::logic_error("Requested c constant does not exist");
   }

   return val;
}

double ExpSrRk4::alpha(const int i, const int j) const
{
   assert(i == 3 || i == 4);
   assert(j == 1 || j == 2);

   double val = 0;
   if(i == 3)
   {
      if(j == 1)
      {
         val = (155.0 + 65.*std::sqrt(10.))/18.;
      }
      else if(j == 2)
      {
         val = (155.0 - 65.*std::sqrt(10.))/18.;
      }
   }
   else if(i == 4)
   {
      if(j == 1)
      {
         val = (-100.0 - 55.*std::sqrt(10.))/4.;
      }
      else if(j == 2)
      {
         val = (-100.0 + 55.*std::sqrt(10.))/4.;
      }
   }

   return val;
}


} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
