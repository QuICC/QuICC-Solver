/**
 * @file ExpSrRk3.cpp
 * @brief Implementation of a stiffness resililent exponential Runge-Kutta scheme of
 * order 3 (classical order 4)
 */

// System includes
//

// Project includes
//
#include "Timestep/Exponential/ExpSrRk3.hpp"
#include "QuICC/Timestep/Id/ExpSrRk3.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

// Scheme ID
std::size_t ExpSrRk3::id() const
{
   return Id::ExpSrRk3::id();
}

// Scheme requires 1 substep
int ExpSrRk3::steps() const
{
   return 2;
}

// Scheme accuracy order
int ExpSrRk3::order() const
{
   return 3;
}

// Scheme max phi order
int ExpSrRk3::maxPhiOrder() const
{
   return 3;
}

// Scheme has embedded lower order scheme?
bool ExpSrRk3::hasEmbedded() const
{
   return false;
}

// Name of the scheme
std::string ExpSrRk3::name() const
{
   return Id::ExpSrRk3().tag();
}

double ExpSrRk3::c(const int i) const
{
   assert(i == 1);

   double val = 3./4.;
   return val;
}

double ExpSrRk3::alpha(const int i, const int j) const
{
   assert(i == 3);
   assert(j == 1);

   double val = 32./9.;
   return val;
}


} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
