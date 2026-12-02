/**
 * @file ExpEuler.cpp
 * @brief Implementation of an exponential Euler scheme of
 * order 1
 */

// System includes
//

// Project includes
//
#include "Timestep/Exponential/ExpEuler.hpp"
#include "QuICC/Timestep/Id/ExpEuler.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

// Scheme ID
std::size_t ExpEuler::id() const
{
   return Id::ExpEuler::id();
}

// Scheme requires 1 substep
int ExpEuler::steps() const
{
   return 1;
}

// Scheme accuracy order
int ExpEuler::order() const
{
   return 2;
}

// Scheme max Phi order
int ExpEuler::maxPhiOrder() const
{
   return 1;
}

// Scheme has embedded lower order scheme?
bool ExpEuler::hasEmbedded() const
{
   return false;
}

// Name of the scheme
std::string ExpEuler::name() const
{
   return Id::ExpEuler().tag();
}

double ExpEuler::c(const int i) const
{
   return 1.0;
}

double ExpEuler::alpha(const int i, const int j) const
{
   return 1.0;
}

} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
