/**
 * @file I2D2pDiags.cpp
 * @brief Source of the implementation of the full sphere Worland I2D2pDiags
 * sparse operator
 *
 * Diagonal bodies generated from the in-tree pyquicc recurrence generator
 * (docs/agent/tools/genradops.py); see docs/plans/spheroidal-heat-eq-radial-ops.md.
 * l+2 coupling -> normalizeDiag third arg = 2. Scalar (temperature) op: l=0-live
 * in the backend, no correctQ1/zeroLast (TRUNCATE_QI=OFF).
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "QuICC/SparseSM/Worland/Chebyshev/I2D2pDiags.hpp"
#include "Types/Internal/Literals.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Chebyshev {

using namespace Internal::Literals;

I2D2pDiags::I2D2pDiags(const Scalar_t alpha, const int l, const int q) :
    QuICC::SparseSM::Worland::I2D2pDiags(alpha, MHD_MP(-0.5), l, q)
{
   if (q > 0)
   {
      throw std::logic_error(
         "I2D2p: truncation (q>0) not supported - build with TRUNCATE_QI=OFF");
   }
}

I2D2pDiags::ACoeff_t I2D2pDiags::d_2(const ACoeff_t& n) const
{
   ACoeff_t val;
   val = 4.0_mp*(2.0_mp*l<1>() + 2.0_mp*n - 1.0_mp)*(2.0_mp*l<1>() + 2.0_mp*n + 1.0_mp)/((l<1>() + 2.0_mp*n - 2.0_mp)*(l<1>() + 2.0_mp*n - 1.0_mp));
   return this->normalizeDiag(n, -2, 2) * val;
}

I2D2pDiags::ACoeff_t I2D2pDiags::d_1(const ACoeff_t& n) const
{
   ACoeff_t val;
   val = 4.0_mp*(2.0_mp*n - 1.0_mp)*(2.0_mp*l<1>() + 2.0_mp*n + 1.0_mp)*(2.0_mp*l<1>() + 2.0_mp*n + 1.0_mp)/((l<1>() + n)*(l<1>() + 2.0_mp*n - 1.0_mp)*(l<1>() + 2.0_mp*n + 1.0_mp));
   return this->normalizeDiag(n, -1, 2) * val;
}

I2D2pDiags::ACoeff_t I2D2pDiags::d0(const ACoeff_t& n) const
{
   ACoeff_t val;
   val = (2.0_mp*n - 1.0_mp)*(2.0_mp*n + 1.0_mp)*(2.0_mp*l<1>() + 2.0_mp*n + 1.0_mp)*(2.0_mp*l<1>() + 2.0_mp*n + 3.0_mp)/((l<1>() + n)*(l<1>() + n + 1.0_mp)*(l<1>() + 2.0_mp*n + 1.0_mp)*(l<1>() + 2.0_mp*n + 2.0_mp));
   return this->normalizeDiag(n, 0, 2) * val;
}

} // namespace Chebyshev
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
