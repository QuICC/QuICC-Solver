/**
 * @file IDerivPoly.cpp
 * @brief Source of the shared stress-free radial boundary assembler
 * (A D^2 + B D + C, D = d/dx at x = 1).
 */

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/IDerivPoly.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

IDerivPoly::IDerivPoly(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
   const int lBasis) :
    ICondition(alpha, dBeta, lBasis, 0),
    mLop(static_cast<Scalar_t>(lOp)),
    mBCk0(alpha, dBeta, lBasis),
    mBCk1(alpha, dBeta, lBasis + 1),
    mBCk2(alpha, dBeta, lBasis + 2)
{}

IDerivPoly::ACoeff_t IDerivPoly::assemble(const int maxN, const Scalar_t A,
   const Scalar_t B, const Scalar_t C)
{
   auto ab1 = this->alpha() + this->beta(this->l()) + MHD_MP(1.0);
   auto ab2 = this->alpha() + this->beta(this->l()) + MHD_MP(2.0);

   ACoeff_t val = ACoeff_t::Zero(maxN + 1);

   // A D^2  ->  (A/4) (ab1+n)(ab2+n) Value@(l+2)
   if (maxN > 2)
   {
      ACoeff_t n = (ACoeffI::LinSpaced(maxN - 1, 2, maxN)).cast<Scalar_t>();
      auto bcVal = this->mBCk2.compute(maxN - 2, 2, false);
      val.bottomRows(maxN - 1) +=
         (A / MHD_MP(4.0)) * (ab1 + n) * (ab2 + n) * bcVal;
   }

   // B D  ->  (B/2) (ab1+n) Value@(l+1)
   if (maxN > 0)
   {
      ACoeff_t n = (ACoeffI::LinSpaced(maxN, 1, maxN)).cast<Scalar_t>();
      auto bcVal = this->mBCk1.compute(maxN - 1, 1, false);
      val.bottomRows(maxN) += (B / MHD_MP(2.0)) * (ab1 + n) * bcVal;
   }

   // C  ->  C Value@l
   {
      auto bcVal = this->mBCk0.compute(maxN, 0, false);
      val += C * bcVal;
   }

   ACoeff_t n = (ACoeffI::LinSpaced(maxN + 1, 0, maxN)).cast<Scalar_t>();
   return this->invnorm(n) * val;
}

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
