/**
 * @file ThetaHatP.cpp
 * @brief Source of the boundary value of the composite operator
 * Theta^{+}_l = 16 D^2 + 12(lOp + 2) D + (lOp + 1)(2 lOp + 3)
 */

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/ThetaHatP.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

ThetaHatP::ThetaHatP(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
   const int lBasis) :
    IDerivPoly(alpha, dBeta, lOp, lBasis)
{}

ThetaHatP::ThetaHatP(const Scalar_t alpha, const Scalar_t dBeta, const int l) :
    IDerivPoly(alpha, dBeta, l, l)
{}

ThetaHatP::ACoeff_t ThetaHatP::compute(const int maxN)
{
   const Scalar_t L = this->mLop;
   // 16 D^2 + 12(lOp + 2) D + (lOp + 1)(2 lOp + 3)
   return this->assemble(maxN, MHD_MP(16.0),
      MHD_MP(12.0) * (L + MHD_MP(2.0)),
      (L + MHD_MP(1.0)) * (MHD_MP(2.0) * L + MHD_MP(3.0)));
}

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
