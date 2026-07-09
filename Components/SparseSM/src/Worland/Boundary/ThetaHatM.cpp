/**
 * @file ThetaHatM.cpp
 * @brief Source of the boundary value of the composite operator
 * Theta^{-}_l = 16 D^2 + 4(lOp + 1) D
 */

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/ThetaHatM.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

ThetaHatM::ThetaHatM(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
   const int lBasis) :
    IDerivPoly(alpha, dBeta, lOp, lBasis)
{}

ThetaHatM::ThetaHatM(const Scalar_t alpha, const Scalar_t dBeta, const int l) :
    IDerivPoly(alpha, dBeta, l, l)
{}

ThetaHatM::ACoeff_t ThetaHatM::compute(const int maxN)
{
   const Scalar_t L = this->mLop;
   // 16 D^2 + 4(lOp + 1) D
   return this->assemble(maxN, MHD_MP(16.0), MHD_MP(4.0) * (L + MHD_MP(1.0)),
      MHD_MP(0.0));
}

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
