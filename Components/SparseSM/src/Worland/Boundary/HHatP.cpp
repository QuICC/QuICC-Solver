/**
 * @file HHatP.cpp
 * @brief Source of the boundary value of the operator
 * H^{+}_l = 16 D^2 + 4(3 lOp + 5) D + lOp (2 lOp + 3)
 */

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/HHatP.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

HHatP::HHatP(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
   const int lBasis) :
    IDerivPoly(alpha, dBeta, lOp, lBasis)
{}

HHatP::HHatP(const Scalar_t alpha, const Scalar_t dBeta, const int l) :
    IDerivPoly(alpha, dBeta, l, l)
{}

HHatP::ACoeff_t HHatP::compute(const int maxN)
{
   const Scalar_t L = this->mLop;
   // 16 D^2 + 4(3 lOp + 5) D + lOp (2 lOp + 3)
   return this->assemble(maxN, MHD_MP(16.0),
      MHD_MP(4.0) * (MHD_MP(3.0) * L + MHD_MP(5.0)),
      L * (MHD_MP(2.0) * L + MHD_MP(3.0)));
}

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
