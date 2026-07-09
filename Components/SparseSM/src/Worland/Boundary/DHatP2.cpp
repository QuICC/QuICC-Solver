/**
 * @file DHatP2.cpp
 * @brief Source of the boundary value of the raising derivative operator
 * D^{+2}_l = 16 D^2 + 8(2 lOp + 5) D + (2 lOp + 3)(2 lOp + 5)
 */

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/DHatP2.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

DHatP2::DHatP2(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
   const int lBasis) :
    IDerivPoly(alpha, dBeta, lOp, lBasis)
{}

DHatP2::DHatP2(const Scalar_t alpha, const Scalar_t dBeta, const int l) :
    IDerivPoly(alpha, dBeta, l, l)
{}

DHatP2::ACoeff_t DHatP2::compute(const int maxN)
{
   const Scalar_t L = this->mLop;
   // 16 D^2 + 8(2 lOp + 5) D + (2 lOp + 3)(2 lOp + 5)
   return this->assemble(maxN, MHD_MP(16.0),
      MHD_MP(8.0) * (MHD_MP(2.0) * L + MHD_MP(5.0)),
      (MHD_MP(2.0) * L + MHD_MP(3.0)) * (MHD_MP(2.0) * L + MHD_MP(5.0)));
}

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
