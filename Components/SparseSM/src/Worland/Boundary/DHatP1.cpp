/**
 * @file DHatP1.cpp
 * @brief Source of the boundary value of the raising derivative operator
 * D^{+1}_l = 4 D + (2 lOp + 3)
 */

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/DHatP1.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

DHatP1::DHatP1(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
   const int lBasis) :
    IDerivPoly(alpha, dBeta, lOp, lBasis)
{}

DHatP1::DHatP1(const Scalar_t alpha, const Scalar_t dBeta, const int l) :
    IDerivPoly(alpha, dBeta, l, l)
{}

DHatP1::ACoeff_t DHatP1::compute(const int maxN)
{
   const Scalar_t L = this->mLop;
   // 4 D + (2 lOp + 3)
   return this->assemble(maxN, MHD_MP(0.0), MHD_MP(4.0),
      MHD_MP(2.0) * L + MHD_MP(3.0));
}

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
