/**
 * @file DHatM1.cpp
 * @brief Source of the boundary value of the lowering derivative operator
 * D^{-1}_l = 4 D
 */

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/DHatM1.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

DHatM1::DHatM1(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
   const int lBasis) :
    IDerivPoly(alpha, dBeta, lOp, lBasis)
{}

DHatM1::DHatM1(const Scalar_t alpha, const Scalar_t dBeta, const int l) :
    IDerivPoly(alpha, dBeta, l, l)
{}

DHatM1::ACoeff_t DHatM1::compute(const int maxN)
{
   // 4 D
   return this->assemble(maxN, MHD_MP(0.0), MHD_MP(4.0), MHD_MP(0.0));
}

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
