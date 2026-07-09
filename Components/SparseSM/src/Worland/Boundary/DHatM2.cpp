/**
 * @file DHatM2.cpp
 * @brief Source of the boundary value of the lowering derivative operator
 * D^{-2}_l = 16 D^2
 */

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/DHatM2.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

DHatM2::DHatM2(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
   const int lBasis) :
    IDerivPoly(alpha, dBeta, lOp, lBasis)
{}

DHatM2::DHatM2(const Scalar_t alpha, const Scalar_t dBeta, const int l) :
    IDerivPoly(alpha, dBeta, l, l)
{}

DHatM2::ACoeff_t DHatM2::compute(const int maxN)
{
   // 16 D^2
   return this->assemble(maxN, MHD_MP(16.0), MHD_MP(0.0), MHD_MP(0.0));
}

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
