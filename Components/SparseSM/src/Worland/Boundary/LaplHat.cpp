/**
 * @file LaplHat.cpp
 * @brief Source of the boundary value of the full degree-l Laplacian
 * nablaHat^2_l = 16 D^2 + 4(2 lOp + 3) D
 */

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/LaplHat.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

LaplHat::LaplHat(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
   const int lBasis) :
    IDerivPoly(alpha, dBeta, lOp, lBasis)
{}

LaplHat::LaplHat(const Scalar_t alpha, const Scalar_t dBeta, const int l) :
    IDerivPoly(alpha, dBeta, l, l)
{}

LaplHat::ACoeff_t LaplHat::compute(const int maxN)
{
   const Scalar_t L = this->mLop;
   // 16 D^2 + 4(2 lOp + 3) D
   return this->assemble(maxN, MHD_MP(16.0),
      MHD_MP(4.0) * (MHD_MP(2.0) * L + MHD_MP(3.0)), MHD_MP(0.0));
}

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
