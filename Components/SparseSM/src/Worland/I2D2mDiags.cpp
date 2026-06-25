/**
 * @file I2D2mDiags.cpp
 * @brief Source of the implementation of the full sphere Worland I2D2mDiags
 * sparse operator
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "QuICC/SparseSM/Worland/I2D2mDiags.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

I2D2mDiags::I2D2mDiags(const Scalar_t alpha, const Scalar_t dBeta, const int l,
   const int q) :
    IDiags(alpha, dBeta, l, q)
{}

} // namespace Worland
} // namespace SparseSM
} // namespace QuICC
