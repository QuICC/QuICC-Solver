/**
 * @file IBasisOperator.cpp
 * @brief Source of the implementation of generic dense stencil operator
 */

// System includes
//
#include <cassert>

// Project includes
//
#include "DenseSM/Worland/Basis/IBasisOperator.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Basis {

IBasisOperator::IBasisOperator(const int l, const OrthoId id, const Scalar_t c) :
    mL(l), mOId(id), mC(c)
{
}

} // namespace Basis
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
