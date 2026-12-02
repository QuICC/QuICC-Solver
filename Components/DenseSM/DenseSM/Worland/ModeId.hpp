/**
 * @file ModeId.hpp
 * @brief Enums for operating modes of dense operators
 */

#ifndef QUICC_DENSESM_WORLAND_MODEID_HPP
#define QUICC_DENSESM_WORLAND_MODEID_HPP

// System includes
//
#include <memory>

// Project includes
//

namespace QuICC {

namespace DenseSM {

namespace Worland {

enum class ModeId: std::size_t {
   Worland = 0,
   GalerkinWorland,
   Galerkin,
};

} // namespace Worland
} // namespace DenseSM
} // namespace QuICC

#endif // QUICC_DENSESM_WORLAND_MODEID_HPP
