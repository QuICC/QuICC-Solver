/**
 * @file OrthogonalId.hpp
 * @brief Enumeration of orthogonality types
 */

#ifndef QUICC_DENSESM_WORLAND_BASIS_ORTHOGONALID_HPP
#define QUICC_DENSESM_WORLAND_BASIS_ORTHOGONALID_HPP

// System includes
//
#include <memory>

// Project includes
//

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Basis {

enum class OrthoId: std::size_t {
   TorSphEnergy = 0,
   PolSphEnergy,
   ScaSphEnergy,
   Lapl2SphEnergy
};

} // namespace Basis
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC

#endif // QUICC_DENSESM_WORLAND_BASIS_ORTHOGONALID_HPP
