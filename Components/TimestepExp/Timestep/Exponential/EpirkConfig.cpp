/**
 * @file EpirkConfig.cpp
 * @brief Implementation of EPIRK timestepper config
 */

// System includes
//

// Project includes
//
#include "Timestep/Exponential/EpirkConfig.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

// Scheme requires 1 substep
EpirkConfig::EpirkConfig() :
    krylovTol(1e-12),
    krylovOrder(128),
    phiTol(1e-12),
    phiDelta(1.4),
    phiMmin(10),
    phiMmax(128)
{}

} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
