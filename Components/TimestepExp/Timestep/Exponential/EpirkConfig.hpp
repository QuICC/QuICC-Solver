/**
 * @file EpirkConfig.hpp
 * @brief Configuration for EpirkTimestepper
 */

#pragma once

// System includes
//

// Project includes
//

namespace QuICC {
namespace Timestep {
namespace Exponential {

//
// Tags
//

struct EpirkConfig
{
   /**
    * @brief constructor
    */
   EpirkConfig();

   /**
    * @brief dtor
    */
   virtual ~EpirkConfig() = default;

   /**
    * @brief Krylov convergence tolerance
    */
   double krylovTol;

   /**
    * @brief Krylov orthogonalization order
    */
   int krylovOrder;

   /**
    * @brief Phi convergence tolerance
    */
   double phiTol;

   /**
    * @brief Phi delta
    */
   double phiDelta;

   /**
    * @brief Phi minimum size of Krylov subspace
    */
   int phiMmin;

   /**
    * @brief Phi maximum size of Krylov subspace
    */
   int phiMmax;
};

} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
