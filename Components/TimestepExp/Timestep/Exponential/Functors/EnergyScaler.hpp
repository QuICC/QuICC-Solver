/**
 * @file ConstantScaler.hpp
 * @brief This functor rescales each field by the field energy
 */

#pragma once

// System includes
//

// Project includes
//
#include "Types/Typedefs.hpp"
#include "Timestep/Exponential//Functors/ConstantScaler.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

namespace Functors {

/**
 * @brief Rescale each field by a constant
 */
class EnergyScaler: public ConstantScaler
{
   public:
      /* 
       * @brief ctor
       */
      EnergyScaler() = default;

      /* 
       * @brief ctor
       */
      ~EnergyScaler() = default;

      /**
       * @brief Multiply by constants
       */
      void update(Matrix& mat, const std::size_t col) final;

   private:
};


} // namespace Functors
} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
