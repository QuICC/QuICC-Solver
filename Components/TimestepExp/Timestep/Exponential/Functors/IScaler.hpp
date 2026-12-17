/**
 * @file IScaler.hpp
 * @brief Base class for scaler functor
 */

#pragma once

// System includes
//
#include<vector>

// Project includes
//
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

namespace Functors {

/**
 * @brief Base class for scaler functor
 */
class IScaler
{
   public:
      /* 
       * @brief ctor
       */
      IScaler() = default;

      /* 
       * @brief ctor
       */
      ~IScaler() = default;

      /**
       * @brief Define field scaling range
       */
      virtual void addRange(const double c, const std::size_t start, const std::size_t stop) = 0;

      /**
       * @brief Update scaling
       */
      virtual void update(Matrix& mat, const std::size_t col) = 0;

      /**
       * @brief Multiply by constants
       */
      virtual void mul(Matrix& mat, const std::size_t col) const = 0;

      /**
       * @brief Divide by constants
       */
      virtual void div(Matrix& mat, const std::size_t col) const = 0;

      /**
       * @brief Reset ranges
       */
      virtual void reset() = 0;

   private:
};


} // namespace Functors
} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
