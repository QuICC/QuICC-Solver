/**
 * @file ConstantScaler.hpp
 * @brief This functor rescales each field by a constant
 */

#pragma once

// System includes
//
#include<vector>

// Project includes
//
#include "Types/Typedefs.hpp"
#include "Timestep/Exponential//Functors/IScaler.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

namespace Functors {

/**
 * @brief Rescale each field by a constant
 */
class ConstantScaler: public IScaler
{
   public:
      /* 
       * @brief ctor
       */
      ConstantScaler() = default;

      /* 
       * @brief ctor
       */
      ~ConstantScaler() = default;

      /**
       * @brief Define field scaling range
       */
      void addRange(const double c, const std::size_t start, const std::size_t stop) final;

      /**
       * @brief Multiply by constants
       */
      void mul(Matrix& mat, const std::size_t col) const final;

      /**
       * @brief Divide by constants
       */
      void div(Matrix& mat, const std::size_t col) const final;

      /**
       * @brief Reset scaling ranges
       */
      void reset() final;

   protected:
      /**
       * @brief Rescaling constants
       */
      std::vector<double> mCs;

      /**
       * @brief Position range for each consant
       */
      std::vector<std::pair<std::size_t,std::size_t>> mRanges;
};


} // namespace Functors
} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
