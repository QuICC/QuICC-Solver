/**
 * @file StepStatus.hpp
 * @brief Implementation of */

#ifndef QUICC_TIMESTEP_EXPONENTIAL_STEPSTATUS_HPP
#define QUICC_TIMESTEP_EXPONENTIAL_STEPSTATUS_HPP

// System includes
//
#include <memory>


// Project includes
//
#include "QuICC/Register/Rhs.hpp"
#include "QuICC/Register/Solution.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

struct StepStatus
{
   StepStatus() :
       finished(false),
       rhsId(Register::Rhs::id()),
       rhsCol(1),
      solId(Register::Solution::id()),
      solCol(0),
       fraction(0.0) {};
   StepStatus(bool f, double c) :
      finished(f),
      rhsId(Register::Rhs::id()),
      rhsCol(1),
      solId(Register::Solution::id()),
      solCol(0),
      fraction(c) {};

   bool finished;
   std::size_t rhsId;
   std::size_t rhsCol;
   std::size_t solId;
   std::size_t solCol;
   double fraction;
};

} // namespace Exponential
} // namespace Timestep
} // namespace QuICC

#endif // QUICC_TIMESTEP_EXPONENTIAL_STEPSTATUS_HPP
