/**
 * @file Coordinator.cpp
 * @brief Implementation of the timestep coordinator
 */

// System includes
//

// Project includes
//
#include "QuICC/DiagnosticSolver/Coordinator.hpp"
#include "DiagnosticSolver/SparseLinear/Factory.hpp"
#include "DiagnosticSolver/InviscidCoriolis/Factory.hpp"

namespace QuICC {

namespace DiagnosticSolver {

   void Coordinator::getExplicitInput(const std::size_t opId, const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar, const VectorVariable_map& vectVar)
   {
      this->mpImpl->getExplicitInput(opId, scalEq, vectEq, scalVar, vectVar);
   }

   void Coordinator::solve(const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar, const VectorVariable_map& vectVar)
   {
      this->mpImpl->solve(scalEq, vectEq, scalVar, vectVar);
   }

   void Coordinator::init(const std::size_t schemeId, const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, Pseudospectral::Coordinator& pseudo)
   {
      // Try SparseLineraSolver
      if(!this->mpImpl)
      {
         this->mpImpl = SparseLinear::makeInterface(schemeId, scalEq, vectEq, pseudo);
      }

      // Try InviscidCoriolis
      if(!this->mpImpl)
      {
         this->mpImpl = InviscidCoriolis::makeInterface(schemeId, scalEq, vectEq, pseudo);
      }

      // No interface was created
      if(!this->mpImpl)
      {
         throw std::logic_error("Unknown timestepping scheme requested");
      }
   }

   void Coordinator::setSolveTime(const std::size_t timeId)
   {
      this->mpImpl->setSolveTime(timeId);
   }

   void Coordinator::printInfo(std::ostream& stream)
   {
      this->mpImpl->printInfo(stream);
   }
} // namespace DiagnosticSolver
} // namespace QuICC
