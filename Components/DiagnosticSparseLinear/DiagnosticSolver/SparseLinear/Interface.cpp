/**
 * @file Interface.cpp
 * @brief Implementation of the sparse linear coordinator
 */

// System includes
//

// Project includes
//
#include "DiagnosticSolver/SparseLinear/Interface.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace SparseLinear {

   Interface::Interface(const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq,
            Pseudospectral::Coordinator& pseudo)
      : ::QuICC::Solver::SparseLinearCoordinatorBase<::QuICC::Solver::SparseLinearSolver,::QuICC::DiagnosticSolver::Interface>()
   {
      this->init(scalEq, vectEq);
   }

   void Interface::solve(const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar, const VectorVariable_map& vectVar)
   {
      // Update the equation input to linear solver
      this->getInput(scalEq, vectEq, scalVar, vectVar);

      // Solve all the linear systems
      this->solveSystems();

      // Transfer timestep output back to equations
      this->transferOutput(scalEq, vectEq);

      // Clear the solver RHS
      this->clearSolvers();
   }

   void Interface::printInfo(std::ostream& stream)
   {
      std::string info = "Sparse";
      this->printInfo(stream, info);
   }

   void Interface::buildSolverMatrix(SharedRealSolverType spSolver, Equations::SharedIEquation spEq, FieldComponents::Spectral::Id comp, const int idx)
   {
      buildLinearSolverMatrixWrapper(spSolver, spEq, comp, idx);
   }

   void Interface::buildSolverMatrix(SharedComplexSolverType spSolver, Equations::SharedIEquation spEq, FieldComponents::Spectral::Id comp, const int idx)
   {
      buildLinearSolverMatrixWrapper(spSolver, spEq, comp, idx);
   }

} // namespace SparseLinear
} // namespace DiagnosticSolver
} // namespace QuICC
