/**
 * @file Interface.hpp
 * @brief Implementation of a general sparse linear solver coordinator
 */

#ifndef QUICC_DIAGNOSTICSOLVER_SPARSELINEAR_INTERFACE_HPP
#define QUICC_DIAGNOSTICSOLVER_SPARSELINEAR_INTERFACE_HPP

// System includes
//
#include <memory>

// Project includes
//
#include "QuICC/Debug/DebuggerMacro.h"
#include "QuICC/ModelOperator/ImplicitLinear.hpp"
#include "QuICC/ModelOperator/Boundary.hpp"
#include "QuICC/ModelOperatorBoundary/SolverHasBc.hpp"
#include "QuICC/ModelOperatorBoundary/SolverNoTau.hpp"
#include "QuICC/SparseSolvers/SparseLinearCoordinatorBase.hpp"
#include "QuICC/SparseSolvers/SparseLinearSolver.hpp"
#include "QuICC/DiagnosticSolver/Interface.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace SparseLinear {

   /**
    * @brief Implementation of general sparse linear solver coordinator
    */
   class Interface: public ::QuICC::Solver::SparseLinearCoordinatorBase<::QuICC::Solver::SparseLinearSolver,::QuICC::DiagnosticSolver::Interface>
   {
      public:
         /// Typedef for a shared scalar equation range
         typedef typename ::QuICC::DiagnosticSolver::Interface::ScalarEquation_range  ScalarEquation_range;

         /// Typedef for a shared vector equation range
         typedef typename ::QuICC::DiagnosticSolver::Interface::VectorEquation_range  VectorEquation_range;

         /// Typedef for a shared scalar variable map
         typedef typename ::QuICC::DiagnosticSolver::Interface::ScalarVariable_map  ScalarVariable_map;

         /// Typedef for a shared vector variable map
         typedef typename ::QuICC::DiagnosticSolver::Interface::VectorVariable_map  VectorVariable_map;

         /// Typedef for a shared real operator solver
         typedef typename ::QuICC::Solver::SparseLinearCoordinatorBase<::QuICC::Solver::SparseLinearSolver,::QuICC::DiagnosticSolver::Interface>::SharedRealSolverType  SharedRealSolverType;

         /// Typedef for a shared complex operator solver
         typedef typename ::QuICC::Solver::SparseLinearCoordinatorBase<::QuICC::Solver::SparseLinearSolver,::QuICC::DiagnosticSolver::Interface>::SharedComplexSolverType  SharedComplexSolverType;

         /**
          * @brief Constructor
          * @param time    Initial time value
          * @param cfl     Initial CFL timestep
          * @param error   Max error allowed during timestep
          * @param scalEq  Shared scalar equations
          * @param vectEq  Shared vector equations
          */
         Interface(const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq,
            Pseudospectral::Coordinator& pseudo);

         /**
          * @brief Destructor
          */
         virtual ~Interface() = default;

         /**
          * @brief Solve the equations
          *
          * @param scalEq Shared scalar equations
          * @param vectEq Shared vector equations
          * @param scalVar Shared scalar variables
          * @param vectVar Shared vector variables
          */
         void solve(const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar, const VectorVariable_map& vectVar);

         /**
          * @brief Print diagnostic solver information to stream
          *
          * @param stream  Output stream
          */
         virtual void printInfo(std::ostream& stream);

      protected:
         using ::QuICC::DiagnosticSolver::Interface::printInfo;

         /**
          * @brief Build the real operator, complex field solver matrix
          *
          * @param spSolver   Shared sparse real solver
          * @param spEq       Shared pointer to equation
          * @param comp       Field component
          * @param idx        Matrix index
          */
         virtual void buildSolverMatrix(SharedRealSolverType spSolver, Equations::SharedIEquation spEq, FieldComponents::Spectral::Id comp, const int idx);

         /**
          * @brief Build the complex operator, complex field solver matrix
          *
          * @param spSolver   Shared sparse real solver
          * @param spEq       Shared pointer to equation
          * @param comp       Field component
          * @param idx        Matrix index
          */
         virtual void buildSolverMatrix(SharedComplexSolverType spSolver, Equations::SharedIEquation spEq, FieldComponents::Spectral::Id comp, const int idx);

      private:
   };

   /**
    * @brief Generic implementation to build solver matrices
    */
   template <typename TSolver> void buildLinearSolverMatrixWrapper(std::shared_ptr<TSolver > spSolver, Equations::SharedIEquation spEq, FieldComponents::Spectral::Id comp, const int idx);

   //
   //
   //

   template <typename TSolver> void buildLinearSolverMatrixWrapper(std::shared_ptr<TSolver > spSolver, Equations::SharedIEquation spEq, FieldComponents::Spectral::Id comp, const int idx)
   {
      std::map<std::size_t, DecoupledZSparse> ops;

      // Get model's linear operator with tau lines
      DebuggerMacro_msg("building " + ModelOperator::Coordinator::tag(ModelOperator::ImplicitLinear::id()) + " matrix", 3);
      ops.insert(std::make_pair(ModelOperator::ImplicitLinear::id(), DecoupledZSparse()));
      spEq->buildModelMatrix(ops.find(ModelOperator::ImplicitLinear::id())->second, ModelOperator::ImplicitLinear::id(), comp, idx, ModelOperatorBoundary::SolverNoTau::id());
      DebuggerMacro_msg("... done", 3);
      // Compute model's tau line boundary operator
      DebuggerMacro_msg("building " + ModelOperator::Coordinator::tag(ModelOperator::Boundary::id()) + " matrix", 3);
      ops.insert(std::make_pair(ModelOperator::Boundary::id(), DecoupledZSparse()));
      spEq->buildModelMatrix(ops.find(ModelOperator::Boundary::id())->second, ModelOperator::Boundary::id(), comp, idx, ModelOperatorBoundary::SolverHasBc::id());
      DebuggerMacro_msg("... done", 3);

      DebuggerMacro_msg("building solver operators", 3);
      spSolver->buildOperators(idx, ops, spEq->couplingInfo(comp).systemN(idx));
      DebuggerMacro_msg("... done", 3);

      // Solver is initialized
      spSolver->setInitialized();
   }
} // namespace SparseLinear
} // namespace DiagnoaticSolver
} // namespace QuICC

#endif // QUICC_DIAGNOSTICSOLVER_SPARSELINEAR_INTERFACE_HPP
