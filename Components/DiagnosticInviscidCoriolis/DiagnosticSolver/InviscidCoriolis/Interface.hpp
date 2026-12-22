/**
 * @file Interface.hpp
 * @brief Implementation of a general sparse linear solver coordinator
 */

#ifndef QUICC_DIAGNOSTICSOLVER_INVISCIDCORIOLIS_INTERFACE_HPP
#define QUICC_DIAGNOSTICSOLVER_INVISCIDCORIOLIS_INTERFACE_HPP

// System includes
//
#include <memory>

// Project includes
//
#include "DiagnosticSolver/InviscidCoriolis/DiagnosticInfo.hpp"
#include "DiagnosticSolver/InviscidCoriolis/InviscidCoordinator.hpp"
#include "Memory/Cpu/NewDelete.hpp"
#include "Memory/Memory.hpp"
#include "Memory/MemoryResource.hpp"
#include "QuICC/Debug/DebuggerMacro.h"
#include "QuICC/DiagnosticSolver/Interface.hpp"
#include "QuICC/Equations/CouplingInformation.hpp"
#include "QuICC/ModelOperator/Boundary.hpp"
#include "QuICC/ModelOperator/ImplicitLinear.hpp"
#include "QuICC/ModelOperatorBoundary/SolverHasBc.hpp"
#include "QuICC/ModelOperatorBoundary/SolverNoTau.hpp"
#include "QuICC/Pseudospectral/Coordinator.hpp"
#include "QuICC/SparseSolvers/TransposeCoordinator.hpp"
#include "View/ViewDense.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace InviscidCoriolis {

/**
 * @brief Implementation of general sparse linear solver coordinator
 */
class Interface : public DiagnosticSolver::Interface
{
public:
   /// Typedef for coordinator
   typedef InviscidCoordinator SolverCoordinator;

   /**
    * @brief Constructor
    * @param time    Initial time value
    * @param cfl     Initial CFL timestep
    * @param error   Max error allowed during timestep
    * @param scalEq  Shared scalar equations
    * @param vectEq  Shared vector equations
    */
   Interface(const ScalarEquation_range& scalEq,
      const VectorEquation_range& vectEq, Pseudospectral::Coordinator& pseudo);

   /**
    * @brief Destructor
    */
   virtual ~Interface() = default;

   /**
    * @brief Update equation explicit linear input to solver
    *
    * @param scalEq Scalar equations
    * @param vectEq Vector equations
    */
   void getExplicitInput(const std::size_t opId,
      const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq,
      const ScalarVariable_map& scalVar,
      const VectorVariable_map& vectVar) final;

   /**
    * @brief Solve the equations
    *
    * @param scalEq Shared scalar equations
    * @param vectEq Shared vector equations
    * @param scalVar Shared scalar variables
    * @param vectVar Shared vector variables
    */
   void solve(const ScalarEquation_range& scalEq,
      const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar,
      const VectorVariable_map& vectVar) final;

   /**
    * @brief Set solve time
    */
   void setSolveTime(const std::size_t timeId) final;

   /**
    * @brief Print diagnostic solver information to stream
    *
    * @param stream  Output stream
    */
   void printInfo(std::ostream& stream) final;

protected:
   using DiagnosticSolver::Interface::printInfo;

   /**
    * @brief Update equation input to solver
    *
    * @param scalEq Scalar equations
    * @param vectEq Vector equations
    */
   void getInput(const ScalarEquation_range& scalEq,
      const VectorEquation_range& vectEq);

   /**
    * @brief Transfer solution from solver
    *
    * @param scalEq Scalar equations
    * @param vectEq Vector equations
    */
   void transferOutput(const ScalarEquation_range& scalEq,
      const VectorEquation_range& vectEq);

   /**
    * @brief Translate equations to solver info
    *
    * @param infos  Vector of information
    * @param scalEq Scalar equations
    * @param vectEq Vector equations
    */
   void translate(std::vector<DiagnosticInfo>& infos,
      const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq);

   /**
    * @brief Update geostrophic flow input to solver
    */
   void getGeo();

   /**
    * @brief Transfer geostrophic flow from solver
    */
   void transferGeo();

private:
   /**
    * @brief Solve timing
    */
   std::size_t mSolveTime;

   /**
    * @brief Interface to solver coordinator
    */
   SolverCoordinator mSolverCoord;

   /**
    * @brief Transpose coordinator
    */
   std::shared_ptr<Solver::TransposeCoordinator> mTransCoord;

   /**
    * @brief
    */
   std::shared_ptr<Memory::memory_resource> _mem;

   /**
    * @brief Geostrophic flow variable
    */
   ScalarVariable mGeoFlow;
   
};

/**
 * @brief Wrapper to build matrices
 */
void buildMatrixWrapper(std::map<std::size_t, DecoupledZSparse>& ops, Equations::SharedIEquation spEq, FieldComponents::Spectral::Id comp, const int idx);

/// compute flat solver index
std::size_t solverIndex(const std::size_t solverIndex,
   const std::size_t sysIndex);

/// Convert coupling information to DiagnosticInfo
DiagnosticInfo createInfo(const Equations::CouplingInformation& cinfo, const std::size_t idx);

} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC

#endif // QUICC_DIAGNOSTICSOLVER_INVISCIDCORIOLIS_INTERFACE_HPP
