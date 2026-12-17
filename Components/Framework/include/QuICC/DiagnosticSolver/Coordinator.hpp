/**
 * @file Coordinator.hpp
 * @brief Implementation of a general diagnostic equation coordinator structure
 */

#ifndef QUICC_DIAGNOSTICSOLVER_COORDINATOR_HPP
#define QUICC_DIAGNOSTICSOLVER_COORDINATOR_HPP

// System includes
//
#include <memory>

// Project includes
//
#include "QuICC/Equations/IScalarEquation.hpp"
#include "QuICC/Equations/IVectorEquation.hpp"
#include "QuICC/DiagnosticSolver/Interface.hpp"

namespace QuICC {

// Forward declaration
namespace Pseudospectral {
   class Coordinator;
}

namespace DiagnosticSolver {

   /**
    * @brief Implementation of general diagnostic equation coordinator structure
    */
   class Coordinator
   {
      public:
         /// Typedef for a shared scalar equation iterator
         typedef typename std::vector<Equations::SharedIScalarEquation>::iterator   ScalarEquation_iterator;

         /// Typedef for a shared vector equation iterator
         typedef typename std::vector<Equations::SharedIVectorEquation>::iterator   VectorEquation_iterator;

         /// Typedef for a shared scalar equation range
         typedef std::pair<ScalarEquation_iterator, ScalarEquation_iterator>  ScalarEquation_range;

         /// Typedef for a shared vector equation range
         typedef std::pair<VectorEquation_iterator, VectorEquation_iterator>  VectorEquation_range;

         /// Typedef for a shared scalar variable map
         typedef std::map<std::size_t, Framework::Selector::VariantSharedScalarVariable>  ScalarVariable_map;

         /// Typedef for a shared vector variable map
         typedef std::map<std::size_t, Framework::Selector::VariantSharedVectorVariable>  VectorVariable_map;

         /**
          * @brief Constructor
          */
         Coordinator() = default;

         /**
          * @brief Destructor
          */
         ~Coordinator() = default;

         /**
          * @brief Initialise timestepper
          *
          * @param schemeId   ID of diagnostic solver scheme
          * @param scalEq     Shared scalar equations
          * @param vectEq     Shared vector equations
          * @param pseudo     Pseudospectral coordinator
          */
         void init(const std::size_t schemeId, const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, Pseudospectral::Coordinator& pseudo);

         /**
          * @brief Solve diagnostic equation
          *
          * @param scalEq Shared scalar equations
          * @param vectEq Shared vector equations
          * @param scalVar Shared scalar variables
          * @param vectVar Shared vector variables
          */
         void solve(const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar, const VectorVariable_map& vectVar);

         /**
          * @brief Update equation explicit linear input to solver
          *
          * @param scalEq Scalar equations
          * @param vectEq Vector equations
          */
         void getExplicitInput(const std::size_t opId, const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar, const VectorVariable_map& vectVar);

         /**
          * @brief Set solve time
          */
         void setSolveTime(const std::size_t timeId);

         /**
          * @brief Print timestepper information to stream
          *
          * @param stream  Output stream
          */
         void printInfo(std::ostream& stream);

      protected:

      private:
         /**
          * @brief Pointer to implementation
          */
         std::shared_ptr<Interface> mpImpl;
   };

} // namespace DiagnosticSolver
} // namespace QuICC

#endif // QUICC_DIAGNOSTICSOLVER_COORDINATOR_HPP
