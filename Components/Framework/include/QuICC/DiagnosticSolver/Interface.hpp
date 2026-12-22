/**
 * @file Interface.hpp
 * @brief Interface for timestepper implementation
 */

#ifndef QUICC_DIAGNOSTICSOLVER_INTERFACE_HPP
#define QUICC_DIAGNOSTICSOLVER_INTERFACE_HPP

// System includes
//
#include <memory>

// Project includes
//
#include "Types/BasicTypes.hpp"
#include "QuICC/Equations/IScalarEquation.hpp"
#include "QuICC/Equations/IVectorEquation.hpp"

namespace QuICC {

namespace Pseudospectral {
   /// Forward declaration
   class Coordinator;
}

namespace DiagnosticSolver {

   /**
    * @brief Implementation of general timestepper structure
    */
   class Interface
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

         /// Typedef for a shared scalar variable
         typedef Framework::Selector::VariantSharedScalarVariable  ScalarVariable;

         /// Typedef for a shared vector variable
         typedef Framework::Selector::VariantSharedVectorVariable  VectorVariable;

         /// Typedef for a shared scalar variable map
         typedef std::map<std::size_t, Framework::Selector::VariantSharedScalarVariable>  ScalarVariable_map;

         /// Typedef for a shared vector variable map
         typedef std::map<std::size_t, Framework::Selector::VariantSharedVectorVariable>  VectorVariable_map;

         /**
          * @brief Constructor
          */
         Interface() = default;

         /**
          * @brief Constructor
          *
          * @param scalEq  Shared scalar equations
          * @param vectEq  Shared vector equations
          * @param pseudo  Pseudospectral coordinator
          */
         Interface(const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, Pseudospectral::Coordinator& pseudo);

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
         virtual void getExplicitInput(const std::size_t opId, const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar, const VectorVariable_map& vectVar) = 0;

         /**
          * @brief Compute (partial) forward step
          *
          * @param scalEq Shared scalar equations
          * @param vectEq Shared vector equations
          * @param scalVar Shared scalar variables
          * @param vectVar Shared vector variables
          */
         virtual void solve(const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar, const VectorVariable_map& vectVar) = 0;

         /**
          * @brief Set solve time
          */
         virtual void setSolveTime(const std::size_t timeId) = 0;

         /**
          * @brief Print diagnostic solver information to stream
          *
          * @param stream  Output stream
          */
         virtual void printInfo(std::ostream& stream) = 0;

      protected:
         /**
          * @brief Print timestepper information to stream
          *
          * @param stream  Output stream
          * @param schemeInfo  Scheme information
          */
         void printInfo(std::ostream& stream, const std::string schemeInfo);

         /**
          * @brief Pointer to Pseudospectral coordinator
          */
         Pseudospectral::Coordinator *mpPseudo;

      private:
   };

} // namespace DiagnosticSolver
} // namespace QuICC

#endif // QUICC_DIAGNOSTICSOLVER_INTERFACE_HPP
