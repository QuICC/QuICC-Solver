/**
 * @file Factory.cpp
 * @brief Implementation of factory for SparseLinear schemes
 */

// System includes
//

// Project includes
//
#include "QuICC/DiagnosticSolver/Id/Sparse.hpp"
#include "DiagnosticSolver/SparseLinear/Factory.hpp"
#include "DiagnosticSolver/SparseLinear/Interface.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace SparseLinear {

std::shared_ptr<DiagnosticSolver::Interface> makeInterface(const std::size_t schemeId,
   const DiagnosticSolver::Interface::ScalarEquation_range& scalEq,
   const DiagnosticSolver::Interface::VectorEquation_range& vectEq,
   Pseudospectral::Coordinator& pseudo)
{
   std::shared_ptr<DiagnosticSolver::Interface> iface;

   if (schemeId == Id::Sparse::id())
   {
      iface = std::make_shared<Interface>(scalEq,
         vectEq, pseudo);
   }

   return iface;
}

} // namespace SparseLinear
} // namespace DiagnosticSolver
} // namespace QuICC
