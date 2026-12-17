/**
 * @file Factory.cpp
 * @brief Implementation of factory for InviscidCoriolis schemes
 */

// System includes
//

// Project includes
//
#include "DiagnosticSolver/InviscidCoriolis/Factory.hpp"
#include "DiagnosticSolver/InviscidCoriolis/Interface.hpp"
#include "QuICC/DiagnosticSolver/Id/InviscidCoriolis.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace InviscidCoriolis {

std::shared_ptr<DiagnosticSolver::Interface> makeInterface(
   const std::size_t schemeId,
   const DiagnosticSolver::Interface::ScalarEquation_range& scalEq,
   const DiagnosticSolver::Interface::VectorEquation_range& vectEq,
   Pseudospectral::Coordinator& pseudo)
{
   std::shared_ptr<DiagnosticSolver::Interface> iface;

   if (schemeId == Id::InviscidCoriolis::id())
   {
      iface = std::make_shared<Interface>(scalEq, vectEq, pseudo);
   }

   return iface;
}

} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
