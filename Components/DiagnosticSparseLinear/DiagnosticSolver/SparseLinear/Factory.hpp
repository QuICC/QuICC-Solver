/**
 * @file Factory.hpp
 * @brief SparseLinear DiagnosticSolver factory
 */

#ifndef QUICC_DIAGNOSTICSOLVER_SPARSELINEAR_FACTORY_HPP
#define QUICC_DIAGNOSTICSOLVER_SPARSELINEAR_FACTORY_HPP

// System includes
//
#include <memory>

// Project includes
//
#include "QuICC/DiagnosticSolver/Interface.hpp"

namespace QuICC {

namespace DiagnosticSolver {

/// @brief This namespace contains SparseLinear diagnostic solver schemes
namespace SparseLinear {

std::shared_ptr<DiagnosticSolver::Interface> makeInterface(const std::size_t schemeId,
   const DiagnosticSolver::Interface::ScalarEquation_range& scalEq,
   const DiagnosticSolver::Interface::VectorEquation_range& vectEq,
   Pseudospectral::Coordinator& pseudo);

}
} // namespace DiagnosticSolver
} // namespace QuICC

#endif // QUICC_DIAGNOSTICSOLVER_SPARSELINEAR_FACTORY_HPP
