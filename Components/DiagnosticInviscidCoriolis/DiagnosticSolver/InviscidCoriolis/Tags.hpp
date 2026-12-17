/**
 * @file Tags.hpp
 * @brief Tag types
 */
#pragma once

// System includes
//
#include <Eigen/Dense>
#include "Eigen/src/LU/FullPivLU.h"

// Project includes
//

namespace QuICC {
namespace DiagnosticSolver {
namespace InviscidCoriolis {

//
// Tags
//

struct base_t
{
   /// Typedef for shared solver
   template <typename T>
   using LuSolverType = Eigen::FullPivLU<T>;

   /// Typedef for shared solver
   template <typename T>
   using CodSolverType = Eigen::CompleteOrthogonalDecomposition<T>;
};

} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
