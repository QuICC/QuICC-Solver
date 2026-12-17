/**
 * @file DiagnosticInfo
 */
#pragma once

// System includes
//
#include <memory>

// Project includes
//
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace InviscidCoriolis {

/**
 * @brief Additional information about diagnostic solver for initialization
 */
struct ExtraDiagnosticInfo
{
   std::size_t m;
   std::size_t maxN;
   std::size_t maxL;
   std::size_t maxM;
   std::size_t timeId;
};

/**
 * @brief Information about diagnostic solver
 */
struct DiagnosticInfo
{
   bool isComplex;
   std::size_t solverIndex;
   std::size_t fieldIndex;
   std::size_t idx;
   std::size_t rows;
   std::size_t cols;
   std::size_t blockN;
   std::map<std::size_t, DecoupledZSparse> ops;
   std::shared_ptr<ExtraDiagnosticInfo> pExtra;
};

} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
