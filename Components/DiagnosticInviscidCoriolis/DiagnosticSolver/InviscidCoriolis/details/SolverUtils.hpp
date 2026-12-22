/**
 * @file SolverUtils.hpp
 * @brief Implementation of linear solver helper functions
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

namespace details {

/**
 * @brief Simpler wrapper around solver solve call
 */
template <typename TSolver>
void solveWrapper(Eigen::Matrix<typename TSolver::MatrixType::Scalar,
                     Eigen::Dynamic, Eigen::Dynamic>& rSolution,
   TSolver& solver,
   const Eigen::Matrix<typename TSolver::MatrixType::Scalar, Eigen::Dynamic,
      Eigen::Dynamic>& rhs, const std::size_t start);
template <typename TSolver>
void solveWrapper(
   Eigen::Matrix<std::complex<typename TSolver::MatrixType::Scalar>,
      Eigen::Dynamic, Eigen::Dynamic>& rSolution,
   TSolver& solver,
   const Eigen::Matrix<std::complex<typename TSolver::MatrixType::Scalar>,
      Eigen::Dynamic, Eigen::Dynamic>& rhs, const std::size_t start);
template <typename TSolver>
void solveWrapper(DecoupledZMatrix& rSolution, TSolver& solver,
   const DecoupledZMatrix& rhs, const std::size_t start);

/**
 * @brief Simpler wrapper around solver solve call for shared pointer to solver
 */
template <typename TSolver>
void solveWrapper(Eigen::Matrix<typename TSolver::MatrixType::Scalar,
                     Eigen::Dynamic, Eigen::Dynamic>& rSolution,
   std::shared_ptr<TSolver> spSolver,
   const Eigen::Matrix<typename TSolver::MatrixType::Scalar, Eigen::Dynamic,
      Eigen::Dynamic>& rhs, const std::size_t start);
template <typename TSolver>
void solveWrapper(
   Eigen::Matrix<std::complex<typename TSolver::MatrixType::Scalar>,
      Eigen::Dynamic, Eigen::Dynamic>& rSolution,
   std::shared_ptr<TSolver> spSolver,
   const Eigen::Matrix<std::complex<typename TSolver::MatrixType::Scalar>,
      Eigen::Dynamic, Eigen::Dynamic>& rhs, const std::size_t start);
template <typename TSolver>
void solveWrapper(DecoupledZMatrix& rSolution,
   std::shared_ptr<TSolver> spSolver, const DecoupledZMatrix& rhs, const std::size_t start);

/**
 * @brief Helper to check solver solution
 */
template <typename TSolver>
   void checkSolver(TSolver& solver);

template <typename TSolver>
   void checkSolver(std::shared_ptr<TSolver> spSolver);

} // namespace details

namespace details {

template <typename TSolver>
inline void solveWrapper(Eigen::Matrix<typename TSolver::MatrixType::Scalar,
                            Eigen::Dynamic, Eigen::Dynamic>& rSolution,
   TSolver& solver,
   const Eigen::Matrix<typename TSolver::MatrixType::Scalar, Eigen::Dynamic,
      Eigen::Dynamic>& rhs, const std::size_t start)
{
   auto rows = solver.rows();
   auto cols = rSolution.cols();
   assert(cols == rSolution.cols());

   rSolution.block(start, 0, rows, cols) = solver.solve(rhs.block(start, 0, rows, cols));
   checkSolver(solver);
}

template <typename TSolver>
inline void solveWrapper(
   Eigen::Matrix<std::complex<typename TSolver::MatrixType::Scalar>,
      Eigen::Dynamic, Eigen::Dynamic>& rSolution,
   TSolver& solver,
   const Eigen::Matrix<std::complex<typename TSolver::MatrixType::Scalar>,
      Eigen::Dynamic, Eigen::Dynamic>& rhs, const std::size_t start)
{
   auto rows = solver.rows();
   auto cols = rhs.cols();

   Matrix tmpIn(rows, cols);
   Matrix tmpOut(rows, cols);

   tmpIn = rhs.block(start,0,rows,cols).real();
   tmpOut = solver.solve(tmpIn);
   rSolution.block(start,0,rows,cols).real() = tmpOut;
   checkSolver(solver);

   tmpIn = rhs.block(start,0,rows,cols).imag();
   tmpOut = solver.solve(tmpIn);
   rSolution.block(start,0,rows,cols).imag() = tmpOut;
   checkSolver(solver);
}

template <typename TSolver>
inline void solveWrapper(DecoupledZMatrix& rSolution, TSolver& solver,
   const DecoupledZMatrix& rhs, const std::size_t start)
{
   auto rows = solver.rows();
   auto cols = rhs.real().cols();

   rSolution.real().block(start,0,rows,cols) = solver.solve(rhs.real().block(start,0,rows,cols));
   checkSolver(solver);

   rSolution.imag().block(start,0,rows,cols) = solver.solve(rhs.imag().block(start,0,rows,cols));
   checkSolver(solver);
}

template <typename TSolver>
inline void solveWrapper(Eigen::Matrix<typename TSolver::MatrixType::Scalar,
                            Eigen::Dynamic, Eigen::Dynamic>& rSolution,
   std::shared_ptr<TSolver> spSolver,
   const Eigen::Matrix<typename TSolver::MatrixType::Scalar, Eigen::Dynamic,
      Eigen::Dynamic>& rhs, const std::size_t start)
{
   auto rows = spSolver->rows();
   auto cols = rhs.real().cols();

   assert(spSolver != nullptr);

   rSolution.block(start,0,rows,cols) = spSolver->solve(rhs.block(start,0,rows,cols));
   checkSolver(spSolver);
}

template <typename TSolver>
inline void solveWrapper(
   Eigen::Matrix<std::complex<typename TSolver::MatrixType::Scalar>,
      Eigen::Dynamic, Eigen::Dynamic>& rSolution,
   std::shared_ptr<TSolver> spSolver,
   const Eigen::Matrix<std::complex<typename TSolver::MatrixType::Scalar>,
      Eigen::Dynamic, Eigen::Dynamic>& rhs, const std::size_t start)
{
   auto rows = spSolver->rows();
   auto cols = rhs.real().cols();

   assert(spSolver != nullptr);

   Matrix tmp(rhs.rows(), rhs.cols());
   tmp = rhs.block(start,0,rows,cols).real();
   rSolution.block(start,0,rows,cols).real() = spSolver->solve(tmp);
   checkSolver(spSolver);

   tmp = rhs.block(start,0,rows,cols).imag();
   rSolution.block(start,0,rows,cols).imag() = spSolver->solve(tmp);
   checkSolver(spSolver);
}

template <typename TSolver>
inline void solveWrapper(DecoupledZMatrix& rSolution,
   std::shared_ptr<TSolver> spSolver, const DecoupledZMatrix& rhs, const std::size_t start)
{
   auto rows = spSolver->rows();
   auto cols = rhs.real().cols();

   assert(spSolver != nullptr);

   rSolution.real().block(start,0,rows,cols) = spSolver->solve(rhs.real().block(start,0,rows,cols));
   checkSolver(spSolver);

   rSolution.imag().block(start,0,rows,cols) = spSolver->solve(rhs.imag().block(start,0,rows,cols));
   checkSolver(spSolver);
}

template <typename TSolver>
inline void checkSolver(TSolver& solver)
{
   // Safety assert for successful solve
   //assert(solver.info() == Eigen::Success);
}

template <typename TSolver>
inline void checkSolver(std::shared_ptr<TSolver> spSolver)
{
   // Safety assert for successful solve
   //assert(spSolver->info() == Eigen::Success);
}

} // namespace details
} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
