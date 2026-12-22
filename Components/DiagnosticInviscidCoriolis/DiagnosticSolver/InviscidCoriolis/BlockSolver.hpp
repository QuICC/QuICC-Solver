/**
 * @file BlockSolver.hpp
 * @brief Implementation of a templated diagnostic coriolis decomposition block solver
 */

#pragma once

// System includes
//

// Project includes
//
#include "DiagnosticSolver/InviscidCoriolis/ISolverBase.hpp"
#include "QuICC/ModelOperator/ImplicitLinear.hpp"
#include "QuICC/ModelOperator/QuasiInverse.hpp"
#include "QuICC/Register/Explicit.hpp"
#include "QuICC/Register/Implicit.hpp"
#include "QuICC/Register/Intermediate.hpp"
#include "QuICC/Register/Solution.hpp"
#include "View/ViewDense.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace InviscidCoriolis {

/**
 * @brief Implementation of a templated diagnostic coriolis decomposition block solver
 */
template <typename TOperator, typename TData, typename TImpl>
class BlockSolver : public ISolverBase<TOperator, TData, TImpl>
{
public:
   /**
    * @brief Constructor
    */
   BlockSolver(const bool useCod);

   /**
    * @brief Destructor
    */
   virtual ~BlockSolver() = default;

   /**
    * @brief Prepare fields for implicit solve
    */
   bool preSolve();

   /**
    * @brief Work on fields after implicit solve
    *
    * @param step    Current substep
    */
   bool postSolve();

   /**
    * @brief Add RHS and solution data storage
    *
    * @param rows Number of rows of matrix
    * @param cols Number of columns required
    */
   virtual void addStorage(const int rows, const int cols);

   /**
    * @brief Add to RHS
    *
    * @param rhs RSH values
    * @param perm Row permutation
    */
   void addRhs(
      const View::View<MHDComplex,
         View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>&
         rhs,
      const std::vector<std::pair<std::size_t,std::size_t>>& perm);

   /**
    * @brief Extract solution
    *
    * @param sol solution values
    * @param perm Row permutation
    */
   void getSolution(
      View::View<MHDComplex,
         View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>&
         sol,
      const std::vector<std::pair<std::size_t,std::size_t>>& perm);

   /**
    * @brief Set initial solution
    *
    * @param sol initial solution data
    * @param perm Row permutation
    */
   void setSolution(const View::View<MHDComplex, View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& sol, const std::vector<std::pair<std::size_t,std::size_t>>& perm);

   /**
    * @brief Correct solution
    *
    * @param corr corrections to solution data
    * @param perm Row permutation
    */
   void correctSolution(const std::vector<std::tuple<MHDComplex,int,int>>& sol, const std::vector<std::pair<std::size_t,std::size_t>>& perm);

   /**
    * @brief Update solver after solution was updated
    */
   void updateSolutions();

   /**
    * @brief Build the scheme operators
    *
    * @param ops  Operators for the timestepper
    */
   virtual void buildOperators(
      const std::map<std::size_t, DecoupledZSparse>& ops,
      const std::size_t m, const std::size_t maxL, const std::size_t size);

protected:
private:
   /**
    * @brief block diagonal
    */
   MHDFloat dK(const MHDFloat k, const MHDFloat j) const;

   /**
    * @brief block off-diagonal
    */
   MHDFloat aK(const MHDFloat k, const MHDFloat j) const;

   /**
    * @brief real block matrix
    */
   void blockMat(Matrix& mat, const std::size_t m) const;

   /**
    * @brief complex block matrix
    */
   void blockMat(MatrixZ& mat, const std::size_t m) const;

   /**
    * @brief Compute geostrophic basis
    */
   void geoBasis(std::vector<MHDFloat>& g) const;
};

template <typename TOperator, typename TData, typename TImpl>
BlockSolver<TOperator, TData, TImpl>::BlockSolver(const bool useCod) :
    ISolverBase<TOperator, TData, TImpl>(useCod)
{}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::addStorage(const int rows,
   const int cols)
{
   // Assert for non zero rows and columns
   assert(rows > 0);
   assert(cols > 0);

   // Add additional registers
   std::vector<std::size_t> ids = {Register::Solution::id(),
      Register::Rhs::id()};
   this->addRegister(rows, cols, ids);
}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::buildOperators(
   const std::map<std::size_t, DecoupledZSparse>& ops,
   const std::size_t m, const std::size_t maxL, const std::size_t size)
{
   auto m_ = std::max(m, std::size_t(1));
   auto maxK = maxL - m_ + 1;

   // compute block matrices
   for(std::size_t k = 1; k <= maxK; k++)
   {
      TOperator mat(k,k);
      this->blockMat(mat, m);
      this->mOperators.push_back(mat);
   }

   // Compute geostrophic basis
   if(m == 0)
   {
      for(std::size_t k = 1; k <= maxK; k+=2)
      {
         std::vector<MHDFloat> g(k/2 + 1, 0);
         this->geoBasis(g);
         this->mKernel.emplace_back(g);
      }
   }
}

template <typename TOperator, typename TData, typename TImpl>
bool BlockSolver<TOperator, TData, TImpl>::preSolve()
{
   return true;
}

template <typename TOperator, typename TData, typename TImpl>
bool BlockSolver<TOperator, TData, TImpl>::postSolve()
{
   return false;
}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::addRhs(
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& rhs,
   const std::vector<std::pair<std::size_t,std::size_t>>& perm)
{
   details::computeAXPY(this->reg(Register::Rhs::id()), 1.0, rhs, perm);
}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::getSolution(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& sol,
   const std::vector<std::pair<std::size_t,std::size_t>>& perm)
{
   details::computeSet(sol, this->reg(Register::Solution::id()), perm);
}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::updateSolutions()
{
}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::setSolution(const View::View<MHDComplex, View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& sol, const std::vector<std::pair<std::size_t,std::size_t>>& perm)
{
   details::computeSet(this->reg(Register::Solution::id()),
         sol, perm);
}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::correctSolution(const std::vector<std::tuple<MHDComplex,int,int>>& sol, const std::vector<std::pair<std::size_t,std::size_t>>& perm)
{
   details::addCorrection(this->reg(Register::Solution::id()),
         sol, perm);
}

template <typename TOperator, typename TData, typename TImpl>
MHDFloat BlockSolver<TOperator, TData, TImpl>::dK(const MHDFloat k, const MHDFloat m) const
{
   return m/(k*(k+1.));
}

template <typename TOperator, typename TData, typename TImpl>
MHDFloat BlockSolver<TOperator, TData, TImpl>::aK(const MHDFloat k, const MHDFloat m) const
{
   return (1./(k + 1.))*std::sqrt(k*(k + 2.)*((k + 1.)*(k + 1.) - m*m)/((2.*k + 1.)*(2.*k + 3.)));
}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::blockMat(Matrix& mat, const std::size_t m) const
{
   std::size_t k = mat.rows();
   auto m_ = std::max(m, std::size_t(1));
   MHDFloat dm = static_cast<MHDFloat>(m);

   // Initialize to zero
   mat.setZero();

   // Fill diagonal
   for(std::size_t j = 0; j < k; j++)
   {
      MHDFloat dj = static_cast<MHDFloat>(m_ + j);
      mat(j,j) = this->dK(dj,dm);
   }
   // Fill off diagonals
   for(std::size_t j = 0; j < k-1; j++)
   {
      MHDFloat dj = static_cast<MHDFloat>(m_ + j);
      mat(j,j+1) = this->aK(dj, dm);
      mat(j+1,j) = mat(j,j+1);
   }
}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::blockMat(MatrixZ& mat, const std::size_t m) const
{
   std::size_t k = mat.rows();
   auto m_ = std::max(m, std::size_t(1));
   MHDFloat dm = static_cast<MHDFloat>(m);

   // Initialize to zero
   mat.setZero();

   // Fill diagonal
   for(std::size_t j = 0; j < k; j++)
   {
      MHDFloat dj = static_cast<MHDFloat>(m_ + j);
      mat(j,j) = MHDComplex(0, - this->dK(dj, dm));
   }

   // Fill off diagonals
   for(std::size_t j = 0; j < k-1; j++)
   {
      MHDFloat dj = static_cast<MHDFloat>(m_ + j);
      mat(j,j+1) = std::pow(-1,k+j+1)*this->aK(dj, dm);
      mat(j+1,j) = -mat(j,j+1);
   }
}

template <typename TOperator, typename TData, typename TImpl>
void BlockSolver<TOperator, TData, TImpl>::geoBasis(std::vector<MHDFloat>& g) const
{
   std::size_t gN = g.size();
   std::size_t k = 2*gN - 1;
   MHDFloat dk = static_cast<MHDFloat>(k);
   MHDFloat d2k = static_cast<MHDFloat>(2*k);
   g.at(gN-1) = 1;
   MHDFloat norm = std::pow(g.at(gN-1), 2);
   for(std::size_t j = 0; j < g.size()-1; j++)
   {
      MHDFloat d2j = static_cast<MHDFloat>(2*j);
      MHDFloat d4j = static_cast<MHDFloat>(4*j);
      g.at((gN-1)-(j+1)) = std::pow(-1.,static_cast<MHDFloat>(j))*std::abs(g.at((gN-1)-j))*(dk - d2j -1.)/((k-d2j)*std::sqrt((d4j - d2k - 1)*(d2j - dk + 1)*(d2j-dk+2)/((d4j - d2k+3)*(d2j-dk-1)*(d2j-dk))));
      norm += std::pow(g.at((gN-1)-(j+1)) ,2);
   }

   // Normalize
   norm = std::sqrt(norm);
   for(auto& c: g)
   {
      c = c/norm;
   }

}

} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
