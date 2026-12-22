/**
 * @file ISolverBase.hpp
 * @brief Implementation of a templated (coupled) linear solver structure
 */

#pragma once

// System includes
//
#include <algorithm>
#include <memory>
#include <stdexcept>
#include <Eigen/Dense>

// Project includes
//
#include "DiagnosticSolver/InviscidCoriolis/details/DataUtils.hpp"
#include "DiagnosticSolver/InviscidCoriolis/details/SolverUtils.hpp"
#include "Eigen/src/QR/CompleteOrthogonalDecomposition.h"
#include "QuICC/Framework/MpiFramework.hpp"
#include "QuICC/Register/Rhs.hpp"
#include "QuICC/Register/Solution.hpp"
#include "QuICC/Tag/Operator/Lhs.hpp"
#include "Types/Math.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace InviscidCoriolis {

/**
 * @brief Implementation of a generic timestepper
 */
template <typename TOperator, typename TData, typename TImpl> class ISolverBase
{
public:
   /**
    * @brief Constructor
    */
   ISolverBase(const bool useCod);

   /**
    * @brief Destructor
    */
   virtual ~ISolverBase() = default;

   /**
    * @brief Is operator initialized?
    */
   bool isInitialized() const;

   /**
    * @brief Set operator to initialized
    */
   void setInitialized();

   /**
    * @brief Initialise the solver matrices storage
    */
   virtual void initMatrices();

   /**
    * @brief Initialise solver
    */
   void initSolver();

   /**
    * @brief Update solver
    */
   void updateSolver();

   /**
    * @brief Set solver RHS data to zero
    */
   void zeroSolver();

   /**
    * @brief Solve linear systems
    */
   void solve();

   /**
    * @brief Add RHS and solution data storage
    *
    * @param rows Number of rows of matrix
    * @param cols Number of columns required
    */
   virtual void addStorage(const int rows, const int cols) = 0;

   /**
    * @brief Get RHS for geostrophic flow
    *
    * @param geo geostrophic expansion
    */
   void getRhsGeo(std::vector<MHDFloat>& geo) const;

   /**
    * @brief Set geostrophic flow
    *
    * @param geo set geostrophic expandion
    */
   void setGeostrophic(const std::vector<MHDFloat>& geo);

protected:
   /// Typedef for LU solver
   typedef typename TImpl::template LuSolverType<TOperator> LuSolverType;

   /// Typedef for COD solver
   typedef typename TImpl::template CodSolverType<TOperator> CodSolverType;

   /// Typedef for pointer LU or COD solver
   typedef std::variant<std::shared_ptr<LuSolverType>,std::shared_ptr<CodSolverType>> VarSolverType;

   /**
    * @brief Get storage register
    *
    * @param id  Register ID
    */
   TData& reg(const std::size_t regId);

   /**
    * @brief Get storage register
    *
    * @param id  Register ID
    */
   const TData& reg(const std::size_t regId) const;

   /**
    * @brief Add RHS and solution data storage
    *
    * @param rows Number of rows of matrix
    * @param cols Number of columns required
    * @param ids  Register IDs
    */
   void addRegister(const int rows, const int cols,
      const std::vector<std::size_t>& ids);

   /**
    * @brief Additional updates after solver update
    */
   virtual void postSolverUpdate();

   /**
    * @brief Init geostrophic storage
    */
   void initGeostrophic();

   /**
    * @brief Extract geostrophic RHS Rg
    */
   void extractRg(const std::size_t i, const std::size_t start);

   /**
    * @brief Add geostrophic Ug
    */
   void addUg(const std::size_t i, const std::size_t start);

   /**
    * @brief Flag for operator initialization
    */
   bool mIsInitialized;

   /**
    * @brief ID of the register to use
    */
   std::size_t mRegisterId;

   /**
    * @brief Operators used by solver
    */
   std::vector<TOperator> mOperators;

   /**
    * @brief Storage for kernel basis
    */
   std::vector<std::vector<MHDFloat>> mKernel;

   /**
    * @brief Storage for geostrophic flow
    */
   std::vector<MHDFloat> mUg;

   /**
    * @brief Storage for geostrophic flow RHS
    */
   std::vector<MHDFloat> mRg;

private:
   /**
    * @Brief Use COD solver?
    */
   bool mcUseCod;

   /**
    * @brief Variant LU, COD solvers
    */
   std::vector<VarSolverType> mSolvers;

   /**
    * @brief Storage for field
    */
   std::map<std::size_t, TData> mStorage;
};

template <typename TOperator, typename TData, typename TImpl>
ISolverBase<TOperator, TData, TImpl>::ISolverBase(const bool useCod) :
    mIsInitialized(false), mRegisterId(Register::Rhs::id()), mcUseCod(useCod)
{}

template <typename TOperator, typename TData, typename TImpl>
TData& ISolverBase<TOperator, TData, TImpl>::reg(const std::size_t id)
{
   assert(this->mStorage.count(id) > 0);

   return this->mStorage.at(id);
}

template <typename TOperator, typename TData, typename TImpl>
const TData& ISolverBase<TOperator, TData, TImpl>::reg(
   const std::size_t id) const
{
   assert(this->mStorage.count(id) > 0);

   return this->mStorage.at(id);
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::addRegister(const int rows,
   const int cols, const std::vector<std::size_t>& ids)
{
   // Assert for non zero rows and columns
   assert(rows > 0);
   assert(cols > 0);

   for (auto id: ids)
   {
      this->mStorage.emplace(id, TData(rows, cols));
   }
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::solve()
{
   assert(this->mSolvers.size() > 0);

   std::size_t i = 0;
   std::size_t start = 0;
   for(auto vSolver: this->mSolvers)
   {
      std::visit(
            [&](auto& spSolver)
            {
               bool hasGeo = false;
               if (this->mcUseCod && i%2 == 0)
               {
                  hasGeo = true;

                  // Extract geostrophic RHS
                  this->extractRg(i/2, start);
               }

               details::solveWrapper(this->reg(Register::Solution::id()), spSolver,
                  this->reg(Register::Rhs::id()), start);

               // Add geostrophic Ug
               if(hasGeo)
               {
                  this->addUg(i/2, start);
               }

               i++;
               start += spSolver->rows();
            }, vSolver);
   }
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::zeroSolver()
{
   this->reg(Register::Rhs::id()).setZero();
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::initSolver()
{
   // Initialize solvers with matrices
   for (std::size_t i = 0; i < this->mOperators.size(); ++i)
   {
      VarSolverType spSolver;
      if(i % 2 == 0 && this->mcUseCod)
      {
         auto spSol = std::make_shared<CodSolverType>();
         spSolver = spSol;
      }
      else
      {
         auto spSol = std::make_shared<LuSolverType>();
         spSolver = spSol;
      }
      this->mSolvers.emplace_back(spSolver);
   }

   // Compute pattern and factorisation
   this->updateSolver();

   // Init kernel
   this->initGeostrophic();
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::initGeostrophic()
{
   if(this->mcUseCod)
   {
      this->mUg = std::vector<MHDFloat>(this->mKernel.size());
      this->mRg = std::vector<MHDFloat>(this->mKernel.size());
   }
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::updateSolver()
{
   for(std::size_t i = 0; i < this->mOperators.size(); i++)
   {
      std::visit(
            [&](auto& pSol)
            {
               // Compute factorisation
               auto&& mat = this->mOperators.at(i);

               auto&& sol = *pSol;
               sol.compute(mat);
            }, this->mSolvers.at(i));
   }

   // Provide call site for additional updates
   this->postSolverUpdate();
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::extractRg(const std::size_t i, const std::size_t start)
{
   auto&& g = this->mKernel.at(i);
   auto& c = this->mRg.at(i);
   c = details::geostrophicCoeff(g, this->reg(Register::Rhs::id()), start);
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::addUg(const std::size_t i, const std::size_t start)
{
   auto&& g = this->mKernel.at(i);
   auto& ug = this->mUg.at(i);
   details::addGeostrophic(this->reg(Register::Rhs::id()), ug, g, start);
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::postSolverUpdate()
{
   // Default implementation does nothing
}

template <typename TOperator, typename TData, typename TImpl>
bool ISolverBase<TOperator, TData, TImpl>::isInitialized() const
{
   return this->mIsInitialized;
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::setInitialized()
{
   this->mIsInitialized = true;
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::initMatrices()
{
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::getRhsGeo(
   std::vector<MHDFloat>& geo) const
{
   if(this->mcUseCod)
   {
      geo = this->mRg;
   }
}

template <typename TOperator, typename TData, typename TImpl>
void ISolverBase<TOperator, TData, TImpl>::setGeostrophic(const std::vector<MHDFloat>& geo)
{
   if(this->mcUseCod)
   {
      assert(geo.size() == this->mUg.size());
      this->mUg = geo;
   }
}

} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
