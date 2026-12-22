/**
 * @file SparseCoordinatorData.hpp
 * @brief Implementation of the base for a general sparse solver coordinator
 */

#pragma once

// System includes
//
#include <memory>

// Project includes
//
#include "QuICC/Debug/DebuggerMacro.h"
#ifdef QUICC_DEBUG
#include "QuICC/ModelOperator/Coordinator.hpp"
#include "QuICC/PhysicalNames/Coordinator.hpp"
#include "QuICC/Tools/IdToHuman.hpp"
#endif
#include "DiagnosticSolver/InviscidCoriolis/BlockSolver.hpp"
#include "DiagnosticSolver/InviscidCoriolis/DiagnosticInfo.hpp"
#include "DiagnosticSolver/InviscidCoriolis/Tags.hpp"
#include "Types/Typedefs.hpp"
#include "View/ViewDense.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace InviscidCoriolis {

   struct SolverData
   {
      typedef std::vector<std::pair<std::size_t,std::size_t>> PermVec;
      std::vector<std::size_t> startRow;
      std::vector<PermVec> perms;
      std::size_t timeId;
   };

/**
 * @brief Implementation of the base for a general sparse solver coordinator
 */
class InviscidCoordinator
{
public:
   /// Typedef for a real operator solver
   typedef BlockSolver<Matrix, DecoupledZMatrix, base_t> RealSolverType;

   /// Typedef for a complex operator solver
   typedef BlockSolver<MatrixZ, MatrixZ, base_t> ComplexSolverType;

   /**
    * @brief Constructor
    */
   InviscidCoordinator() = default;

   /**
    * @brief Destructor
    */
   virtual ~InviscidCoordinator() = default;

   /**
    * @brief Initialise coordinator
    */
   void init(const std::vector<DiagnosticInfo>& info);

   /**
    * @brief Clear the RHS data of all solvers
    */
   void clearSolvers();

   /**
    * @brief Solve all the linear systems
    */
   void solveSystems(const std::size_t timeId);

   /**
    * @brief Update RHS
    */
   void updateRhs(const DiagnosticInfo& info,
      const View::View<MHDComplex,
         View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>&
         rhs);

   /**
    * @brief Update solution
    */
   void updateSolution(const DiagnosticInfo& info, const View::View<MHDComplex, View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& sol);

   /**
    * @brief Update Solution with corrections
    */
   void updateSolution(const DiagnosticInfo& info, const std::vector<std::tuple<MHDComplex, int, int>>& corr);

   /**
    * @brief Get solution
    */
   void getSolution(
      View::View<MHDComplex,
         View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>&
         sol,
      const DiagnosticInfo& info);

   /**
    * @brief Update geostrophic flow
    */
   void updateGeostrophic(const std::vector<MHDFloat>& rhs);

   /**
    * @brief Get geostrophic flow RHS
    */
   void getRhsGeo(std::vector<MHDFloat>& geo);

protected:
   /**
    * @brief add a solver
    */
   template <typename T> void addSolver(const DiagnosticInfo& info, T& solvers);

   /**
    * @brief Update start row
    */
   template <typename T>
   void updateStartRow(const DiagnosticInfo& info, T& solvers);

   /**
    * @brief Update Permutations
    */
   template <typename T>
   void updatePermutations(const DiagnosticInfo& info, T& solvers);

   /**
    * @brief init a solver
    */
   template <typename T>
   void initSolver(const DiagnosticInfo& info, T& solvers);

   /**
    * @brief Run solvers
    */
   template <typename T> std::pair<bool, MHDFloat> runSolvers(const std::size_t timeId, T& solvers);

   /**
    * @brief Vector of (coupled) real LU solvers
    */
   std::map<std::size_t,
      std::tuple<std::shared_ptr<RealSolverType>, SolverData>>
      mRealSolvers;

   /**
    * @brief Vector of (coupled) complex LU solvers
    */
   std::map<std::size_t,
      std::tuple<std::shared_ptr<ComplexSolverType>, SolverData>>
      mComplexSolvers;

private:
};

template <typename T>
void InviscidCoordinator::addSolver(const DiagnosticInfo& info, T& solvers)
{
   if (solvers.count(info.solverIndex) == 0)
   {
      if(!info.pExtra)
         throw std::logic_error("Missing extra diagnostic information for initialization");
      bool useCod = (info.pExtra->m == 0);
      auto spSolver = std::make_shared<typename std::tuple_element_t<0,
         typename T::mapped_type>::element_type>(useCod);

      SolverData meta;
      meta.startRow = std::vector<std::size_t>(info.fieldIndex + 1, 0);
      meta.perms = std::vector<SolverData::PermVec>(info.fieldIndex + 1);
      meta.timeId = info.pExtra->timeId;
      auto solData = std::make_tuple(spSolver, meta);
      solvers.emplace(info.solverIndex, solData);
   }
   else
   {
      auto& solData = solvers.at(info.solverIndex);
      auto& meta = std::get<1>(solData);

      // Add start indexes
      auto& startRow = meta.startRow;
      for (std::size_t i = startRow.size(); i < info.fieldIndex + 1; i++)
      {
         startRow.push_back(0);
      }

      // Add permutation vectors
      auto& perms = meta.perms;
      for (std::size_t i = perms.size(); i < info.fieldIndex + 1; i++)
      {
         perms.push_back(SolverData::PermVec());
      }
   }
}

template <typename T>
void InviscidCoordinator::updateStartRow(const DiagnosticInfo& info, T& solvers)
{
   assert(solvers.count(info.solverIndex) > 0);

   // Update start indexes
   auto& solData = solvers.at(info.solverIndex);
   auto& meta = std::get<1>(solData);
   auto& startRow = meta.startRow;
   for (std::size_t i = info.fieldIndex + 1; i < startRow.size(); i++)
   {
      startRow.at(i) += info.blockN;
   }
}

template <typename T>
void InviscidCoordinator::updatePermutations(const DiagnosticInfo& info, T& solvers)
{
   assert(solvers.count(info.solverIndex) > 0);
   if(info.fieldIndex > 1)
      throw std::logic_error("Should only have two components");
   if(!info.pExtra)
      throw std::logic_error("Missing extra diagnostic information for initialization");

   // Update start indexes
   auto& solData = solvers.at(info.solverIndex);
   auto& meta = std::get<1>(solData);
   auto& perm = meta.perms.at(info.fieldIndex);

   const auto& m = info.pExtra->m;
   const auto& maxN = info.pExtra->maxN;
   const auto& maxL = info.pExtra->maxL;

   auto m_ = std::max(m, std::size_t(1));
   std::size_t bi = 0; // index in block matrix
   for(std::size_t k = 1; k <= maxL - m_ + 1; k++)
   {
      for(std::size_t j = 0; j < k; j++)
      {
         if((k + j + 1) % 2 == info.fieldIndex)
         {
            std::size_t n = k/2 - j/2;
            if(info.fieldIndex == 0)
            {
               n -= (k+1) % 2;
            }
            else
            {
               n -= 1;
            }
            std::size_t l = m_ + j;
            if(n <= maxN && l <= maxL - info.fieldIndex)
            {
               perm.emplace_back(bi, (l-m)*(maxN+1) + n);
            }
         }
         bi++;
      }
   }

   // Sort on first entry
   std::sort(perm.begin(), perm.end());
}

template <typename T>
void InviscidCoordinator::initSolver(const DiagnosticInfo& info, T& solvers)
{
   auto& solData = solvers.at(info.solverIndex);
   auto spSolver = std::get<0>(solData);
   if (!spSolver->isInitialized())
   {
      if(info.cols != 1)
      {
         throw std::logic_error("Data for Coriolis solver is not ordered properly");
      }
      if(!info.pExtra)
      {
         throw std::logic_error("Extra diagnostic information is missing");
      }
      auto&& L = info.pExtra->maxL;
      auto m_ = std::max(info.pExtra->m,static_cast<std::size_t>(1));;
      auto rows = (L + 2 - m_)*(L + 1 - m_)/2;
      spSolver->addStorage(rows, 1);
      spSolver->initMatrices();
      spSolver->buildOperators(info.ops, info.pExtra->m, info.pExtra->maxL, rows);
      spSolver->setInitialized();
      spSolver->initSolver();
      spSolver->zeroSolver();
   }
}

template <typename T>
std::pair<bool, MHDFloat> InviscidCoordinator::runSolvers(const std::size_t timeId, T& solvers)
{
   std::pair<bool, MHDFloat> status = std::make_pair(false, -1.0);
   for (auto& tsData: solvers)
   {
      auto& ts = *std::get<0>(tsData.second);
      auto& meta = std::get<1>(tsData.second);
      if(meta.timeId == timeId)
      {
         bool solving = false;
         do
         {
            // Prepare solve of linear system
            bool needSolve = ts.preSolve();

            if (needSolve)
            {
               // Solve linear system
               ts.solve();

               // Work on fields after solve
               solving = ts.postSolve();
            }
            else
            {
               solving = false;
            }

         } while (solving);
      }
   }

   return status;
}

} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
