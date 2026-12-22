/**
 * @file SparseCoordinatorData.cpp
 * @brief Implementation of the base for a general sparse solver coordinator
 */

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
#include "DiagnosticSolver/InviscidCoriolis/InviscidCoordinator.hpp"
#include "Types/Typedefs.hpp"
#include "View/ViewDense.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace InviscidCoriolis {

void InviscidCoordinator::init(const std::vector<DiagnosticInfo>& infos)
{
   //
   // Create solvers
   //

   DebuggerMacro_msg("Creating " + std::to_string(infos.size()) + " solvers",
      2);
   for (auto&& info: infos)
   {
      if (info.isComplex)
      {
         this->addSolver(info, this->mComplexSolvers);
      }
      else
      {
         this->addSolver(info, this->mRealSolvers);
      }
   }
   DebuggerMacro_msg("... done", 2);

   //
   // Update the start rows
   //

   DebuggerMacro_msg(
      "Updating start row for " + std::to_string(infos.size()) + " solvers", 2);
   for (auto&& info: infos)
   {
      if (info.isComplex)
      {
         this->updateStartRow(info, this->mComplexSolvers);
      }
      else
      {
         this->updateStartRow(info, this->mRealSolvers);
      }
   }
   DebuggerMacro_msg("... done", 2);

   //
   // Update the permutations
   //

   DebuggerMacro_msg(
      "Updating permutations for " + std::to_string(infos.size()) + " solvers", 2);
   for (auto&& info: infos)
   {
      if (info.isComplex)
      {
         this->updatePermutations(info, this->mComplexSolvers);
      }
      else
      {
         this->updatePermutations(info, this->mRealSolvers);
      }
   }
   DebuggerMacro_msg("... done", 2);

   //
   // Init solvers
   //

   DebuggerMacro_msg(
      "Initializing " + std::to_string(infos.size()) + " solvers", 2);
   for (auto&& info: infos)
   {
      if (info.isComplex)
      {
         this->initSolver(info, this->mComplexSolvers);
      }
      else
      {
         this->initSolver(info, this->mRealSolvers);
      }
   }
   DebuggerMacro_msg("... done", 2);
}

void InviscidCoordinator::updateRhs(const DiagnosticInfo& info,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& rhs)
{
   if (info.isComplex)
   {
      assert(this->mComplexSolvers.count(info.solverIndex) > 0);
      auto& solData = this->mComplexSolvers.at(info.solverIndex);
      auto spSolver = std::get<0>(solData);
      auto& meta = std::get<1>(solData);
      auto& perm = meta.perms.at(info.fieldIndex);
      assert(meta.perms.size() > info.fieldIndex);
      spSolver->addRhs(rhs, perm);
   }
   else
   {
      assert(this->mRealSolvers.count(info.solverIndex) > 0);
      auto& solData = this->mRealSolvers.at(info.solverIndex);
      auto spSolver = std::get<0>(solData);
      auto& meta = std::get<1>(solData);
      assert(meta.perms.size() > info.fieldIndex);
      auto& perm = meta.perms.at(info.fieldIndex);
      spSolver->addRhs(rhs, perm);
   }
}

   void InviscidCoordinator::updateSolution(const DiagnosticInfo& info, const View::View<MHDComplex, View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& sol)
   {
      if(info.isComplex)
      {
         assert(this->mComplexSolvers.count(info.solverIndex) > 0);
         auto& solData = this->mComplexSolvers.at(info.solverIndex);
         auto spSolver = std::get<0>(solData);
         auto& meta = std::get<1>(solData);
         assert(meta.perms.size() > info.fieldIndex);
         auto& perm = meta.perms.at(info.fieldIndex);
         spSolver->setSolution(sol, perm);
         spSolver->updateSolutions();
      }
      else
      {
         assert(this->mRealSolvers.count(info.solverIndex) > 0);
         auto& solData = this->mRealSolvers.at(info.solverIndex);
         auto spSolver = std::get<0>(solData);
         auto& meta = std::get<1>(solData);
         assert(meta.perms.size() > info.fieldIndex);
         auto& perm = meta.perms.at(info.fieldIndex);
         spSolver->setSolution(sol, perm);
         spSolver->updateSolutions();
      }
   }

   void InviscidCoordinator::updateSolution(const DiagnosticInfo& info, const std::vector<std::tuple<MHDComplex, int, int>>& corr)
   {
      if(info.isComplex)
      {
         assert(this->mComplexSolvers.count(info.solverIndex) > 0);
         auto& solData = this->mComplexSolvers.at(info.solverIndex);
         auto spSolver = std::get<0>(solData);
         auto& meta = std::get<1>(solData);
         assert(meta.perms.size() > info.fieldIndex);
         auto& perm = meta.perms.at(info.fieldIndex);
         spSolver->correctSolution(corr, perm);
         spSolver->updateSolutions();
      }
      else
      {
         assert(this->mRealSolvers.count(info.solverIndex) > 0);
         auto& solData = this->mRealSolvers.at(info.solverIndex);
         auto spSolver = std::get<0>(solData);
         auto& meta = std::get<1>(solData);
         assert(meta.perms.size() > info.fieldIndex);
         auto& perm = meta.perms.at(info.fieldIndex);
         spSolver->correctSolution(corr, perm);
         spSolver->updateSolutions();
      }
   }

void InviscidCoordinator::getSolution(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& sol,
   const DiagnosticInfo& info)
{
   if (info.isComplex)
   {
      assert(this->mComplexSolvers.count(info.solverIndex) > 0);
      auto& solData = this->mComplexSolvers.at(info.solverIndex);
      auto spSolver = std::get<0>(solData);
      auto& meta = std::get<1>(solData);
      assert(meta.perms.size() > info.fieldIndex);
      auto& perm = meta.perms.at(info.fieldIndex);
      spSolver->getSolution(sol, perm);
   }
   else
   {
      assert(this->mRealSolvers.count(info.solverIndex) > 0);
      auto& solData = this->mRealSolvers.at(info.solverIndex);
      auto spSolver = std::get<0>(solData);
      auto& meta = std::get<1>(solData);
      assert(meta.perms.size() > info.fieldIndex);
      auto& perm = meta.perms.at(info.fieldIndex);
      spSolver->getSolution(sol, perm);
   }
}

void InviscidCoordinator::clearSolvers()
{
   for (auto& tsData: this->mRealSolvers)
   {
      auto& ts = *std::get<0>(tsData.second);
      ts.zeroSolver();
   }

   for (auto& tsData: this->mComplexSolvers)
   {
      auto& ts = *std::get<0>(tsData.second);
      ts.zeroSolver();
   }
}

void InviscidCoordinator::solveSystems(const std::size_t timeId)
{
   // Run complex solvers
   DebuggerMacro_msg("Running complex solvers", 6);
   std::pair<bool, MHDFloat> zStatus = this->runSolvers(timeId, this->mComplexSolvers);
   DebuggerMacro_msg("... done", 6);

   // Run real solvers
   DebuggerMacro_msg("Running real solvers", 6);
   std::pair<bool, MHDFloat> dStatus = this->runSolvers(timeId, this->mRealSolvers);
   DebuggerMacro_msg("... done", 6);
}

void InviscidCoordinator::updateGeostrophic(const std::vector<MHDFloat>& geo)
{
   for(auto&& solData: this->mComplexSolvers)
   {
      auto spSolver = std::get<0>(solData.second);
      spSolver->setGeostrophic(geo);
   }

   for(auto&& solData: this->mRealSolvers)
   {
      auto spSolver = std::get<0>(solData.second);
      spSolver->setGeostrophic(geo);
   }
}

void InviscidCoordinator::getRhsGeo(std::vector<MHDFloat>& rhs)
{
   for(auto&& solData: this->mComplexSolvers)
   {
      auto spSolver = std::get<0>(solData.second);
      spSolver->getRhsGeo(rhs);
   }

   for(auto&& solData: this->mRealSolvers)
   {
      auto spSolver = std::get<0>(solData.second);
      spSolver->getRhsGeo(rhs);
   }
}

} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
