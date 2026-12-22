/**
 * @file Interface.cpp
 * @brief Implementation of the inviscid coriolis coordinator
 */

// System includes
//

// Project includes
//
#include "DiagnosticSolver/InviscidCoriolis/Interface.hpp"
#include "Profiler/Interface.hpp"
#include "QuICC/Debug/DebuggerMacro.h"
#include "QuICC/Enums/Dimensions.hpp"
#include "QuICC/PhysicalNames/GeostrophicFlow.hpp"
#include "QuICC/SolveTiming/Never.hpp"
#include "QuICC/SolveTiming/After.hpp"
#include "QuICC/SolveTiming/Before.hpp"

#define QUICC_DETAIL_PROF_LVL 3

namespace QuICC {

namespace DiagnosticSolver {

namespace InviscidCoriolis {

Interface::Interface(const ScalarEquation_range& scalEq,
   const VectorEquation_range& vectEq, Pseudospectral::Coordinator& pseudo) :
    DiagnosticSolver::Interface(scalEq, vectEq, pseudo), mSolveTime(SolveTiming::Never::id())
{
   // Initialize view storage
   _mem = std::make_shared<QuICC::Memory::Cpu::NewDelete>();

   std::cerr << "#################################################"
             << std::endl;
   std::cerr << "#################################################"
             << std::endl;
   std::cerr << "INITIALIZING Inviscid Coriolis DIAGNOSTIC SOLVER" << std::endl;
   std::cerr << "#################################################"
             << std::endl;
   std::cerr << "#################################################"
             << std::endl;

   std::vector<DiagnosticInfo> infos;
   this->translate(infos, scalEq, vectEq);

   this->mSolverCoord.init(infos);

   this->mTransCoord = std::make_shared<Solver::TransposeCoordinator>();
}

void Interface::translate(std::vector<DiagnosticInfo>& infos,
   const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq)
{
   auto addInfo = [](auto& infos, auto&& eq_range)
   {
      SpectralFieldId myId;

      // Loop over range
      for (auto& eqIt: make_range(eq_range))
      {
         for (auto& compIt: make_range(eqIt->spectralRange()))
         {
            // Get field identity
            myId = std::make_pair(eqIt->name(), compIt);

            const auto& cinfo = eqIt->couplingInfo(myId.second);

            if (eqIt->solveTiming() == SolveTiming::Before::id() ||
                eqIt->solveTiming() == SolveTiming::After::id())
            {
               DebuggerMacro_msg(
                  "Creating diagnostic solver for " +
                     PhysicalNames::Coordinator::tag(eqIt->name()) + "(" +
                     Tools::IdToHuman::toString(
                        static_cast<FieldComponents::Spectral::Id>(compIt)) +
                     ")",
                  2);

               const Resolution& res = eqIt->res();

               for (std::size_t i = cinfo.fieldStart();
                  i < static_cast<std::size_t>(cinfo.nSystems()); i++)
               {
                  auto info = createInfo(cinfo, i);

                  info.pExtra = std::make_shared<ExtraDiagnosticInfo>();
                  auto eigs = cinfo.couplingTools().getIndexes(res, info.idx);
                  assert(eigs.size() == 1);
                  info.pExtra->m = static_cast<std::size_t>(eigs.at(0));
                  info.pExtra->maxN = res.sim().dim(Dimensions::Simulation::SIM1D, Dimensions::Space::SPECTRAL) - 1;
                  info.pExtra->maxL = res.sim().dim(Dimensions::Simulation::SIM2D, Dimensions::Space::SPECTRAL) - 1;
                  info.pExtra->maxM = res.sim().dim(Dimensions::Simulation::SIM3D, Dimensions::Space::SPECTRAL) - 1;
                  info.pExtra->timeId = eqIt->solveTiming();

                  // Set operators
                  buildMatrixWrapper(info.ops, eqIt, myId.second, i);

                  infos.push_back(info);
               }
            }
         }
      }
   };

   addInfo(infos, scalEq);
   addInfo(infos, vectEq);
}

void Interface::setSolveTime(const std::size_t timeId)
{
   this->mSolveTime = timeId;
}

void Interface::solve(const ScalarEquation_range& scalEq,
   const VectorEquation_range& vectEq, const ScalarVariable_map& scalVar,
   const VectorVariable_map& vectVar)
{
   // Get geostrophic flow variable
   std::visit(
      [&](auto&& sp)
      {
         if(!sp)
         {
            this->mGeoFlow = scalVar.at(PhysicalNames::GeostrophicFlow::id());
         }
      }, this->mGeoFlow);

   // Update the equation input to linear solver
   this->getInput(scalEq, vectEq);

   // Update Geostrophic flow
   this->getGeo();

   // Solve all the linear systems
   this->mSolverCoord.solveSystems(this->mSolveTime);

   // Transfer timestep output back to equations
   this->transferOutput(scalEq, vectEq);

   // Transfer Geostrophic flow RHS
   this->transferGeo();

   // Clear the solver RHS
   this->mSolverCoord.clearSolvers();
}

void Interface::printInfo(std::ostream& stream)
{
   std::string info = "InviscidCoriolis";
   this->printInfo(stream, info);
}

void Interface::getExplicitInput(const std::size_t opId,
   const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq,
   const ScalarVariable_map& scalVar, const VectorVariable_map& vectVar)
{
   Profiler::RegionFixture<2> fix("Diagnostic-explicitInput");

   auto processInput = [this](auto&& eq_range, const std::size_t opId,
                          const ScalarVariable_map& scalVar,
                          const VectorVariable_map& vectVar)
   {
      // Storage for information and identity
      SpectralFieldId myId;

      // Loop over all equations
      for (auto& eqIt: make_range(eq_range))
      {
         for (auto& compIt: make_range(eqIt->spectralRange()))
         {
            // Get field identity
            myId = std::make_pair(eqIt->name(), compIt);

            const auto& cinfo = eqIt->couplingInfo(myId.second);

            if (eqIt->solveTiming() == this->mSolveTime)
            {
               DebuggerMacro_msg(
                  "Get explicit input for diagnostic solver for " +
                     PhysicalNames::Coordinator::tag(myId.first) + "(" +
                     Tools::IdToHuman::toString(
                        static_cast<FieldComponents::Spectral::Id>(
                           myId.second)) +
                     ")",
                  6);

               // Build range of operator
               auto r = make_range(cinfo.explicitRange(opId));

#ifdef QUICC_DEBUG
               if (r.size() == 0)
               {
                  DebuggerMacro_msg("(Nothing)", 7);
               }
#endif // QUICC_DEBUG

               if (r.size() > 0)
               {
                  // Allocate temporary storage
                  std::uint32_t mem_size = 0;
                  for (std::size_t i = cinfo.fieldStart();
                     i < static_cast<std::size_t>(cinfo.nSystems()); i++)
                  {
                     mem_size = std::max(mem_size,
                        static_cast<std::uint32_t>(cinfo.galerkinN(i)) *
                           static_cast<std::uint32_t>(cinfo.rhsCols(i)));
                  }
                  Memory::MemBlock<MHDComplex> data(mem_size, this->_mem.get());


                  // Loop over explicit fields
                  std::variant<const Framework::Selector::ScalarField<MHDFloat> *, const Framework::Selector::ScalarField<MHDComplex> *>  pField;
                  for (auto& fIt: r)
                  {
                     DebuggerMacro_msg(
                        "Add " + ModelOperator::Coordinator::tag(opId) +
                           " term from " +
                           PhysicalNames::Coordinator::tag(fIt.first) + "(" +
                           Tools::IdToHuman::toString(
                              static_cast<FieldComponents::Spectral::Id>(
                                 fIt.second)) +
                           ")",
                        7);

                     if(fIt.second == FieldComponents::Spectral::SCALAR)
                     {
                        std::visit(
                              [&](auto&& p)
                              {
                                 pField = this->mTransCoord->apply(p->dom(0).res(), eqIt->res(), p->dom(0).perturbation());
                              }, scalVar.find(fIt.first)->second);
                     } else
                     {
                        std::visit(
                              [&](auto&& p)
                              {
                                 pField = this->mTransCoord->apply(p->dom(0).res(), eqIt->res(), p->dom(0).perturbation().comp(fIt.second));
                              }, vectVar.find(fIt.first)->second);
                     }

                     // Get solver input
                     for (std::size_t i = cinfo.fieldStart();
                        i < static_cast<std::size_t>(cinfo.nSystems()); i++)
                     {
                        auto info = createInfo(cinfo, i);

                        // Copy field values into timestepper input
                        DecoupledZMatrix tmp(cinfo.galerkinN(i), cinfo.rhsCols(i));
                        tmp.setZero();

                        std::variant<const SparseMatrix*, const SparseMatrixZ*>
                           vpOp;
                        // Compute with complex linear operator
                        if (eqIt->hasExplicitZTerm(opId, myId.second, fIt))
                        {
                           // Create pointer to sparse operator
                           vpOp =
                              &eqIt
                                  ->template explicitOperators<SparseMatrixZ>(
                                     opId, myId.second, fIt)
                                  .at(i);
                        }

                        // Compute with real linear operator
                        if (eqIt->hasExplicitDTerm(opId, myId.second, fIt))
                        {
                           // Create pointer to sparse operator
                           vpOp =
                              &eqIt
                                  ->template explicitOperators<SparseMatrix>(
                                     opId, myId.second, fIt)
                                  .at(i);
                        }

                        // Get explicit input
                        std::visit(
                           [&](auto&& p, auto pOp)
                           {
                              Equations::addExplicitTerm(eqIt->res(), cinfo,
                                 *pOp, tmp, 0, *p, i,
                                 false, false);
                           },
                           pField, vpOp);

                        std::uint32_t mem_rows =
                           static_cast<std::uint32_t>(cinfo.galerkinN(i));
                        std::uint32_t mem_cols =
                           static_cast<std::uint32_t>(cinfo.rhsCols(i));
                        using dense2D =
                           View::DimLevelType<View::dense_t, View::dense_t>;
                        std::array<std::uint32_t, 2> dimensions{mem_rows,
                           mem_cols};
                        View::View<MHDComplex, View::Attributes<dense2D>> tmpView(
                           data, dimensions);
                        details::computeSet(tmpView, tmp, 0);

                        this->mSolverCoord.updateRhs(info, tmpView);
                     }
                  }
               }
            }
         }
      }
   };

   processInput(scalEq, opId, scalVar, vectVar);
   processInput(vectEq, opId, scalVar, vectVar);
}

void Interface::getInput(const ScalarEquation_range& scalEq,
   const VectorEquation_range& vectEq)
{
   Profiler::RegionFixture<2> fix("Diagnostic-input");

   auto processInput = [this](auto&& eq_range)
   {
      // Storage for information and identity
      SpectralFieldId myId;

      // Loop over all scalar equations
      for (auto& eqIt: make_range(eq_range))
      {
         for (auto& compIt: make_range(eqIt->spectralRange()))
         {
            // Get field identity
            myId = std::make_pair(eqIt->name(), compIt);

            const auto& cinfo = eqIt->couplingInfo(myId.second);

            if (eqIt->solveTiming() == this->mSolveTime && (cinfo.hasSource() || cinfo.hasNonlinear()))
            {
               // Apply constraint on solution
               eqIt->applyConstraint(myId.second, SolveTiming::Before::id());

               Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                  "Diagnostic-input:allocateTemp");
               // Allocate temporary storage
               std::uint32_t mem_size = 0;
               for (std::size_t i = cinfo.fieldStart();
                  i < static_cast<std::size_t>(cinfo.nSystems()); i++)
               {
                  mem_size = std::max(mem_size,
                     static_cast<std::uint32_t>(cinfo.galerkinN(i)) *
                        static_cast<std::uint32_t>(cinfo.rhsCols(i)));
               }
               Memory::MemBlock<MHDComplex> data(mem_size, this->_mem.get());
               Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                  "Diagnostic-input:allocateTemp");

               DebuggerMacro_msg(
                  "Get diagnostic solver input for " +
                     PhysicalNames::Coordinator::tag(myId.first) + "(" +
                     Tools::IdToHuman::toString(
                        static_cast<FieldComponents::Spectral::Id>(
                           myId.second)) +
                     ")",
                  6);

               // Get diagnostic solver input
               for (std::size_t i = cinfo.fieldStart();
                  i < static_cast<std::size_t>(cinfo.nSystems()); i++)
               {
                  Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-input:createInfo");
                  auto info = createInfo(cinfo, i);
                  Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-input:createInfo");

                  Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-input:setupView");
                  std::uint32_t mem_rows =
                     static_cast<std::uint32_t>(cinfo.galerkinN(i));
                  std::uint32_t mem_cols =
                     static_cast<std::uint32_t>(cinfo.rhsCols(i));
                  using dense2D =
                     View::DimLevelType<View::dense_t, View::dense_t>;
                  std::array<std::uint32_t, 2> dimensions{mem_rows, mem_cols};
                  View::View<MHDComplex, View::Attributes<dense2D>> tmpView(
                     data, dimensions);
                  Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-input:setupView");

                  Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-input:copyNonlinear");
                  // Copy field values into diagnostic solver input
                  if (cinfo.hasNonlinear())
                  {
                     std::visit(
                        [&](auto&& p)
                        {
                           Equations::copyUnknown(eqIt->res(),
                              eqIt->couplingInfo(myId.second),
                              p->dom(0).perturbation().comp(myId.second),
                              tmpView, i, 0, true, true, false);
                        },
                        eqIt->spUnknown());
                  }
                  Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-input:copyNonlinear");

                  // Add source term
                  if (cinfo.hasSource())
                  {
                     std::visit(
                        [&](auto&& p)
                        {
                           Equations::addSource(eqIt->res(), cinfo,
                              eqIt->spSourceKernel(myId.second),
                              p->dom(0).perturbation().comp(myId.second),
                              tmpView, i, 0);
                        },
                        eqIt->spUnknown());
                  }

                  Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-input:updateRhs");
                  this->mSolverCoord.updateRhs(info, tmpView);
                  Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-input:updateRhs");
               }
            }
         }
      }
   };

   processInput(scalEq);
   processInput(vectEq);
}

void Interface::transferOutput(const ScalarEquation_range& scalEq,
   const VectorEquation_range& vectEq)
{
   Profiler::RegionFixture<2> fix("Diagnostic-output");

   auto processOutput = [this](auto&& eq_range)
   {
      // Storage for information and identity
      SpectralFieldId myId;

      // Loop over all scalar equations
      for (auto& eqIt: make_range(eq_range))
      {
         for (auto& compIt: make_range(eqIt->spectralRange()))
         {
            // Get field identity
            myId = std::make_pair(eqIt->name(), compIt);

            const auto& cinfo = eqIt->couplingInfo(myId.second);

            if (eqIt->solveTiming() == this->mSolveTime)
            {
               DebuggerMacro_msg(
                  "Get diagnostic solver solution for " +
                     PhysicalNames::Coordinator::tag(myId.first) + "(" +
                     Tools::IdToHuman::toString(
                        static_cast<FieldComponents::Spectral::Id>(
                           myId.second)) +
                     ")",
                  6);

               Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                  "Diagnostic-output:setZero");
               // return zero
               for (std::size_t i = 0;
                  i < static_cast<std::size_t>(cinfo.fieldStart()); i++)
               {
                  DecoupledZMatrix tmp(cinfo.galerkinN(i), cinfo.rhsCols(i));
                  tmp.setZero();

                  const SparseMatrix* pOp;
                  if (cinfo.isGalerkin())
                  {
                     pOp = &eqIt->galerkinStencils(myId.second).at(i);
                  }
                  std::visit(
                     [&](auto&& p)
                     {
                        Equations::storeSolution(
                           p->rDom(0).rPerturbation().rComp(myId.second),
                           eqIt->res(), cinfo, pOp,
                           eqIt->spSolutionUpdater(myId.second), tmp, i, 0);
                     },
                     eqIt->spUnknown());
               }
               Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                  "Diagnostic-output:setZero");

               Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                  "Diagnostic-output:allocateTemp");
               // Allocate temporary storage
               std::uint32_t mem_size = 0;
               for (std::size_t i = cinfo.fieldStart();
                  i < static_cast<std::size_t>(cinfo.nSystems()); i++)
               {
                  mem_size = std::max(mem_size,
                     static_cast<std::uint32_t>(cinfo.galerkinN(i)) *
                        static_cast<std::uint32_t>(cinfo.rhsCols(i)));
               }
               Memory::MemBlock<MHDComplex> data(mem_size, this->_mem.get());
               Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                  "Diagnostic-output:allocateTemp");

               for (std::size_t i = cinfo.fieldStart();
                  i < static_cast<std::size_t>(cinfo.nSystems()); i++)
               {
                  Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-output:createInfo");
                  auto info = createInfo(cinfo, i);
                  Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-output:createInfo");

                  Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-output:getSolution");
                  std::uint32_t mem_rows =
                     static_cast<std::uint32_t>(cinfo.galerkinN(i));
                  std::uint32_t mem_cols =
                     static_cast<std::uint32_t>(cinfo.rhsCols(i));
                  using dense2D =
                     View::DimLevelType<View::dense_t, View::dense_t>;
                  std::array<std::uint32_t, 2> dimensions{mem_rows, mem_cols};
                  View::View<MHDComplex, View::Attributes<dense2D>> tmpView(
                     data, dimensions);
                  this->mSolverCoord.getSolution(tmpView, info);
                  Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-output:getSolution");

                  Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-output:copyView");
                  DecoupledZMatrix tmp(cinfo.galerkinN(i), cinfo.rhsCols(i));
                  details::computeSet(tmp, tmpView, 0);
                  Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-output:copyView");

                  Profiler::RegionStart<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-output:storeSolution");
                  const SparseMatrix* pOp;
                  if (cinfo.isGalerkin())
                  {
                     pOp = &eqIt->galerkinStencils(myId.second).at(i);
                  }
                  std::visit(
                     [&](auto&& p)
                     {
                        Equations::storeSolution(
                           p->rDom(0).rPerturbation().rComp(myId.second),
                           eqIt->res(), cinfo, pOp,
                           eqIt->spSolutionUpdater(myId.second), tmp, i, 0);
                     },
                     eqIt->spUnknown());
                  Profiler::RegionStop<QUICC_DETAIL_PROF_LVL>(
                     "Diagnostic-output:storeSolution");
               }

               // Apply constraint on solution
               auto changedSolution =
                  eqIt->applyConstraint(myId.second, SolveTiming::After::id());

               // Update diagnostic solver solution if constraint modified it
               if (changedSolution)
               {
                  auto corr_ = eqIt->correctionConstraint(myId.second,
                     SolveTiming::After::id());
                  for (std::size_t i = cinfo.fieldStart();
                     i < static_cast<std::size_t>(cinfo.nSystems()); i++)
                  {
                     auto info = createInfo(cinfo, i);

                     // Get effective corrections
                     auto corr = Equations::correctSolution(eqIt->res(), cinfo,
                        corr_, i, 0);

                     this->mSolverCoord.updateSolution(info, corr);
                  }
               }
            }
         }
      }
   };

   processOutput(scalEq);
   processOutput(vectEq);
}

void Interface::getGeo()
{
   if(this->mSolveTime == SolveTiming::Before::id())
   {
      Profiler::RegionFixture<2> fix("Diagnostic-getGeo");

      // Update geostrophic flow
      std::vector<MHDFloat> geo;
      std::visit(
         [&](auto&& p)
         {
            auto nN = p->dom(0).perturbation().profile(0,0).rows();
            geo.reserve(nN);
            for(int i = 0; i < nN; i++)
            {
               auto val = p->dom(0).perturbation().profile(0,0)(i);
               geo.push_back(std::real(val));
            }
         },
         this->mGeoFlow);
      std::cerr<< "SETTING GEO" << std::endl;
      for(auto&& v: geo)
         std::cerr << v << ", ";
      std::cerr << std::endl;
      this->mSolverCoord.updateGeostrophic(geo);
   }
}

void Interface::transferGeo()
{
   if(this->mSolveTime == SolveTiming::Before::id())
   {
      Profiler::RegionFixture<2> fix("Diagnostic-transferGeo");

      // Transfer geostrophic flow RHS
      std::vector<MHDFloat> rhs;
      this->mSolverCoord.getRhsGeo(rhs);
      std::cerr<< "GETTING RHS GEO" << std::endl;
      for(auto&& v: rhs)
         std::cerr << v << ", ";
      std::cerr << std::endl;
      std::visit(
         [&](auto&& p)
         {
            for(std::size_t i = 0; i < rhs.size(); i++)
            {
               p->dom(0).perturbation().profile(0,0)(i) = -rhs.at(i);
            }
         },
         this->mGeoFlow);
   }
}

void buildMatrixWrapper(std::map<std::size_t, DecoupledZSparse>& ops, Equations::SharedIEquation spEq, FieldComponents::Spectral::Id comp,
   const int idx)
{
   auto buildOp = [&](const std::size_t opId, const std::size_t bcId)
   {
      auto ret = ops.insert(std::make_pair(opId, DecoupledZSparse()));
      spEq->buildModelMatrix(ret.first->second, opId, comp, idx, bcId);
   };

   using namespace ModelOperator;
   using namespace ModelOperatorBoundary;

   // Compute model's quasi-inverse operator (without Tau lines)
   buildOp(QuasiInverse::id(), SolverNoTau::id());
}

DiagnosticInfo createInfo(const Equations::CouplingInformation& cinfo,
   const std::size_t idx)
{
   DiagnosticInfo info;
   info.isComplex = cinfo.isComplex();
   info.fieldIndex = cinfo.fieldIndex();
   info.idx = idx;
   info.solverIndex = solverIndex(cinfo.solverIndex(), idx);
   info.rows = cinfo.systemN(idx);
   info.cols = cinfo.rhsCols(idx);
   info.blockN = cinfo.galerkinN(idx);

   return info;
}

std::size_t solverIndex(const std::size_t solverIndex,
   const std::size_t sysIndex)
{
   assert(sysIndex < 10000);

   return 10000 * solverIndex + sysIndex;
}

} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
