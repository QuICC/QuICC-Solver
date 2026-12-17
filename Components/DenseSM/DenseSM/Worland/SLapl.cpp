/**
 * @file SLapl.cpp
 * @brief Source of the implementation of spherical laplacian tau operator
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/SLapl.hpp"
#include "DenseSM/Worland/Basis/OrthogonalNoBc.hpp"
#include "DenseSM/Worland/Basis/OrthogonalValue.hpp"
#include "DenseSM/Worland/Basis/OrthogonalValueD1.hpp"
#include "DenseSM/Worland/Basis/OrthogonalValueD2.hpp"
#include "DenseSM/Worland/Basis/OrthogonalInsulating.hpp"
#include "DenseSM/Worland/Basis/OrthogonalR1D1DivR1.hpp"
#include "QuICC/Bc/Name/FixedTemperature.hpp"
#include "QuICC/Bc/Name/FixedFlux.hpp"
#include "QuICC/Bc/Name/NoPenetration.hpp"
#include "QuICC/Bc/Name/NoSlip.hpp"
#include "QuICC/Bc/Name/StressFree.hpp"
#include "QuICC/Bc/Name/Insulating.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/dWnl.hpp"
#include "QuICC/Polynomial/Worland/slaplWnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"
#include "Types/Internal/Typedefs.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

SLapl::SLapl(const int rows, const int cols, const Scalar_t alpha,
   const Scalar_t dBeta, const int l, const std::size_t bcId, const FieldComponents::Spectral::Id compId, const ModeId mId) :
    ITauOperator(rows, cols, alpha, dBeta, l, bcId, compId, static_cast<std::size_t>(mId))
{
}

void SLapl::buildTauOp(Internal::Matrix& mat, const int rows,
   const int cols) const
{
   namespace ev = Polynomial::Worland::Evaluator;
   const int nR = (2 * this->rows() + this->mL);

   Internal::Array igrid, iweights;
   this->computeQuadrature(igrid, iweights, nR);

   Polynomial::Worland::slaplWnl bW;
   Internal::Matrix opBwd(igrid.size(), this->rows());
   bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
         Internal::Array(), ev::Set());

   Polynomial::Worland::Wnl W;
   Internal::Matrix opFwd(igrid.size(), this->rows());
   W.compute<Internal::MHDFloat>(opFwd, opFwd.cols(), this->mL, igrid,
         iweights, ev::Set());

   mat = opFwd.transpose() * opBwd;

   // Prune zeros
   for(int i = 0; i < mat.cols(); i++)
   {
      mat.block(i, i, mat.rows() - i, 1).setZero();
   }
}

void SLapl::buildOpImpl(Internal::Matrix& mat, const int rows,
   const int cols) const
{
   const auto bcId = this->mBId;
   const auto comp = this->mCompId;
   const ModeId mId = static_cast<ModeId>(this->mMId);

   if(mId == ModeId::Worland)
   {
      this->buildTauOp(mat, rows, cols);
   }
   else if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::FixedTemperature::id() && comp == FieldComponents::Spectral::SCALAR)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalValue G(this->mL, Basis::OrthoId::ScaSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      mat = opFwd.transpose() * opBwd;
   }
   else if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::FixedFlux::id() && comp == FieldComponents::Spectral::SCALAR)
   {
      throw std::logic_error("Galerkin basis for flux condition is not yet implemented");
   }
   else if(mId == ModeId::GalerkinWorland && (bcId == Bc::Name::NoPenetration::id()) && comp == FieldComponents::Spectral::TOR)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalNoBc G(this->mL, Basis::OrthoId::TorSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(mId == ModeId::GalerkinWorland && (bcId == Bc::Name::NoSlip::id() || bcId == Bc::Name::Insulating::id()) && comp == FieldComponents::Spectral::TOR)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalValue G(this->mL, Basis::OrthoId::TorSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::StressFree::id() && comp == FieldComponents::Spectral::TOR)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalR1D1DivR1 G(this->mL, Basis::OrthoId::TorSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::NoPenetration::id() && comp == FieldComponents::Spectral::POL)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Matrix tauOp;
      this->buildTauOp(tauOp, rows, cols);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());
      opBwd = opBwd * tauOp;

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalValue G(this->mL, Basis::OrthoId::PolSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = -Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::NoSlip::id() && comp == FieldComponents::Spectral::POL)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Matrix tauOp;
      this->buildTauOp(tauOp, rows, cols);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());
      opBwd = opBwd * tauOp;

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalValueD1 G(this->mL, Basis::OrthoId::PolSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = -Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::StressFree::id() && comp == FieldComponents::Spectral::POL)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Matrix tauOp;
      this->buildTauOp(tauOp, rows, cols);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());
      opBwd = opBwd * tauOp;

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalValueD2 G(this->mL, Basis::OrthoId::PolSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = -Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::Insulating::id() && comp == FieldComponents::Spectral::POL)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+2) + this->mL);

      Internal::Matrix tauOp;
      this->buildTauOp(tauOp, rows, cols);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());
      opBwd = opBwd * tauOp;

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalInsulating G(this->mL, Basis::OrthoId::PolSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = Scalar_t(this->mL*(this->mL+1));
      mat = -laplh*(opFwd.transpose() * opBwd);

      // Add boundary term
      Internal::Array bgrid = Internal::Array::Ones(1);

      G.basis(opFwd, bgrid, Internal::Array());

      opBwd.resize(bgrid.size(), this->rows());
      Polynomial::Worland::Wnl bcW;
      bcW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, bgrid,
            Internal::Array(), ev::Set());
      Polynomial::Worland::dWnl bcdW;
      opBwd = opBwd * tauOp;
      for(int j = 0; j < mat.cols(); j++)
      {
         for(int i = 0; i < mat.rows(); i++)
         {
            mat(i,j) += laplh*Scalar_t(this->mL+1)*opFwd(0,i)*opBwd(0,j);
         }
      }
      bcdW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, bgrid,
            Internal::Array(), ev::Set());
      opBwd = opBwd * tauOp;
      for(int j = 0; j < mat.cols(); j++)
      {
         for(int i = 0; i < mat.rows(); i++)
         {
            mat(i,j) += laplh*opFwd(0,i)*opBwd(0,j);
         }
      }
   }
   else
   {
      throw std::logic_error("DenseSM::Worland::SLapl: Not yet implemented");
   }
}

} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
