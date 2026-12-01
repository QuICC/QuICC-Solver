/**
 * @file Id.cpp
 * @brief Source of the implementation of dense identity operator operator
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/Id.hpp"
#include "DenseSM/Worland/Basis/OrthogonalValue.hpp"
#include "DenseSM/Worland/Basis/OrthogonalValueD1.hpp"
#include "DenseSM/Worland/Basis/OrthogonalValueD2.hpp"
#include "DenseSM/Worland/Basis/OrthogonalInsulating.hpp"
#include "DenseSM/Worland/Basis/OrthogonalR1D1DivR1.hpp"
#include "QuICC/Polynomial/Worland/Evaluator/Set.hpp"
#include "QuICC/Polynomial/Worland/Wnl.hpp"
#include "QuICC/Polynomial/Worland/dWnl.hpp"
#include "QuICC/Polynomial/Worland/slaplWnl.hpp"
#include "QuICC/Polynomial/Worland/WorlandTypes.hpp"
#include "Types/Internal/Typedefs.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

Id::Id(const int rows, const int cols, const Scalar_t alpha,
   const Scalar_t dBeta, const int l, const std::size_t bId) :
    ITauOperator(rows, cols, alpha, dBeta, l, bId)
{
}

Id::Id(const int rows, const int cols, const Scalar_t alpha,
   const Scalar_t dBeta, const int l, const OrthoId bId) :
    ITauOperator(rows, cols, alpha, dBeta, l, static_cast<std::size_t>(bId))
{
}


void Id::buildOpImpl(Internal::Matrix& mat, const int rows,
   const int cols) const
{
   OrthoId bid = static_cast<OrthoId>(this->mBId);

   if(bid == OrthoId::Worland ||
      bid == OrthoId::ScaValueSphEnergy ||
      bid == OrthoId::TorValueSphEnergy||
      bid == OrthoId::PolInsulatingSphEnergy ||
      bid == OrthoId::PolNoSlipSphEnergy)
   {
      mat = Internal::Matrix::Identity(rows, cols);
   }
   else if(bid == OrthoId::ScaValueSphEnergyWorland)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::Wnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalValue G(this->mL, Basis::OrthoId::ScaSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      mat = opFwd.transpose() * opBwd;
   }
   else if(bid == OrthoId::TorValueSphEnergyWorland)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::Wnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalValue G(this->mL, Basis::OrthoId::TorSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(bid == OrthoId::TorStressFreeSphEnergyWorland)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::Wnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalR1D1DivR1 G(this->mL, Basis::OrthoId::TorSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(bid == OrthoId::PolNoSlipSphEnergyWorland)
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

      Basis::OrthogonalValueD1 G(this->mL, Basis::OrthoId::PolSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = -Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(bid == OrthoId::PolNoSlipSphEnergyNoLaplWorland)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::Wnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalValueD1 G(this->mL, Basis::OrthoId::PolSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = -Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(bid == OrthoId::PolStressFreeSphEnergyWorland)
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

      Basis::OrthogonalValueD2 G(this->mL, Basis::OrthoId::PolSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = -Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(bid == OrthoId::PolStressFreeSphEnergyNoLaplWorland)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+3) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::Wnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

      Internal::Matrix opFwd(igrid.size(), this->rows());

      Basis::OrthogonalValueD2 G(this->mL, Basis::OrthoId::PolSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = -Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else if(bid == OrthoId::PolInsulatingSphEnergyWorland)
   {
      namespace ev = Polynomial::Worland::Evaluator;
      const int nR = (2 * (this->rows()+2) + this->mL);

      Internal::Array igrid, iweights;
      Polynomial::Worland::worland_sphenergy_t::Rule quad;
      quad.computeQuadrature(igrid, iweights, nR);

      Polynomial::Worland::slaplWnl bW;
      Internal::Matrix opBwd(igrid.size(), this->rows());
      bW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, igrid,
            Internal::Array(), ev::Set());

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
      for(int j = 0; j < mat.cols(); j++)
      {
         for(int i = 0; i < mat.rows(); i++)
         {
            mat(i,j) += laplh*Scalar_t(this->mL+1)*opFwd(0,i)*opBwd(0,j);
         }
      }
      bcdW.compute<Internal::MHDFloat>(opBwd, opBwd.cols(), this->mL, bgrid,
            Internal::Array(), ev::Set());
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
      throw std::logic_error("Not yet implemented");
   }
}

} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
