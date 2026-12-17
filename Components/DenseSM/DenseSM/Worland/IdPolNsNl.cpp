/**
 * @file IdPolNsNl.cpp
 * @brief Source of the implementation of dense identity operator operator for poloidal Navier-Stokes nonlinear term
 */

// System includes
//
#include <cassert>
#include <stdexcept>

// Project includes
//
#include "Types/Internal/Math.hpp"
#include "DenseSM/Worland/IdPolNsNl.hpp"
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

IdPolNsNl::IdPolNsNl(const int rows, const int cols, const Scalar_t alpha,
   const Scalar_t dBeta, const int l, const std::size_t bcId, const FieldComponents::Spectral::Id compId, const ModeId mId) :
    ITauOperator(rows, cols, alpha, dBeta, l, bcId, compId, static_cast<std::size_t>(mId))
{
}

void IdPolNsNl::buildOpImpl(Internal::Matrix& mat, const int rows,
   const int cols) const
{
   const auto bcId = this->mBId;
   const auto comp = this->mCompId;
   const ModeId mId = static_cast<ModeId>(this->mMId);

   if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::NoSlip::id() && comp == FieldComponents::Spectral::POL)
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
   else if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::StressFree::id() && comp == FieldComponents::Spectral::POL)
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
   else if(mId == ModeId::GalerkinWorland && bcId == Bc::Name::NoPenetration::id() && comp == FieldComponents::Spectral::POL)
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

      Basis::OrthogonalValue G(this->mL, Basis::OrthoId::PolSphEnergy, 1.0);
      G.basis(opFwd, igrid, iweights);

      Scalar_t laplh = -Scalar_t(this->mL*(this->mL+1));
      mat = laplh*(opFwd.transpose() * opBwd);
   }
   else
   {
      throw std::logic_error("DenseSM::Worland::IdPolNsNl: Not yet implemented");
   }
}

} // namespace Worland
} // namespace DenseSM
} // namespace QuICC
