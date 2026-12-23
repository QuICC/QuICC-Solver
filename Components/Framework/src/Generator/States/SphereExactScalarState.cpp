/**
 * @file SphereExactScalarState.cpp
 * @brief Source of the implementation of the equation to generate an exact scalar solution in a sphere
 */

// System includes
//

// Project includes
//
#include "QuICC/Generator/States/SphereExactScalarState.hpp"
#include "QuICC/PhysicalKernels/IPhysicalKernel.hpp"
#include "Types/Typedefs.hpp"
#include "Types/Math.hpp"
#include "QuICC/SolveTiming/After.hpp"
#include "QuICC/PhysicalKernels/DoNothing.hpp"
#include "QuICC/PhysicalKernels/MakeConstant.hpp"
#include "QuICC/PhysicalKernels/MakeRandom.hpp"
#include "QuICC/SpectralKernels/Set3DModes.hpp"
#include "QuICC/Generator/States/Kernels/Sphere/ScalarHarmonic.hpp"
#include "QuICC/Transform/Path/Scalar.hpp"

namespace QuICC {

namespace Equations {

   SphereExactScalarState::SphereExactScalarState(SharedEquationParameters spEqParams, SpatialScheme::SharedCISpatialScheme spScheme, std::shared_ptr<Model::IModelBackend> spBackend)
      : IScalarEquation(spEqParams,spScheme,spBackend), mBwdPathId(Transform::Path::Scalar::id()), mFwdPathId(Transform::Path::Scalar::id()), mSchemeId(0)
   {
   }

   void SphereExactScalarState::setBackwardPath(const std::size_t pathId)
   {
      this->mBwdPathId = pathId;
   }

   void SphereExactScalarState::setForwardPath(const std::size_t pathId)
   {
      this->mFwdPathId = pathId;
   }

   void SphereExactScalarState::setIdentity(const std::size_t name, const std::size_t schemeId)
   {
      // Set the name
      this->setName(name);

      this->mSchemeId = schemeId;

      // Set the variable requirements
      this->setRequirements();
   }

   void SphereExactScalarState::setPhysicalKernel(Physical::Kernel::SharedIPhysicalKernel spKernel)
   {
      this->mspPhysKernel = spKernel;
   }

   void SphereExactScalarState::setPhysicalNoise(const MHDFloat level)
   {
      auto spKernel = std::make_shared<Physical::Kernel::MakeRandom>();
      spKernel->init(level);
      this->mspPhysKernel = spKernel;
   }

   void SphereExactScalarState::setPhysicalConstant(const MHDFloat value)
   {
      auto spKernel = std::make_shared<Physical::Kernel::MakeConstant>();
      spKernel->init(value);
      this->mspPhysKernel = spKernel;
   }

   void SphereExactScalarState::setSpectralModes(const Spectral::Kernel::Complex3DMapType& modes)
   {
      auto spKernel = std::make_shared<Spectral::Kernel::Set3DModes>(this->ss().has(SpatialScheme::Feature::ComplexSpectrum));
      spKernel->init(modes);
      this->setSrcKernel(FieldComponents::Spectral::SCALAR, spKernel);
   }

   void SphereExactScalarState::setCoupling()
   {
      bool hasNL = false;
      bool hasSource = false;
      if(this->mspPhysKernel)
      {
         hasNL = true;
      }

      if(this->mSrcKernel.size() > 0)
      {
         hasSource = true;
      }

      auto features = defaultCouplingFeature();
      features.at(CouplingFeature::Nonlinear) = hasNL;
      features.at(CouplingFeature::Source) = hasSource;
      features.at(CouplingFeature::AllowExplicit) = false;

      this->defineCoupling(FieldComponents::Spectral::SCALAR, CouplingInformation::TRIVIAL, 0, features);
   }

   void SphereExactScalarState::initConstraintKernel(const std::shared_ptr<std::vector<Array> > spMesh)
   {
      for(auto it = this->mConstraintKernel.begin(); it != this->mConstraintKernel.end(); ++it)
      {
         it->second->setField(this->name(), this->spUnknown());
         it->second->setResolution(this->spRes());
      }
   }

   void SphereExactScalarState::initNLKernel(const bool force)
   {
      // Initialize if empty or forced
      if(force || !this->mspNLKernel)
      {
         if(this->mspPhysKernel)
         {
            this->mspNLKernel = this->mspPhysKernel;
         }
         else if(this->mSrcKernel.size() > 0 || this->mConstraintKernel.size() > 0)
         {
            // Pure spectral state is used
            auto spNLKernel = std::make_shared<Physical::Kernel::DoNothing>();
            this->mspNLKernel = spNLKernel;
         } else
         {
            throw std::logic_error("Unknown exact state");
         }

         // Set resolution
         this->mspNLKernel->setResolution(this->spRes());
      }
   }

   void SphereExactScalarState::setRequirements()
   {
      // Set solver timing
      this->setSolveTiming(SolveTiming::After::id());

      // Forward transform generates field values
      this->setForwardPathsType(FWD_IS_FIELD);

      // Get reference to spatial scheme
      const auto& ss = this->ss();

      // Add unknown to requirements: is scalar?
      auto& req = this->mRequirements.addField(this->name(), FieldRequirement(true, ss.spectral(), ss.physical()));
      req.enableSpectral();
      if(this->mSchemeId != 0)
      {
         req.updateSchemeId(this->mSchemeId);
      }
      else
      {
         req.enablePhysical();
      }
   }

   std::vector<Transform::TransformPath> SphereExactScalarState::backwardPaths()
   {
      return this->defaultBackwardPaths(this->mBwdPathId);
   }

   void SphereExactScalarState::setNLComponents()
   {
      this->addNLComponent(FieldComponents::Spectral::SCALAR, this->mFwdPathId);
   }

}
}
