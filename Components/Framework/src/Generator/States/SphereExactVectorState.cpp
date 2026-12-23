/**
 * @file SphereExactVectorState.cpp
 * @brief Source of the implementation of the equation to generate an exact vector solution in a sphere
 */

// System includes
//

// Project includes
//
#include "QuICC/Generator/States/SphereExactVectorState.hpp"
#include "QuICC/SpatialScheme/Feature.hpp"
#include "Types/Typedefs.hpp"
#include "Types/Math.hpp"
#include "QuICC/SolveTiming/After.hpp"
#include "QuICC/PhysicalKernels/DoNothing.hpp"
#include "QuICC/PhysicalKernels/MakeConstant.hpp"
#include "QuICC/PhysicalKernels/MakeRandom.hpp"
#include "QuICC/SpectralKernels/Set3DModes.hpp"
#include "QuICC/Transform/Path/TorPol.hpp"

namespace QuICC {

namespace Equations {

   SphereExactVectorState::SphereExactVectorState(SharedEquationParameters spEqParams, SpatialScheme::SharedCISpatialScheme spScheme, std::shared_ptr<Model::IModelBackend> spBackend)
      : IVectorEquation(spEqParams,spScheme,spBackend), mBwdPathId(Transform::Path::TorPol::id()), mFwdPathId(0), mSchemeId(0)
   {
   }

   void SphereExactVectorState::setBackwardPath(const std::size_t pathId)
   {
      this->mBwdPathId = pathId;
   }

   void SphereExactVectorState::setForwardPath(const std::size_t pathId)
   {
      this->mFwdPathId = pathId;
   }

   void SphereExactVectorState::setIdentity(const std::size_t name, const std::size_t schemeId)
   {
      // Set the name
      this->setName(name);

      this->mSchemeId = schemeId;

      // Set the variable requirements
      this->setRequirements();
   }

   void SphereExactVectorState::useNonlinearPath(const std::size_t tag)
   {
      // Use transform path for nonlinear computations
      this->setForwardPathsType(FWD_IS_NONLINEAR);
      this->mFwdPathId = tag;
   }

   void SphereExactVectorState::setPhysicalKernel(Physical::Kernel::SharedIPhysicalKernel spKernel)
   {
      this->mspPhysKernel = spKernel;
   }

   void SphereExactVectorState::setPhysicalNoise(const MHDFloat level)
   {
      auto spKernel = std::make_shared<Physical::Kernel::MakeRandom>();
      spKernel->init(level);
      this->mspPhysKernel = spKernel;
   }

   void SphereExactVectorState::setPhysicalConstant(const MHDFloat value)
   {
      auto spKernel = std::make_shared<Physical::Kernel::MakeConstant>();
      spKernel->init(value);
      this->mspPhysKernel = spKernel;
   }

   void SphereExactVectorState::setSpectralModes(const FieldComponents::Spectral::Id compId, const Spectral::Kernel::Complex3DMapType& modes)
   {
      auto spKernel = std::make_shared<Spectral::Kernel::Set3DModes>(this->ss().has(SpatialScheme::Feature::ComplexSpectrum));
      spKernel->init(modes);
      this->setSrcKernel(compId, spKernel);
   }

   void SphereExactVectorState::setCoupling()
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

      if(this->ss().spectral().ONE() != FieldComponents::Spectral::NOTUSED)
      {
         this->defineCoupling(this->ss().spectral().ONE(), CouplingInformation::TRIVIAL, 0, features);
      }

      if(this->ss().spectral().TWO() != FieldComponents::Spectral::NOTUSED)
      {
         this->defineCoupling(this->ss().spectral().TWO(), CouplingInformation::TRIVIAL, 0, features);
      }

      if(this->ss().spectral().THREE() != FieldComponents::Spectral::NOTUSED)
      {
         this->defineCoupling(this->ss().spectral().THREE(), CouplingInformation::TRIVIAL, 0, features);
      }
   }

   void SphereExactVectorState::initConstraintKernel(const std::shared_ptr<std::vector<Array> > spMesh)
   {
      for(auto it = this->mConstraintKernel.begin(); it != this->mConstraintKernel.end(); ++it)
      {
         it->second->setField(this->name(), this->spUnknown());
         it->second->setResolution(this->spRes());
      }
   }

   void SphereExactVectorState::initNLKernel(const bool force)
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
            // Pur spectral state is used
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

   void SphereExactVectorState::setRequirements()
   {
      // Set solver timing
      this->setSolveTiming(SolveTiming::After::id());

      // Forward transform generates field values
      this->setForwardPathsType(FWD_IS_FIELD);
      if(this->ss().formulation() == VectorFormulation::TORPOL)
      {
         this->mFwdPathId = Transform::Path::TorPol::id();
      }
      else
      {
         this->mFwdPathId = 0;
      }

      // Get reference to spatial scheme
      const auto& ss = this->ss();

      // Add unknown to requirements: is scalar?
      auto& req = this->mRequirements.addField(this->name(), FieldRequirement(false, ss.spectral(), ss.physical()));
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

   void SphereExactVectorState::setNLComponents()
   {
      if(this->ss().spectral().ONE() != FieldComponents::Spectral::NOTUSED)
      {
         this->addNLComponent(this->ss().spectral().ONE(), this->mFwdPathId);
      }

      if(this->ss().spectral().TWO() != FieldComponents::Spectral::NOTUSED)
      {
         this->addNLComponent(this->ss().spectral().TWO(), this->mFwdPathId);
      }

      if(this->ss().spectral().THREE() != FieldComponents::Spectral::NOTUSED)
      {
         this->addNLComponent(this->ss().spectral().THREE(), this->mFwdPathId);
      }
   }

   std::vector<Transform::TransformPath> SphereExactVectorState::backwardPaths()
   {
      return this->defaultBackwardPaths(this->mBwdPathId);
   }

}
}
