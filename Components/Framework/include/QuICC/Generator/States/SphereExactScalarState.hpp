/**
 * @file SphereExactScalarState.hpp
 * @brief Implementation of the equation to generate exact scalar states in a sphere
 */

#ifndef QUICC_EQUATIONS_SPHEREEXACTSCALARSTATE_HPP
#define QUICC_EQUATIONS_SPHEREEXACTSCALARSTATE_HPP

// System includes
//
#include <map>
#include <memory>

// Project includes
//
#include "Types/Typedefs.hpp"
#include "QuICC/ScalarFields/ScalarField.hpp"
#include "QuICC/Equations/IScalarEquation.hpp"
#include "QuICC/SpectralKernels/Typedefs.hpp"

namespace QuICC {

namespace Equations {

   /**
    * @brief Implementation of the equation to generate exact scalar state in a sphere
    */
   class SphereExactScalarState: public IScalarEquation
   {
      public:
         /**
          * @brief Simple constructor
          *
          * @param spEqParams Shared equation parameters
          * @param spScheme   Spatial scheme
          * @param spBackend  Model Backend
          */
         SphereExactScalarState(SharedEquationParameters spEqParams, SpatialScheme::SharedCISpatialScheme spScheme, std::shared_ptr<Model::IModelBackend> spBackend);

         /**
          * @brief Simple empty destructor
          */
         virtual ~SphereExactScalarState() = default;

         /**
          * @brief Set backward path ID
          *
          * @param pathId Path ID
          */
         void setBackwardPath(const std::size_t id);

         /**
          * @brief Set forward path ID
          *
          * @param pathId Path ID
          */
         void setForwardPath(const std::size_t id);

         /**
          * @brief Initialize nonlinear interaction kernel
          *
          * @param force   Force initialization
          */
         virtual void initNLKernel(const bool force = false) override;

         /**
          * @brief Set the unknown name and requirements
          *
          * @param name Name of the main output field
          * @param schemeId ID of scheme for field
          */
         void setIdentity(const std::size_t name, const std::size_t schemeId = 0);

         /**
          * @brief Set the physical space kernel
          *
          * @param spKernel physical space kernel
          */
         void setPhysicalKernel(const Physical::Kernel::SharedIPhysicalKernel spKernel);

         /**
          * @brief Use noise as physical state
          *
          * @param level Noise level
          */
         void setPhysicalNoise(const MHDFloat level);

         /**
          * @brief Use constant as physical state
          *
          * @param value   Constant value
          */
         void setPhysicalConstant(const MHDFloat value);

         /**
          * @brief Set the spectral state type id
          *
          * @param compId  Field component to act on
          * @param modes   List of spectral modes with amplitude to create
          */
         void setSpectralModes(const Spectral::Kernel::Complex3DMapType& modes);

         /**
          * @brief Initialize constraint kernels
          *
          * @param spMesh  Physical mesh
          */
         virtual void initConstraintKernel(const std::shared_ptr<std::vector<Array> > spMesh) override;

         /**
          * @brief Get backward transform paths
          */
         virtual std::vector<Transform::TransformPath> backwardPaths() override;

      protected:
         /**
          * @brief Set the nonlinear integration components
          */
         virtual void setNLComponents() override;

         /**
          * @brief Set variable requirements
          */
         virtual void setRequirements() override;

         /**
          * @brief Set coupling information
          */
         virtual void setCoupling() override;

         /**
          * @brief Backward path ID
          */
         std::size_t mBwdPathId;

         /**
          * @brief Forward path ID
          */
         std::size_t mFwdPathId;

         /**
          * @brief Alternative scheme ID
          */
         std::size_t mSchemeId;

      private:
         /**
          * @brief Physical kernel
          */
         Physical::Kernel::SharedIPhysicalKernel mspPhysKernel;
   };

   /// Typedef for a shared SphereExactScalarState
   typedef std::shared_ptr<SphereExactScalarState> SharedSphereExactScalarState;

}
}

#endif // QUICC_EQUATIONS_SPHEREEXACTSCALARSTATE_HPP
