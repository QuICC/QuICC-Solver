/**
 * @file Id.hpp
 * @brief Implementation of the dense identity operator perator
 */

#ifndef QUICC_DENSESM_WORLAND_ID_HPP
#define QUICC_DENSESM_WORLAND_ID_HPP

// System includes
//

// Project includes
//
#include "DenseSM/Worland/ITauOperator.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

/**
 * @brief Implementation of the dense identity operator
 */
class Id : public ITauOperator
{
public:
   enum class OrthoId: std::size_t {
      Worland = 0,
      ScaValueSphEnergyWorland,
      TorValueSphEnergyWorland,
      PolNoSlipSphEnergyWorland,
      PolInsulatingSphEnergyWorland,
      TorStressFreeSphEnergyWorland,
      PolStressFreeSphEnergyWorland,
      PolNoSlipSphEnergyNoLaplWorland = 20,
      PolStressFreeSphEnergyNoLaplWorland,
      ScaValueSphEnergy = 50,
      TorValueSphEnergy,
      PolNoSlipSphEnergy,
      PolInsulatingSphEnergy,
      TorStressFreeSphEnergy,
      PolStressFreeSphEnergy
   };

   /**
    * @brief Constructor
    *
    * @param rows    Number of rows
    * @param cols    Number of columns
    * @param alpha   Jacobi alpha parameter
    * @param dBeta   Jacobi dBeta parameter
    * @param l       Harmonic degree l
    * @param bId     Basis ID
    */
   Id(const int rows, const int cols, const Scalar_t alpha,
      const Scalar_t dBeta, const int l, const std::size_t bId);

   /**
    * @brief Constructor
    *
    * @param rows    Number of rows
    * @param cols    Number of columns
    * @param alpha   Jacobi alpha parameter
    * @param dBeta   Jacobi dBeta parameter
    * @param l       Harmonic degree l
    * @param bId     Basis ID
    */
   Id(const int rows, const int cols, const Scalar_t alpha,
      const Scalar_t dBeta, const int l, const OrthoId bId);

   /**
    * @brief Destructor
    */
   virtual ~Id() = default;

protected:
   /**
    * @brief Implementation of build dense matrix operator
    * @param output operator
    */
   virtual void buildOpImpl(Internal::Matrix& mat, const int rows,
      const int cols) const override;

private:
   /**
    * @brief Build dense tau operator
    */
   void buildTauOp(Internal::Matrix& mat, const int rows,
      const int cols) const;
};

} // namespace Worland
} // namespace DenseSM
} // namespace QuICC

#endif // QUICC_DENSESM_WORLAND_ID_HPP
