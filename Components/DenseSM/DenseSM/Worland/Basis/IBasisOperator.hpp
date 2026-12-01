/**
 * @file IBasisOperator.hpp
 * @brief Implementation of the generic stencil operator
 */

#ifndef QUICC_DENSESM_WORLAND_BASIS_IBASISOPERATOR_HPP
#define QUICC_DENSESM_WORLAND_BASIS_IBASISOPERATOR_HPP

// System includes
//

// Project includes
//
#include "Types/Internal/Typedefs.hpp"
#include "Types/Typedefs.hpp"
#include "DenseSM/Worland/Basis/OrthoId.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Basis {

/**
 * @brief Implementation of the generic dense stencil operator
 * dense operator
 */
class IBasisOperator
{
public:
   /// Typedef for scalar
   typedef Internal::MHDFloat Scalar_t;

   /// Typedef for coefficient array
   typedef Internal::ACoeff ACoeff_t;

   /**
    * @brief Constructor
    *
    * @param l       Harmonic degree l
    * @param oId     Orthogonalization ID
    * @param c       Scaling constant
    */
   IBasisOperator(const int l, const OrthoId oId, const Scalar_t c = 1);

   /**
    * @brief Destructor
    */
   virtual ~IBasisOperator() = default;

protected:
   /**
    * @brief Harmonic degree
    */
   const int mL;

   /**
    * @brief Orthogonalization ID
    */
   const OrthoId mOId;

   /**
    * @brief Scaling constant
    */
   const Scalar_t mC;

private:
};

} // namespace Basis
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC

#endif // QUICC_DENSESM_WORLAND_BASIS_IBASISOPERATOR_HPP
