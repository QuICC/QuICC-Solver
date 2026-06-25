/**
 * @file I2D2mDiags.hpp
 * @brief Interface to I2D2m diagonals for full sphere Worland I2D2m sparse
 * operator
 */

#ifndef QUICC_SPARSESM_WORLAND_CHEBYSHEV_I2D2MDIAGS_HPP
#define QUICC_SPARSESM_WORLAND_CHEBYSHEV_I2D2MDIAGS_HPP

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/I2D2mDiags.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Chebyshev {

/**
 * @brief Implementation of the full sphere Worland I2D2m sparse operator
 *
 * Scalar (temperature) spheroid LHS operator: l=0-live in the backend (the
 * diagonal alpha=0 correction rides i2lapl; this op carries only the l-2
 * coupling), no correctQ1/zeroLast (TRUNCATE_QI=OFF; q>0 unsupported).
 */
class I2D2mDiags : public QuICC::SparseSM::Worland::I2D2mDiags
{
public:
   /**
    * @brief Constructor
    *
    * @param alpha   Jacobi alpha
    * @param l       Harmonic degree
    * @param q       Truncation q
    */
   I2D2mDiags(const Scalar_t alpha, const int l, const int q);

   /**
    * @brief Destructor
    */
   virtual ~I2D2mDiags() = default;

   /**
    * @brief Main diagonal
    *
    * @param n Array of n indexes
    */
   ACoeff_t d0(const ACoeff_t& n) const final;

   /**
    * @brief 1. superdiagonal
    *
    * @param n Array of n indexes
    */
   ACoeff_t d1(const ACoeff_t& n) const final;

   /**
    * @brief 2. superdiagonal
    *
    * @param n Array of n indexes
    */
   ACoeff_t d2(const ACoeff_t& n) const final;

protected:
private:
};

} // namespace Chebyshev
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC

#endif // QUICC_SPARSESM_WORLAND_CHEBYSHEV_I2D2MDIAGS_HPP
