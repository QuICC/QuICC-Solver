/**
 * @file DHatM1.hpp
 * @brief Boundary value of the spheroid lowering derivative operator D^{-1}_l
 * (manuscript "curly D", eqs 83-91) for Worland polynomials
 */

#ifndef QUICC_SPARSESM_WORLAND_BOUNDARY_DHATM1_HPP
#define QUICC_SPARSESM_WORLAND_BOUNDARY_DHATM1_HPP

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/IDerivPoly.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

/**
 * @brief Boundary value of the lowering derivative operator
 *        D^{-1}_l = 4 D                    (D = d/dx at x = 1)
 *
 * One of the spheroid stress-free radial boundary forms (l-coupled tau rows).
 * Assembly + the two-degree interface live in IDerivPoly; this class supplies
 * only its (A, B, C) coefficients.
 */
class DHatM1 : public IDerivPoly
{
public:
   /**
    * @brief Two-degree constructor (operator degree != basis degree)
    *
    * @param alpha   Jacobi alpha
    * @param dBeta   Jacobi beta = l + dBeta
    * @param lOp     operator (l-polynomial) degree
    * @param lBasis  basis (acted-on) harmonic degree l
    */
   DHatM1(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
      const int lBasis);

   /**
    * @brief Diagonal constructor (lOp == lBasis == l)
    *
    * @param alpha   Jacobi alpha
    * @param dBeta   Jacobi beta = l + dBeta
    * @param l       Harmonic degree l
    */
   DHatM1(const Scalar_t alpha, const Scalar_t dBeta, const int l);

   /**
    * @brief Destructor
    */
   ~DHatM1() = default;

   /**
    * @brief Compute list of boundary values
    *
    * @param maxN Highest polynomial
    */
   ACoeff_t compute(const int maxN);
};

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC

#endif // QUICC_SPARSESM_WORLAND_BOUNDARY_DHATM1_HPP
