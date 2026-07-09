/**
 * @file LaplHat.hpp
 * @brief Boundary value of the spheroid full degree-l Laplacian (r^l removed)
 * (manuscript "nabla-hat squared", eqs 83-91) for Worland polynomials
 */

#ifndef QUICC_SPARSESM_WORLAND_BOUNDARY_LAPLHAT_HPP
#define QUICC_SPARSESM_WORLAND_BOUNDARY_LAPLHAT_HPP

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
 * @brief Boundary value of the full degree-l Laplacian (r^l removed, purely
 *        polynomial)
 *        nablaHat^2_l = 16 D^2 + 4(2 lOp + 3) D    (D = d/dx at x = 1)
 *
 * Cross-check identity (diagonal, lOp == lBasis == l):
 *   nablaHat^2 = D2 + 2 D1 - l(l+1) Value.
 * One of the spheroid stress-free radial boundary forms (l-coupled tau rows).
 * Assembly + the two-degree interface live in IDerivPoly; this class supplies
 * only its (A, B, C) coefficients.
 */
class LaplHat : public IDerivPoly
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
   LaplHat(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
      const int lBasis);

   /**
    * @brief Diagonal constructor (lOp == lBasis == l)
    *
    * @param alpha   Jacobi alpha
    * @param dBeta   Jacobi beta = l + dBeta
    * @param l       Harmonic degree l
    */
   LaplHat(const Scalar_t alpha, const Scalar_t dBeta, const int l);

   /**
    * @brief Destructor
    */
   ~LaplHat() = default;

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

#endif // QUICC_SPARSESM_WORLAND_BOUNDARY_LAPLHAT_HPP
