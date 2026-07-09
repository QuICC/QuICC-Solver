/**
 * @file IDerivPoly.hpp
 * @brief Shared base for the spheroid stress-free radial boundary functionals:
 * boundary value of a Jacobi derivative polynomial A D^2 + B D + C (D = d/dx at
 * x = 1), assembled from shifted Value primitives.
 */

#ifndef QUICC_SPARSESM_WORLAND_BOUNDARY_IDERIVPOLY_HPP
#define QUICC_SPARSESM_WORLAND_BOUNDARY_IDERIVPOLY_HPP

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/Worland/Boundary/ICondition.hpp"
#include "QuICC/SparseSM/Worland/Boundary/Value.hpp"
#include "Types/Internal/BasicTypes.hpp"

namespace QuICC {

namespace SparseSM {

namespace Worland {

namespace Boundary {

/**
 * @brief Base for the "curly-D" family of stress-free radial boundary forms.
 *
 * These are the manuscript operators D^{+-mu}, H^{+-}, Theta^{+-}, nablaHat^2
 * (eqs 83-91): each is a fixed polynomial A D^2 + B D + C in the Jacobi
 * derivative D = d/dx evaluated at x = 1, with pure-l coefficients. The Jacobi
 * derivative identity turns D^k acting on the bare Jacobi into a scalar times
 * the k-shifted Jacobi boundary value (Value with shift k), so a whole operator
 * is three shifted Value rows summed (ab1 = alpha + beta + 1, ab2 = +2):
 *
 *   A D^2 -> (A/4)(ab1+n)(ab2+n) Value@(l+2)
 *   B D   -> (B/2)(ab1+n)        Value@(l+1)
 *   C     ->  C                  Value@l
 *
 * normalised once at the end. A subclass supplies only its (A, B, C) via
 * assemble(); this base owns the two-degree interface (operator degree lOp for
 * the coefficients vs basis degree lBasis for the Jacobi shifts) and all the
 * assembly bookkeeping. The l-polynomials stay in the subclasses, 1:1 with the
 * manuscript; only the mechanical assembly is shared here.
 */
class IDerivPoly : public ICondition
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
   IDerivPoly(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
      const int lBasis);

   /**
    * @brief Destructor
    */
   ~IDerivPoly() = default;

protected:
   /**
    * @brief Assemble the boundary row of  A D^2 + B D + C  (D = d/dx at x = 1)
    *
    * @param maxN Highest polynomial
    * @param A    coefficient of D^2 (evaluated at the operator degree lOp)
    * @param B    coefficient of D
    * @param C    coefficient of the identity
    */
   ACoeff_t assemble(const int maxN, const Scalar_t A, const Scalar_t B,
      const Scalar_t C);

   /**
    * @brief Operator (l-polynomial) degree, for the subclass coefficients
    */
   Scalar_t mLop;

private:
   /**
    * @brief Boundary value for k = 0, l = lBasis
    */
   Value mBCk0;

   /**
    * @brief Boundary value for k = 1, l = lBasis+1
    */
   Value mBCk1;

   /**
    * @brief Boundary value for k = 2, l = lBasis+2
    */
   Value mBCk2;
};

} // namespace Boundary
} // namespace Worland
} // namespace SparseSM
} // namespace QuICC

#endif // QUICC_SPARSESM_WORLAND_BOUNDARY_IDERIVPOLY_HPP
