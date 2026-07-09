/**
 * @file ThetaHatP.hpp
 * @brief Boundary value of the spheroid stress-free operator Theta^{+}_l
 * (manuscript "Theta-hat", eqs 83-91) for Worland polynomials
 */

#ifndef QUICC_SPARSESM_WORLAND_BOUNDARY_THETAHATP_HPP
#define QUICC_SPARSESM_WORLAND_BOUNDARY_THETAHATP_HPP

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
 * @brief Boundary value of the composite operator (W o Pbar, pre-collapsed)
 *        Theta^{+}_l = 16 D^2 + 12(lOp + 2) D + (lOp + 1)(2 lOp + 3)
 *                                            (D = d/dx at x = 1)
 *
 * One of the spheroid stress-free radial boundary forms (l-coupled tau rows).
 * Assembly + the two-degree interface live in IDerivPoly; this class supplies
 * only its (A, B, C) coefficients.
 */
class ThetaHatP : public IDerivPoly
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
   ThetaHatP(const Scalar_t alpha, const Scalar_t dBeta, const int lOp,
      const int lBasis);

   /**
    * @brief Diagonal constructor (lOp == lBasis == l)
    *
    * @param alpha   Jacobi alpha
    * @param dBeta   Jacobi beta = l + dBeta
    * @param l       Harmonic degree l
    */
   ThetaHatP(const Scalar_t alpha, const Scalar_t dBeta, const int l);

   /**
    * @brief Destructor
    */
   ~ThetaHatP() = default;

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

#endif // QUICC_SPARSESM_WORLAND_BOUNDARY_THETAHATP_HPP
