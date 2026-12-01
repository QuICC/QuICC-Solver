/**
 * @file OrthogonalValueD1.hpp
 * @brief Implementation of the orthogonal Galerkin basis for value and first derivative boundary condition
 *        based on: https://homepages.see.leeds.ac.uk/~earpwl/Galerkin/Galerkin.html
 *        Livermore, P., 2010. Galerkin orthogonal polynomials, J. Comp. Phys., 229(6), 2046–2060.
 */

#ifndef QUICC_DENSESM_WORLAND_BASIS_ORTHOGONALVALUED1_HPP
#define QUICC_DENSESM_WORLAND_BASIS_ORTHOGONALVALUED1_HPP

// System includes
//

// Project includes
//
#include "DenseSM/Worland/Basis/IBasisOperator.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Basis {

/**
 * @brief Implementation of the orthogonal Galerkin basis for value and first derivative boundary condition
 * dense operator
 */
class OrthogonalValueD1 : public IBasisOperator
{
public:
   /**
    * @brief Constructor
    *
    * @param l       Harmonic degree l
    * @param oId     Orthogonalization ID
    * @param c       Scaling constant
    */
   OrthogonalValueD1(const int l, const OrthoId oId, const Scalar_t c = 1);

   /**
    * @brief Destructor
    */
   virtual ~OrthogonalValueD1() = default;

   /**
    * @brief Diagonal normalization coefficient
    */
   void basis(Internal::Matrix& mat, const Internal::Array& igrid, const Internal::Array& iweights) const;

protected:
   /**
    * @brief Basis base Jacobi alpha
    */
   static Scalar_t basisAlpha(const OrthoId id);

   /**
    * @brief Basis base Jacobi alpha
    */
   static Scalar_t basisDBeta(const OrthoId id);

private:
   /**
    * @brief Diagonal normalization coefficient
    */
   Scalar_t norm(const OrthoId id, const int n, const int l) const;

   /**
    * @brief c1 expansion coefficient for PolSphEnergy basis
    */
   Scalar_t c1(const int n, const int l) const;

   /**
    * @brief c2 expansion coefficient for PolSphEnergy basis
    */
   Scalar_t c2(const int n, const int l) const;

   /**
    * @brief c3 expansion coefficient for PolSphEnergy basis
    */
   Scalar_t c3(const int n, const int l) const;
};

} // namespace Basis
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC

#endif // QUICC_DENSESM_WORLAND_BASIS_ORTHOGONALVALUED1_HPP
