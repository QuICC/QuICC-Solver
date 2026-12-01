/**
 * @file OrthogonalValueD2.hpp
 * @brief Implementation of the orthogonal Galerkin stencil for value and second derivative boundary condition
 *        based on: https://homepages.see.leeds.ac.uk/~earpwl/Galerkin/Galerkin.html
 *        Livermore, P., 2010. Galerkin orthogonal polynomials, J. Comp. Phys., 229(6), 2046–2060.
 */

#ifndef QUICC_DENSESM_WORLAND_STENCIL_ORTHOGONALVALUED2_HPP
#define QUICC_DENSESM_WORLAND_STENCIL_ORTHOGONALVALUED2_HPP

// System includes
//
#include <vector>

// Project includes
//
#include "DenseSM/Worland/Stencil/IStencilOperator.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

namespace Stencil {

/**
 * @brief Implementation of the orthogonal Galerkin stencil for value and second derivative boundary condition
 * dense operator
 */
class OrthogonalValueD2 : public IStencilOperator
{
public:
   /**
    * @brief Constructor
    *
    * @param rows    Number of rows
    * @param cols    Number of columns
    * @param alpha   Jacobi alpha parameter
    * @param dBeta   Jacobi dBeta parameter
    * @param l       Harmonic degree l
    * @param nId     Normalization ID
    * @param c       Scaling constant
    */
   OrthogonalValueD2(const int rows, const int cols, const Scalar_t alpha,
      const Scalar_t dBeta, const int l, const std::size_t nId, const Scalar_t c = 1);

   /**
    * @brief Destructor
    */
   virtual ~OrthogonalValueD2() = default;

protected:
   /**
    * @brief Implementation of build dense matrix operator
    * @param output operator
    */
   virtual void buildOpImpl(Internal::Matrix& mat, const int rows,
      const int cols) const override;

private:
};

} // namespace Stencil
} // namespace Worland
} // namespace DenseSM
} // namespace QuICC

#endif // QUICC_DENSESM_WORLAND_STENCIL_ORTHOGONALVALUED2_HPP
