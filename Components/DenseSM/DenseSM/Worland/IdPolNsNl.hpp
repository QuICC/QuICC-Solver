/**
 * @file IdPolNsNl.hpp
 * @brief Implementation of the dense identity operator for poloidal Navier-Stokes nonlinear term
 */

#ifndef QUICC_DENSESM_WORLAND_IDPOLNSNL_HPP
#define QUICC_DENSESM_WORLAND_IDPOLNSNL_HPP

// System includes
//

// Project includes
//
#include "DenseSM/Worland/ModeId.hpp"
#include "DenseSM/Worland/ITauOperator.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

/**
 * @brief Implementation of the dense identity operator for poloidal Navier_stokes nonlinear term
 */
class IdPolNsNl : public ITauOperator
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
    * @param bcId    BC ID
    * @param compId  Field component ID
    * @param mId     Mode ID
    */
   IdPolNsNl(const int rows, const int cols, const Scalar_t alpha,
      const Scalar_t dBeta, const int l, const std::size_t bcId, const FieldComponents::Spectral::Id compId, const ModeId mId);

   /**
    * @brief Destructor
    */
   virtual ~IdPolNsNl() = default;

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

#endif // QUICC_DENSESM_WORLAND_IDPOLNSNL_HPP
