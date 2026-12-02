/**
 * @file ITauOperator.hpp
 * @brief Implementation of the generic tau operator
 */

#ifndef QUICC_DENSESM_WORLAND_ITAUOPERATOR_HPP
#define QUICC_DENSESM_WORLAND_ITAUOPERATOR_HPP

// System includes
//

// Project includes
//
#include "QuICC/Enums/FieldIds.hpp"
#include "DenseSM/Worland/IWorlandOperator.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

namespace DenseSM {

namespace Worland {

/**
 * @brief Implementation of the generic dense stencil operator
 * dense operator
 */
class ITauOperator : public IWorlandOperator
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
    * @param bcId    BC Id
    * @param mId     Mode Id
    */
   ITauOperator(const int rows, const int cols, const Scalar_t alpha,
      const Scalar_t dBeta, const int l, const std::size_t bcId, const FieldComponents::Spectral::Id compId, const std::size_t mId);

   /**
    * @brief Destructor
    */
   virtual ~ITauOperator() = default;

   /**
    * @brief Get sparse matrix
    */
   SparseMatrix spmat() const;

protected:
   /**
    * @brief Harmonic degree
    */
   const int mL;

   /**
    * @brief BC ID
    */
   const std::size_t mBId;

   /**
    * @brief Mode ID
    */
   const FieldComponents::Spectral::Id mCompId;

   /**
    * @brief Mode ID
    */
   const std::size_t mMId;

private:
};

} // namespace Worland
} // namespace DenseSM
} // namespace QuICC

#endif // QUICC_DENSESM_WORLAND_ITAUOPERATOR_HPP
