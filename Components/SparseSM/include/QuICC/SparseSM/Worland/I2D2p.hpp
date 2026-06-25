/**
 * @file I2D2p.hpp
 * @brief Implementation of the full sphere Worland I2 of D^2 on l+2 coupling
 * sparse operator
 */

#ifndef QUICC_SPARSESM_WORLAND_I2D2P_HPP
#define QUICC_SPARSESM_WORLAND_I2D2P_HPP

// System includes
//

// Project includes
//
#include "QuICC/SparseSM/IWorlandOperator.hpp"
#include "QuICC/SparseSM/Worland/I2D2pDiags.hpp"
#include "Types/Typedefs.hpp"

namespace QuICC {

/// Namespace for sparse spectral method operators
namespace SparseSM {

/// Namespace for sparse worland operators
namespace Worland {

/**
 * @brief Implementation of the full sphere Worland I2 of D^2 on l+2 coupling
 * sparse operator (spheroid temperature LHS; never truncated, q>0 unsupported)
 */
class I2D2p : public IWorlandOperator
{
public:
   /**
    * @brief Constructor
    *
    * @param rows    Number of row
    * @param cols    Number of cols
    * @param alpha   Jacobi alpha
    * @param dBeta   Jacobi beta = l + dBeta
    * @param l       Harmonic degree l
    * @param q       Truncation q (only consider rows - q equations)
    */
   I2D2p(const int rows, const int cols, const Scalar_t alpha,
      const Scalar_t dBeta, const int l, const int q = 0);

   /**
    * @brief Destructor
    */
   virtual ~I2D2p() = default;

protected:
private:
   /**
    * @brief Build triplet representation of matrix
    *
    * @param list List of triplets (row, col, value)
    */
   void buildTriplets(TripletList_t& list) const final;

   /**
    * @brief Build BLAS banded representation of matrix
    *
    * @param bd   Matrix entries in BLAS banded format
    * @param kL   Number of lower diagonals
    * @param kU   Number of upper diagonals
    */
   void buildBanded(Internal::Matrix& bd, unsigned int& kL,
      unsigned int& kU) const final;

   /**
    * @brief Implementation of the diagonals
    */
   std::shared_ptr<I2D2pDiags> mpImpl;
};

} // namespace Worland
} // namespace SparseSM
} // namespace QuICC

#endif // QUICC_SPARSESM_WORLAND_I2D2P_HPP
