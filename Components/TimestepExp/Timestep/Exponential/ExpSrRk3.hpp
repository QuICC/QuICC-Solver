/**
 * @file ExpSrRk3.hpp
 * @brief Implementation of a stiffness resililent exponential Runge-Kutta scheme of
 * order 3 (classical order 4)
 */

#ifndef QUICC_TIMESTEP_EXPONENTIALEXP_SRRK3_HPP
#define QUICC_TIMESTEP_EXPONENTIALEXP_SRRK3_HPP

// System includes
//
#include <memory>

// Project includes
//
#include "Timestep/Exponential/IExpScheme.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

/**
 * @brief  Implementation of a stiffness resililent exponential Runge-Kutta scheme of
 * order 3 (classical order 4) */
class ExpSrRk3: public IExpScheme
{
public:
   /**
    * @brief Constructor
    */
   ExpSrRk3() = default;

   /**
    * @brief Destructor
    */
   virtual ~ExpSrRk3() = default;

   /**
    * @brief ID
    */
   std::size_t id() const final;

   /**
    * @brief Number of substeps for final step
    */
   int steps() const final;

   /**
    * @brief Order of the scheme
    */
   int order() const final;

   /**
    * @brief Max phi order
    */
   int maxPhiOrder() const final;

   /**
    * @brief Scheme has embedded lower order scheme?
    */
   bool hasEmbedded() const final;

   /**
    * @brief Name of the scheme
    */
   std::string name() const final;

   /**
    * @brief C coefficient
    */
   double c(const int i) const final;

   /**
    * @brief alpha coefficient
    */
   double alpha(const int i, const int j) const final;

protected:

private:
};

/// Typedef for a shared pointer ExpSrRk3
typedef std::shared_ptr<ExpSrRk3> SharedExpSrRk3;

} // namespace Exponential
} // namespace Timestep
} // namespace QuICC

#endif // QUICC_TIMESTEP_EXPONENTIAL_EXPSRRK3_HPP
