/**
 * @file ExpEuler.hpp
 * @brief Implementation of an exponential Euler scheme of
 * order 2
 */

#ifndef QUICC_TIMESTEP_EXPONENTIAL_EXPEULER_HPP
#define QUICC_TIMESTEP_EXPONENTIAL_EXPEULER_HPP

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
 * @brief Implementation of an exponential Euler scheme of order 2
 */
class ExpEuler: public IExpScheme
{
public:
   /**
    * @brief Constructor
    */
   ExpEuler() = default;

   /**
    * @brief Destructor
    */
   virtual ~ExpEuler() = default;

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

/// Typedef for a shared pointer ExpEuler
typedef std::shared_ptr<ExpEuler> SharedExpEuler;

} // namespace Exponential
} // namespace Timestep
} // namespace QuICC

#endif // QUICC_TIMESTEP_EXPONENTIAL_EXPEULER_HPP
