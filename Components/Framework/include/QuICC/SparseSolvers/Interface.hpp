/**
 * @file Interface.hpp
 * @brief Implementation of basic interface
 */

#ifndef QUICC_SOLVER_INTERFACE_HPP
#define QUICC_SOLVER_INTERFACE_HPP

// System includes
//
#include <memory>

// Project includes
//
#include "QuICC/Equations/IScalarEquation.hpp"
#include "QuICC/Equations/IVectorEquation.hpp"

namespace QuICC {

namespace Solver {

   class Interface
   {
      public:
         /// Typedef for a shared scalar equation iterator
         typedef typename std::vector<Equations::SharedIScalarEquation>::iterator   ScalarEquation_iterator;

         /// Typedef for a shared vector equation iterator
         typedef typename std::vector<Equations::SharedIVectorEquation>::iterator   VectorEquation_iterator;

         /// Typedef for a shared scalar equation range
         typedef std::pair<ScalarEquation_iterator, ScalarEquation_iterator>  ScalarEquation_range;

         /// Typedef for a shared vector equation range
         typedef std::pair<VectorEquation_iterator, VectorEquation_iterator>  VectorEquation_range;

         /// Typedef for a shared scalar variable map
         typedef std::map<std::size_t, Framework::Selector::VariantSharedScalarVariable>  ScalarVariable_map;

         /// Typedef for a shared vector variable map
         typedef std::map<std::size_t, Framework::Selector::VariantSharedVectorVariable>  VectorVariable_map;

         /**
          * @brief Constructor
          */
         Interface() = default;

         /**
          * @brief Destructor
          */
         virtual ~Interface() = default;
   };

} // Solver
} // QuICC

#endif // QUICC_SOLVER_INTERFACE_HPP
