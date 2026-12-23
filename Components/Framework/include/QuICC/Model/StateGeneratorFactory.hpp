/** 
 * @file StateGeneratorFactory.hpp
 * @brief Implementation of the state generator model factory
 */

#ifndef QUICC_STATEGENERATORFACTORY_HPP
#define QUICC_STATEGENERATORFACTORY_HPP

// System includes
//

// Project includes
//
#include "QuICC/Enums/GridPurpose.hpp"
#include "QuICC/Generator/StateGenerator.hpp"

namespace QuICC {

   /**
    * @brief Implementation of the state generator model factory 
    */
   template <class TModel> class StateGeneratorFactory
   {
      public:
         /// Typdef of type of oject created
         typedef std::shared_ptr<StateGenerator> ReturnType;

         /**
          * @brief Create a shared state generator for the model
          */
         static ReturnType create();

         /**
          * @brief Constructor
          */
         StateGeneratorFactory() = delete;

         /**
          * @brief Destructor
          */
         ~StateGeneratorFactory() = delete;

      protected:

      private:
   };

   template <class TModel> typename StateGeneratorFactory<TModel>::ReturnType StateGeneratorFactory<TModel>::create()
   {
      // Create model
      TModel model;
      model.init();

      // Create simulation
      auto spGen = std::make_shared<StateGenerator>();

      // Get all schemes
      auto spSchemes = TModel::template getSchemes<TModel>(model.SchemeFormulation(), GridPurpose::SIMULATION);
      std::apply(
            [&](auto&&... args)
            {
            (
            [&]
            {
            if(args)
            {
               if constexpr(!std::is_same_v<typename std::remove_reference_t<decltype(args)>::element_type, void>)
               {
                  model.tuneScheme(args);
               }
            }
            }(), ...);
            }, spSchemes);

      // Create list of field ID strings for boundary conditions
      std::vector<std::string> bcNames = model.backend().fieldNames();

      // Create list of nondimensional ID strings for physical parameters
      std::vector<std::string> ndNames = model.backend().paramNames();

      // Get model configuration tags
      auto modelCfg = model.configTags();

      // First scheme is main scheme
      auto spScheme = std::get<0>(spSchemes);

      // Add configuration file and parameters
      spGen->setConfiguration(spScheme->dimension(), spScheme->tag(), model.backend().isPeriodicBox(), bcNames, ndNames, modelCfg);

      // Initialise simulation
      std::map<std::string,MHDFloat> cfg;
      std::set<SpatialScheme::Feature> features;
      spGen->getConfig(cfg, features, model.version());

      // Enable features in schemes
      std::apply(
            [&](auto&&... args)
            {
            (
            [&]
            {
            if(args)
            {
               if constexpr(!std::is_same_v<typename std::remove_reference_t<decltype(args)>::element_type, void>)
               {
                  args->enable(features);
               }
            }
            }(), ...);
            }, spSchemes);

      model.configure(spScheme->features());
      spGen->updateConfig(model.backend().automaticParameters(cfg));

      spGen->initBase();

      // Init resolutions
      std::apply(
            [&](auto&&... args)
            {
               spGen->initResolution(args...);
            }, spSchemes);

      // Add initial state generation equations
      model.addStates(spGen);

      // Set the boundary conditions
      SharedSimulationBoundary spBcs = spGen->createBoundary();

      // Initialise the simulation
      spGen->init(spBcs);

      // Set initial state
      model.setGeneratorState(spGen);

      return spGen;
   }

}

#endif // QUICC_STATEGENERATORFACTORY_HPP
