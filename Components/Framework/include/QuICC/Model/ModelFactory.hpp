/** 
 * @file ModelFactory.hpp
 * @brief Implementation of the physical model factory
 */

#ifndef QUICC_MODELFACTORY_HPP
#define QUICC_MODELFACTORY_HPP

// System includes
//

// Project includes
//
#include "QuICC/Enums/GridPurpose.hpp"
#include "QuICC/Timers/StageTimer.hpp"
#include "QuICC/Simulation/Simulation.hpp"
#include "Profiler/Interface.hpp"

namespace QuICC {

   /**
    * @brief Implementation of the physical model factory 
    */
   template <class TModel> class ModelFactory
   {
      public:
         /// Typedef of type of object created
         typedef std::shared_ptr<Simulation> ReturnType;

         /**
          * @brief Create a shared simulation for the model
          */
         static ReturnType create();

         /**
          * @brief Constructor
          */
         ModelFactory() = delete;

         /**
          * @brief Destructor
          */
         ~ModelFactory() = delete;

      protected:

      private:
   };

   template <class TModel> typename ModelFactory<TModel>::ReturnType ModelFactory<TModel>::create()
   {
      Profiler::RegionFixture<1> simFix("createSimulation");

      // Create model
      TModel model;
      model.init();

      // Create simulation
      auto spSim = std::make_shared<Simulation>();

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
      spSim->setConfiguration(spScheme->dimension(), spScheme->tag(), model.backend().isPeriodicBox(), bcNames, ndNames, modelCfg);

      // Initialise simulation
      std::map<std::string,MHDFloat> cfg;
      std::set<SpatialScheme::Feature> features;
      spSim->getConfig(cfg, features, model.version());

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
      spSim->updateConfig(model.backend().automaticParameters(cfg));

      spSim->initBase();

      // Init resolutions
      std::apply(
            [&](auto&&... args)
            {
               spSim->initResolution(args...);
            }, spSchemes);

      StageTimer stage;

      // Add equations
      stage.start("adding model equations");
      model.addEquations(spSim);
      stage.done();

      // Add diagnostics
      stage.start("adding diagnostics");
      model.addDiagnostics(spSim);
      stage.done();

      // Add ASCII output files
      stage.start("adding model ASCII output");
      model.addAsciiOutputFiles(spSim);
      stage.done();

      // Add HDF5 output files
      stage.start("adding model HDF5 output");
      model.addHdf5OutputFiles(spSim);
      stage.done();

      // Add statistics output files
      stage.start("adding model Stats output");
      model.addStatsOutputFiles(spSim);
      stage.done();

      // Set the boundary conditions
      SharedSimulationBoundary spBcs = spSim->createBoundary();

      // Initialise the simulation
      spSim->init(spBcs);

      // Set initial state
      model.setInitialState(spSim);

      return spSim;
   }

}

#endif // QUICC_MODELFACTORY_HPP
