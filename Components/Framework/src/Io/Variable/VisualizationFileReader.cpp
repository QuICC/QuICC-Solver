/**
 * @file VisualizationFileReader.cpp
 * @brief Source of the implementation of the HDF5 visualisation file reader
 */

// System includes
//
#include <stdexcept>

// Project includes
//
#include "QuICC/Enums/Dimensions.hpp"
#include "QuICC/Enums/FieldIds.hpp"
#include "QuICC/Io/Variable/Tags/VisualizationFile.hpp"
#include "QuICC/Io/Variable/VisualizationFileReader.hpp"
#include "QuICC/PhysicalNames/Coordinator.hpp"
#include "QuICC/ScalarFields/FieldTools.hpp"
#include "QuICC/Tools/IdToHuman.hpp"
#include "QuICC/SpatialScheme/ISpatialScheme.hpp"

namespace QuICC {

namespace Io {

namespace Variable {

VisualizationFileReader::VisualizationFileReader(std::string name,
   std::string type) :
    IVariableHdf5Reader(Tags::VisualizationFile::BASENAME + name,
       Tags::VisualizationFile::EXTENSION, Tags::VisualizationFile::HEADER,
       type, Tags::VisualizationFile::VERSION, Dimensions::Space::PHYSICAL,
       true)
{}

void VisualizationFileReader::read()
{
   // Read the truncation information
   this->readTruncation();

   // Check file compatibility with data truncation
   this->checkTruncation();

   // Set Read arguments
   this->setReadArguments();

   // Read all the scalars
   VisualizationFileReader::scalar_iterator_range sRange = this->scalarRange();
   VisualizationFileReader::scalar_iterator sit;
   for (sit = sRange.first; sit != sRange.second; ++sit)
   {
      // Make sure full field is zero
      std::visit([&](auto&& p) { p->setZeros(); }, sit->second);

      // Read field values
      if (std::visit([&](auto&& p) -> bool { return (p->dom(0).hasPhys()); },
             sit->second))
      {
         std::visit(
            [&](auto&& p)
            {
               std::size_t schemeId = p->dom(0).res().sim().ss().id();
               this->readPhysicalScalar(
                  PhysicalNames::Coordinator::tag(sit->first), schemeId,
                  p->rDom(0).rPhys(), this->isRequired(sit->first));
            },
            sit->second);
      }

      // Read gradient values
      if (std::visit([&](auto&& p) -> bool { return (p->dom(0).hasGrad()); },
             sit->second))
      {
         std::visit(
            [&](auto&& p)
            {
               std::size_t schemeId = p->dom(0).res().sim().ss().id();
               this->readPhysicalVector(
                  PhysicalNames::Coordinator::tag(sit->first) + "_grad", schemeId,
                  p->rDom(0).rGrad().rComps(), this->isRequired(sit->first));
            },
            sit->second);
      }

      // Read second gradient tensor
      if (std::visit([&](auto&& p) -> bool { return (p->dom(0).hasGrad2()); },
             sit->second))
      {
         std::visit(
            [&](auto&& p)
            {
               std::size_t schemeId = p->dom(0).res().sim().ss().id();
               this->readPhysicalTensor(
                  PhysicalNames::Coordinator::tag(sit->first) + "_grad2", schemeId,
                  p->rDom(0).rGrad2().rComps(), this->isRequired(sit->first));
            },
            sit->second);
      }
   }

   // Read all the vectors
   VisualizationFileReader::vector_iterator_range vRange = this->vectorRange();
   VisualizationFileReader::vector_iterator vit;
   for (vit = vRange.first; vit != vRange.second; ++vit)
   {
      // Make sure full field is zero
      std::visit([&](auto&& p) { p->setZeros(); }, vit->second);

      // Read field values
      if (std::visit([&](auto&& p) -> bool { return (p->dom(0).hasPhys()); },
             vit->second))
      {
         std::visit(
            [&](auto&& p)
            {
               std::size_t schemeId = p->dom(0).res().sim().ss().id();
               this->readPhysicalVector(
                  PhysicalNames::Coordinator::tag(vit->first), schemeId,
                  p->rDom(0).rPhys().rComps(), this->isRequired(vit->first));
            },
            vit->second);
      }

      if (std::visit([&](auto&& p) -> bool { return (p->dom(0).hasCurl()); },
             vit->second))
      {
         std::visit(
            [&](auto&& p)
            {
               std::size_t schemeId = p->dom(0).res().sim().ss().id();
               this->readPhysicalVector(
                  PhysicalNames::Coordinator::tag(vit->first) + "_curl", schemeId,
                  p->rDom(0).rCurl().rComps(), this->isRequired(vit->first));
            },
            vit->second);
      }
   }
}

void VisualizationFileReader::readSetup()
{
   // Read the truncation information
   this->readTruncation();

   // Check file compatibility with data truncation
   this->checkTruncation();

   // Set Read arguments
   this->setReadArguments();
}

void VisualizationFileReader::readMesh() {}

void VisualizationFileReader::readPhysicalScalar(const std::string& name, const std::size_t schemeId,
   Framework::Selector::PhysicalScalarField& rScalar, const bool isRequired)
{
   // Open the scalar group
   hid_t group = H5Gopen(this->file(), name.c_str(), H5P_DEFAULT);

   if (group >= 0)
   {
      // Storage for the field information
      std::vector<std::tuple<int, int,
         Framework::Selector::PhysicalScalarField::PointType*>>
         fieldInfo = Datatypes::FieldTools::createInfo(rScalar);

      this->readRegularField(group, name ,schemeId, fieldInfo);

      // close group
      H5Gclose(group);

      // Adapt data if necessary
      this->adaptData(schemeId, rScalar);
   }
   else if (isRequired)
   {
      throw std::logic_error("Tried to open inexistant HDF5 group");
   }
}

void VisualizationFileReader::readPhysicalVector(const std::string& name, const std::size_t schemeId,
   std::map<FieldComponents::Physical::Id,
      Framework::Selector::PhysicalScalarField>& rVector,
   const bool isRequired)
{
   // Open the vector field group
   hid_t group = H5Gopen(this->file(), name.c_str(), H5P_DEFAULT);

   if (group >= 0)
   {
      // Storage for the field information
      std::vector<std::tuple<int, int,
         Framework::Selector::PhysicalScalarField::PointType*>>
         fieldInfo;

      // Check for data regularity
      for (auto it = rVector.begin(); it != rVector.end(); ++it)
      {
         // create component field information
         fieldInfo = Datatypes::FieldTools::createInfo(it->second);

         // Read component from file
         this->readRegularField(group,
            name + "_" + Tools::IdToHuman::toTag(it->first), schemeId, fieldInfo);

         // Adapt data if necessary
         this->adaptData(schemeId, it->second);
      }

      // close group
      H5Gclose(group);
   }
   else if (isRequired)
   {
      throw std::logic_error("Tried to open inexistant HDF5 group");
   }
}

void VisualizationFileReader::readPhysicalComponent(const std::string& name,
   FieldComponents::Physical::Id id, const std::size_t schemeId,
   Framework::Selector::PhysicalScalarField& rComp, const bool isRequired)
{
   // Open the vector field group
   hid_t group = H5Gopen(this->file(), name.c_str(), H5P_DEFAULT);

   if (group >= 0)
   {
      // Storage for the field information
      std::vector<std::tuple<int, int,
         Framework::Selector::PhysicalScalarField::PointType*>>
         fieldInfo = Datatypes::FieldTools::createInfo(rComp);

      // Read the field component
      this->readRegularField(group, name + "_" + Tools::IdToHuman::toTag(id), schemeId,
         fieldInfo);

      // close group
      H5Gclose(group);

      // Adapt data if necessary
      this->adaptData(schemeId, rComp);
   }
   else if (isRequired)
   {
      throw std::logic_error("Tried to open inexistant HDF5 group");
   }
}

void VisualizationFileReader::readPhysicalTensor(const std::string&, const std::size_t schemeId,
   std::map<
      std::pair<FieldComponents::Physical::Id, FieldComponents::Physical::Id>,
      Framework::Selector::PhysicalScalarField>&,
   const bool)
{}

void VisualizationFileReader::adaptData(const std::size_t schemeId,
   Framework::Selector::PhysicalScalarField&)
{}

} // namespace Variable
} // namespace Io
} // namespace QuICC
