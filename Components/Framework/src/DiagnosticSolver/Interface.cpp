/**
 * @file Interface.cpp
 * @brief Implementation of the generic interface to diagnostic equation coordinator
 */

// System includes
//

// Project includes
//
#include "QuICC/DiagnosticSolver/Interface.hpp"
#include "QuICC/Tools/Formatter.hpp"
#include "Profiler/Interface.hpp"
#include "QuICC/Debug/DebuggerMacro.h"

namespace QuICC {

namespace DiagnosticSolver {

Interface::Interface(const ScalarEquation_range& scalEq, const VectorEquation_range& vectEq, Pseudospectral::Coordinator& pseudo)
   : mpPseudo(&pseudo)
{
   DebuggerMacro_msg("Creating diagnostic solver", 0);
}

void Interface::printInfo(std::ostream& stream, const std::string schemeInfo)
{
   // Create nice looking ouput header
   Tools::Formatter::printNewline(stream);
   Tools::Formatter::printLine(stream, '-');
   Tools::Formatter::printCentered(stream, "Diagnostic solver information", '*');
   Tools::Formatter::printLine(stream, '-');

   std::stringstream oss;
   int base = 20;

   // Diagnostic solver scheme
   oss << "Timestepper: " << schemeInfo;
   Tools::Formatter::printCentered(stream, oss.str(), ' ', base);
   oss.str("");

   Tools::Formatter::printLine(stream, '*');
   Tools::Formatter::printNewline(stream);
}

} // namespace DiagnosticSolver
} // namespace QuICC
