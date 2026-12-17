/**
 * @file EnergyScaler.cpp
 * @brief Source of constant scaler
 */

// System includes
//

// Project includes
//
#include "Timestep/Exponential/Functors/EnergyScaler.hpp"
#include "Environment/QuICCEnv.hpp"
#include "Environment/MpiTypes.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

namespace Functors {


void EnergyScaler::update(Matrix& mat, const std::size_t col)
{
   assert(col < mat.cols());
   assert(this->mCs.size() == this->mRanges.size());
   std::fill(this->mCs.begin(), this->mCs.end(), 0);
   for(std::size_t i = 0; i < this->mCs.size(); i++)
   {
      // Compute energy (assuming energy orthonormal)
      const auto& r = this->mRanges.at(i);
      assert(r.second < mat.rows());
      for(std::size_t j = r.first; j < r.second; j++)
      {
         this->mCs.at(i) += 2*mat(j,col)* mat(j,col);
      }
   }

#ifdef QUICC_MPI
   MPI_Allreduce(MPI_IN_PLACE, this->mCs.data(), this->mCs.size(), Environment::MpiTypes::type<double>(), MPI_SUM, MPI_COMM_WORLD);
#endif

   // Take square root or set to 1 if smaller than min
   const double minE = 1e-8;
   for(std::size_t i = 0; i < this->mCs.size(); i++)
   {
      if(this->mCs.at(i) >  minE)
      {
         this->mCs.at(i) = std::sqrt(this->mCs.at(i));
      }
      else
      {
         this->mCs.at(i) = 1;
      }
   }
}

} // namespace Functors
} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
