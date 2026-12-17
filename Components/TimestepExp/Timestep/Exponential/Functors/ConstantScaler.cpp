/**
 * @file ConstantScaler.cpp
 * @brief Source of constant scaler
 */

// System includes
//

// Project includes
//
#include "Timestep/Exponential/Functors/ConstantScaler.hpp"

namespace QuICC {

namespace Timestep {

namespace Exponential {

namespace Functors {


void ConstantScaler::addRange(const double c, const std::size_t start, const std::size_t stop)
{
   this->mCs.push_back(c);
   this->mRanges.emplace_back(start, stop);
}

void ConstantScaler::mul(Matrix& mat, const std::size_t col) const
{
   assert(col < mat.cols());
   assert(this->mCs.size() == this->mRanges.size());
   for(std::size_t i = 0; i < this->mCs.size(); i++)
   {
      const auto& c = this->mCs.at(i);
      const auto& r = this->mRanges.at(i);
      assert(r.second <= mat.rows());

      for(std::size_t j = r.first; j < r.second; j++)
      {
         mat(j,col) *= c;
      }
   }
}

void ConstantScaler::div(Matrix& mat, const std::size_t col) const
{
   assert(col < mat.cols());
   assert(this->mCs.size() == this->mRanges.size());
   for(std::size_t i = 0; i < this->mCs.size(); i++)
   {
      const auto& c = this->mCs.at(i);
      const auto& r = this->mRanges.at(i);
      assert(r.second <= mat.rows());

      for(std::size_t j = r.first; j < r.second; j++)
      {
         mat(j,col) /= c;
      }
   }
}

void ConstantScaler::reset()
{
   this->mCs.clear();
   this->mRanges.clear();
}

} // namespace Functors
} // namespace Exponential
} // namespace Timestep
} // namespace QuICC
