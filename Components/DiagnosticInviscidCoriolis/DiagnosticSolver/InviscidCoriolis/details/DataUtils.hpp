/**
 * @file DataUtils.hpp
 * @brief Implementation of some data utils
 * timestepper
 */

#pragma once

// System includes
//
#include <Eigen/Dense>

// Project includes
//
#include "Types/Math.hpp"
#include "Types/Typedefs.hpp"
#include "View/View.hpp"

namespace QuICC {

namespace DiagnosticSolver {

namespace InviscidCoriolis {

namespace details {

typedef std::vector<std::pair<std::size_t,std::size_t>> PermVec;

/**
 * @brief Compute z = y
 */
template <typename TData>
void computeSet(TData& y,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const std::size_t y0);

/**
 * @brief Compute y = x
 */
template <typename TData>
void computeSet(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& y,
   const TData& x, const std::size_t x0);

/**
 * @brief Compute y = x
 */
void computeSet(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& y,
   const DecoupledZMatrix& x, const std::size_t x0);

/**
 * @brief Compute y = x
 */
void computeSet(DecoupledZMatrix& y,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const std::size_t y0);

/**
 * @brief Compute z = y
 */
template <typename TData>
void computeSet(TData& y,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const PermVec& perm);

/**
 * @brief Compute y = x
 */
template <typename TData>
void computeSet(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& y,
   const TData& x, const PermVec& perm);

/**
 * @brief Compute y = x
 */
void computeSet(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& y,
   const DecoupledZMatrix& x, const PermVec& perm);

/**
 * @brief Compute y = x
 */
void computeSet(DecoupledZMatrix& y,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const PermVec& perm);

/**
 * @brief Compute y = a*x + y
 */
template <typename TData>
void computeAXPY(TData& y, const MHDFloat a,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const PermVec& perm);

/**
 * @brief Compute y = a*x + y
 */
void computeAXPY(DecoupledZMatrix& y, const MHDFloat a,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const PermVec& perm);

/**
 * @brief Add (scaled) real part of decoupled storage to sparse matrix
 */
void addOperators(SparseMatrix& mat, const MHDFloat c,
   const DecoupledZSparse& decMat);

/**
 * @brief Add (scaled) decoupled storage to sparse matrix
 */
void addOperators(SparseMatrixZ& mat, const MHDFloat c,
   const DecoupledZSparse& decMat);

/**
 * @brief Apply correction from tuple
 */
void addCorrection(DecoupledZMatrix& rVal,
   const std::vector<std::tuple<MHDComplex, int, int>>& corr,
   const PermVec& perm);

/**
 * @brief Apply correction from tuple
 */
template <typename TData>
void addCorrection(TData& rVal,
   const std::vector<std::tuple<MHDComplex, int, int>>& corr,
   const PermVec& perm);

/**
 * @brief Compute coefficient in geostrophic expansion
 */
template <typename TData>
MHDFloat geostrophicCoeff(const std::vector<MHDFloat>& g, const TData& x, const std::size_t x0);

/**
 * @brief Compute coefficient in geostrophic expansion
 */
MHDFloat geostrophicCoeff(const std::vector<MHDFloat>& g, const DecoupledZMatrix& x, const std::size_t x0);

template <typename TData>
void addGeostrophic(TData& y, const MHDFloat c, const std::vector<MHDFloat>& g, const std::size_t y0);
void addGeostrophic(DecoupledZMatrix& y, const MHDFloat c, const std::vector<MHDFloat>& g,  const std::size_t y0);

//
//
//
//
//

template <typename TData>
void computeSet(TData& y,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const std::size_t y0)
{
   assert(static_cast<std::size_t>(y.cols()) == x.dims()[1]);
   assert(static_cast<std::size_t>(y.rows()) >= x.dims()[0] + y0);

   for (std::size_t j = 0; j < x.dims()[1]; j++)
   {
      for (std::size_t i = 0; i < x.dims()[0]; i++)
      {
         std::size_t i_ = i + y0;
         y(i_, j) = x(i, j);
      }
   }
}

inline void computeSet(DecoupledZMatrix& y,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const std::size_t y0)
{
   assert(static_cast<std::size_t>(y.real().cols()) == x.dims()[1]);
   assert(static_cast<std::size_t>(y.imag().cols()) == x.dims()[1]);
   assert(static_cast<std::size_t>(y.real().rows()) >= x.dims()[0] + y0);
   assert(static_cast<std::size_t>(y.imag().rows()) >= x.dims()[0] + y0);

   for (std::size_t j = 0; j < x.dims()[1]; j++)
   {
      for (std::size_t i = 0; i < x.dims()[0]; i++)
      {
         std::size_t i_ = i + y0;
         y.real()(i_, j) = x(i, j).real();
         y.imag()(i_, j) = x(i, j).imag();
      }
   }
}

template <typename TData>
void computeSet(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& y,
   const TData& x, const std::size_t x0)
{
   assert(static_cast<std::size_t>(x.cols()) == y.dims()[1]);
   assert(static_cast<std::size_t>(x.rows()) >= y.dims()[0] + x0);

   for (std::size_t j = 0; j < y.dims()[1]; j++)
   {
      for (std::size_t i = 0; i < y.dims()[0]; i++)
      {
         std::size_t i_ = i + x0;
         y(i, j) = x(i_, j);
      }
   }
}

inline void computeSet(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& y,
   const DecoupledZMatrix& x, const std::size_t x0)
{
   assert(static_cast<std::size_t>(x.real().cols()) == y.dims()[1]);
   assert(static_cast<std::size_t>(x.imag().cols()) == y.dims()[1]);
   assert(static_cast<std::size_t>(x.real().rows()) >= y.dims()[0] + x0);
   assert(static_cast<std::size_t>(x.imag().rows()) >= y.dims()[0] + x0);

   for (std::size_t j = 0; j < y.dims()[1]; j++)
   {
      for (std::size_t i = 0; i < y.dims()[0]; i++)
      {
         std::size_t i_ = i + x0;
         y(i, j) = MHDComplex(x.real()(i_, j), x.imag()(i_, j));
      }
   }
}

//
// computeSet with permutation
//

template <typename TData>
void computeSet(TData& y,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const std::vector<std::pair<std::size_t,std::size_t>>& perm)
{
   for (std::size_t j = 0; j < x.dims()[1]; j++)
   {
      for(auto&& p: perm)
      {
         y(p.first, j) = x(p.second, j);
      }
   }
}

inline void computeSet(DecoupledZMatrix& y,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const std::vector<std::pair<std::size_t,std::size_t>>& perm)
{
   for (std::size_t j = 0; j < x.dims()[1]; j++)
   {
      for(auto&& p: perm)
      {
         y.real()(p.first, j) = x(p.second, j).real();
         y.imag()(p.first, j) = x(p.second, j).imag();
      }
   }
}

template <typename TData>
void computeSet(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& y,
   const TData& x, const std::vector<std::pair<std::size_t,std::size_t>>& perm)
{
   for (std::size_t j = 0; j < y.dims()[1]; j++)
   {
      for(auto&& p: perm)
      {
         y(p.second, j) = x(p.first, j);
      }
   }
}

inline void computeSet(
   View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& y,
   const DecoupledZMatrix& x, const std::vector<std::pair<std::size_t,std::size_t>>& perm)
{
   for (std::size_t j = 0; j < y.dims()[1]; j++)
   {
      for(auto&& p: perm)
      {
         y(p.second, j) = MHDComplex(x.real()(p.first, j), x.imag()(p.first, j));
      }
   }
}

template <typename TData>
void computeAXPY(TData& y, const MHDFloat a,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const PermVec& perm)
{
   assert(static_cast<std::size_t>(y.cols()) == x.dims()[1]);

   if (a != 0)
   {
      if (a == 1.0)
      {
         for (std::size_t j = 0; j < x.dims()[1]; j++)
         {
            for(auto&& p: perm)
            {
               y(p.first, j) += x(p.second, j);
            }
         }
      }
      else
      {
         for (std::size_t j = 0; j < x.dims()[1]; j++)
         {
            for(auto&& p: perm)
            {
               y(p.first, j) += a * x(p.second, j);
            }
         }
      }
   }
}

inline void computeAXPY(DecoupledZMatrix& y, const MHDFloat a,
   const View::View<MHDComplex,
      View::Attributes<View::DimLevelType<View::dense_t, View::dense_t>>>& x,
   const PermVec& perm)
{
   assert(static_cast<std::size_t>(y.real().cols()) == x.dims()[1]);
   assert(static_cast<std::size_t>(y.imag().cols()) == x.dims()[1]);

   if (a != 0)
   {
      auto& yRe = y.real();
      auto& yIm = y.imag();
      if (a == 1.0)
      {
         for (std::size_t j = 0; j < x.dims()[1]; j++)
         {
            for(auto&& p: perm)
            {
               auto x_ = x(p.second, j);
               yRe(p.first, j) += x_.real();
               yIm(p.first, j) += x_.imag();
            }
         }
      }
      else
      {
         for (std::size_t j = 0; j < x.dims()[1]; j++)
         {
            for(auto&& p: perm)
            {
               auto x_ = x(p.second, j);
               auto xRe = x_.real();
               auto xIm = x_.imag();
               yRe(p.first, j) += a * xRe;
               yIm(p.first, j) += a * xIm;
            }
         }
      }
   }
}

inline void addOperators(SparseMatrix& mat, const MHDFloat c,
   const DecoupledZSparse& decMat)
{
   assert(decMat.real().rows() > 0);
   assert(decMat.real().cols() > 0);
   assert(decMat.imag().size() == 0 || decMat.imag().nonZeros() == 0);

   if (c != 1.0)
   {
      mat += c * decMat.real();
   }
   else
   {
      mat += decMat.real();
   }
}

inline void addOperators(SparseMatrixZ& mat, const MHDFloat c,
   const DecoupledZSparse& decMat)
{
   assert(decMat.real().rows() > 0);
   assert(decMat.real().cols() > 0);
   assert(decMat.imag().rows() > 0);
   assert(decMat.imag().cols() > 0);
   assert(decMat.real().rows() == decMat.imag().rows());
   assert(decMat.real().cols() == decMat.imag().cols());

   if (c != 1.0)
   {
      mat +=
         c * decMat.real().cast<MHDComplex>() + c * Math::cI * decMat.imag();
   }
   else
   {
      mat += decMat.real().cast<MHDComplex>() + Math::cI * decMat.imag();
   }
}

inline void addCorrection(DecoupledZMatrix& rVal,
   const std::vector<std::tuple<MHDComplex, int, int>>& corr,
   const PermVec& perm)
{
   for (auto&& c: corr)
   {
      auto&& val = std::get<0>(c);
      auto&& i = std::get<1>(c);
      auto&& j = std::get<2>(c);
      for(auto&& p: perm)
      {
         if(p.second == static_cast<std::size_t>(i))
         {
            rVal.real()(p.first, j) += val.real();
            rVal.imag()(p.first, j) += val.imag();
            break;
         }
      }
   }
}

template <typename TData>
inline void addCorrection(TData& rVal,
   const std::vector<std::tuple<MHDComplex, int, int>>& corr,
   const PermVec& perm)
{
   for (auto&& c: corr)
   {
      auto&& val = std::get<0>(c);
      auto&& i = std::get<1>(c);
      auto&& j = std::get<2>(c);
      for(auto&& p: perm)
      {
         if(p.second == static_cast<std::size_t>(i))
         {
            rVal(p.first, j) += val;
            break;
         }
      }
   }
}

template <typename TData>
MHDFloat geostrophicCoeff(const std::vector<MHDFloat>& g, const TData& x,
   const std::size_t x0)
{
   assert(x.cols() == 1);

   MHDFloat c = 0;
   for(std::size_t i = 0; i < g.size(); i++)
   {
      c += g.at(i) * x(x0 + 2*i,0).real();
   }

   return c;
}

inline MHDFloat geostrophicCoeff(const std::vector<MHDFloat>& g, const DecoupledZMatrix& x,
   const std::size_t x0)
{
   assert(x.real().cols() == 1);

   MHDFloat c = 0;
   for(std::size_t i = 0; i < g.size(); i++)
   {
      c += g.at(i) * x.real()(x0 + 2*i,0);
   }

   return c;
}

template <typename TData>
void addGeostrophic(TData& y, const MHDFloat c, const std::vector<MHDFloat>& g, const std::size_t y0)
{
   assert(y.cols() == 1);

   for(std::size_t i = 0; i < g.size(); i++)
   {
      y(y0 + 2*i,0) += c*g.at(i) ;
   }
}

inline void addGeostrophic(DecoupledZMatrix& y,
const MHDFloat c, const std::vector<MHDFloat>& g,  const std::size_t y0)
{
   assert(y.real().cols() == 1);

   for(std::size_t i = 0; i < g.size(); i++)
   {
      y.real()(y0 + 2*i,0) += c*g.at(i);
   }
}

} // namespace details
} // namespace InviscidCoriolis
} // namespace DiagnosticSolver
} // namespace QuICC
