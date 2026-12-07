/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "CFieldComparison.h"
#include <pscf/field/cpp/CField.h>
#include <util/containers/DArray.h>
#include <cmath>

namespace Pscf {

   using namespace Util;

   /*
   * Default constructor.
   */
   template <int D>
   CFieldComparison<D,CPT>::CFieldComparison()
    : maxDiff_(0.0),
      rmsDiff_(0.0)
   {};

   /*
   * Comparator for individual fields.
   */
   template <int D>
   double CFieldComparison<D,CPT>::compare(
                                 CField<D,CPT> const& a, 
                                 CField<D,CPT> const& b)
   {
      UTIL_CHECK(a.capacity() > 0);
      UTIL_CHECK(a.capacity() == b.capacity());
      int n = a.capacity();
      double diffSq, d0, d1;
      maxDiff_ = 0.0;
      rmsDiff_ = 0.0;
      for (int i = 0; i < n; ++i) {
         d0 = a[i][0] - b[i][0];
         d1 = a[i][1] - b[i][1];
         diffSq = d0*d0 + d1*d1;
         if (std::isnan(diffSq)) {
            // If either field has a NaN component, set both errors
            // to very high values and exit the function
            maxDiff_ = 1.0e20;
            rmsDiff_ = 1.0e20;
            return maxDiff_;
         } else {
            rmsDiff_ += diffSq;
            if (diffSq > maxDiff_) {
               maxDiff_ = diffSq;
            }
         }
      }
      rmsDiff_ = rmsDiff_/double(n);
      rmsDiff_ = sqrt(rmsDiff_);
      maxDiff_ = sqrt(maxDiff_);
      return maxDiff_;
   }

   /*
   * Comparator for arrays of fields.
   */
   template <int D>
   double CFieldComparison<D,CPT>::compare(
                                 DArray< CField<D,CPT> > const & a,
                                 DArray< CField<D,CPT> > const & b)
   {
      UTIL_CHECK(a.capacity() > 0);
      UTIL_CHECK(a.capacity() == b.capacity());
      UTIL_CHECK(a[0].capacity() > 0);
      int m = a.capacity();
      double diffSq, d0, d1;
      maxDiff_ = 0.0;
      rmsDiff_ = 0.0;
      int i, j, n;
      for (i = 0; i < m; ++i) {
         n = a[i].capacity();
         UTIL_CHECK(n > 0);
         UTIL_CHECK(n == b[i].capacity());
         for (j = 0; j < n; ++j) {
            d0 = a[i][j][0] - b[i][j][0];
            d1 = a[i][j][1] - b[i][j][1];
            diffSq = d0*d0 + d1*d1;
            if (std::isnan(diffSq)) {
               // If either field has a NaN component, set error to very
               // to very high values and exit the function
               maxDiff_ = 1.0e20;
               rmsDiff_ = 1.0e20;
               return maxDiff_;
            } else {
               rmsDiff_ += diffSq;
               if (diffSq > maxDiff_) {
                  maxDiff_ = diffSq;
               }
            }
         }
      }
      rmsDiff_ = rmsDiff_/double(m*n);
      rmsDiff_ = sqrt(rmsDiff_);
      maxDiff_ = sqrt(maxDiff_);
      return maxDiff_;
   }

   // Explicit instantiation definitions
   template class CFieldComparison<1,CPT>;
   template class CFieldComparison<2,CPT>;
   template class CFieldComparison<3,CPT>;

} // namespace Pscf
