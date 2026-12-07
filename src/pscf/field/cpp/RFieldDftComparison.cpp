/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "RFieldDftComparison.h"
#include <pscf/field/cpp/RFieldDft.h>
#include <util/containers/DArray.h>
#include <cmath>

namespace Pscf {

   /*
   * Default constructor.
   */
   template <int D>
   RFieldDftComparison<D,CPT>::RFieldDftComparison()
    : maxDiff_(0.0),
      rmsDiff_(0.0)
   {};

   /*
   * Comparator for individual fields.
   */
   template <int D>
   double RFieldDftComparison<D,CPT>::compare(
                              RFieldDft<D,CPT> const& a,
                              RFieldDft<D,CPT> const& b)
   {
      UTIL_CHECK(a.capacity() > 0);
      UTIL_CHECK(a.capacity() == b.capacity());
      int n = a.capacity();
      double diffSq, diff, d0, d1;
      maxDiff_ = 0.0;
      rmsDiff_ = 0.0;
      for (int i = 0; i < n; ++i) {
         d0 = a[i][0] - b[i][0];
         d1 = a[i][1] - b[i][1];
         diffSq = d0*d0 + d1*d1;
         if (std::isnan(diffSq)) {
            // If either field has a NaN component, set both 
	    // errors to very high values and exit the function
            maxDiff_ = 1.0e20;
            rmsDiff_ = 1.0e20;
            return maxDiff_;
         } else {
            rmsDiff_ += diffSq;
            diff = sqrt(diffSq);
            if (diff > maxDiff_) {
               maxDiff_ = diff;
            }
         }
      }
      rmsDiff_ = rmsDiff_/double(n);
      rmsDiff_ = sqrt(rmsDiff_);
      return maxDiff_;
   }

   /*
   * Comparator for arrays of fields.
   */
   template <int D>
   double RFieldDftComparison<D,CPT>::compare(
                              DArray< RFieldDft<D,CPT> > const & a,
                              DArray< RFieldDft<D,CPT> > const & b)
   {
      UTIL_CHECK(a.capacity() > 0);
      UTIL_CHECK(a.capacity() == b.capacity());
      UTIL_CHECK(a[0].capacity() > 0);
      int m = a.capacity();
      double diffSq, diff, d0, d1;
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
               // If either field has a NaN component, set both errors
               // to very high values and exit the function
               maxDiff_ = 1.0e20;
               rmsDiff_ = 1.0e20;
               return maxDiff_;
            } else {
               rmsDiff_ += diffSq;
               diff = sqrt(diffSq);
               if (diff > maxDiff_) {
                  maxDiff_ = diff;
               }
            }
         }
      }
      rmsDiff_ = rmsDiff_/double(m*n);
      rmsDiff_ = sqrt(rmsDiff_);
      return maxDiff_;
   }

   // Explicit instantiation definitions
   template class RFieldDftComparison<1,CPT>;
   template class RFieldDftComparison<2,CPT>;
   template class RFieldDftComparison<3,CPT>;

} // namespace Pscf
