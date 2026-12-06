/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "Reduce.h"
#include <util/containers/Array.h>

namespace Pscf {
namespace Reduce {

   // Summation

   /*
   * Compute the sum of array elements (real).
   */
   double sum(Array<double> const & in)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);

      // Kahan summation - to reduce accumulation of error
      double sum = 0.0;
      double err = 0.0;
      double tempVal, tempSum;
      for (int i = 0; i < n; ++i) {
         tempVal = in[i] - err;
         tempSum = sum + tempVal;
         err = tempSum - sum - tempVal;
         sum = tempSum;
      }

      #if 0
     // Simple summation
      double sum = 0.0;
      for (int i = 0; i < n; i++) {
         sum += in[i];
      }
      #endif

      return sum;
   }

   /*
   * Compute the sum of slice elements (real).
   */
   double sum(Array<double> const & in, int begin, int end)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= n);

      // Kahan summation - to reduce accumulation of error
      double sum = 0.0;
      double err = 0.0;
      double tempVal, tempSum;
      for (int i = begin; i < end; ++i) {
         tempVal = in[i] - err;
         tempSum = sum + tempVal;
         err = tempSum - sum - tempVal;
         sum = tempSum;
      }

      #if 0
      // Simple summation
      double sum = 0.0;
      for (int i = begin; i < end; i++) {
         sum += in[i];
      }
      #endif

      return sum;
   }

   /*
   * Compute sum of array elements (complex).
   */
   std::complex<double> sum(Array<fftw_complex> const & a)
   {
      int n = a.capacity();
      UTIL_CHECK(n > 0);
      fftw_complex sum;
      sum[0] = 0.0;
      sum[1] = 0.0;
      for (int i = 0; i < n; i++) {
         sum[0] += a[i][0];
         sum[1] += a[i][1];
      }
      return std::complex<double>(sum[0], sum[1]);
   }

   /*
   * Compute sum of slice elements (complex).
   */
   std::complex<double> sum(Array<fftw_complex> const & a,
                            int begin, int end)
   {
      int n = a.capacity();
      UTIL_CHECK(n > 0);
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= n);
      UTIL_CHECK(end > begin);
      fftw_complex sum;
      sum[0] = 0.0;
      sum[1] = 0.0;
      for (int i = begin; i < end; i++) {
         sum[0] += a[i][0];
         sum[1] += a[i][1];
      }
      return std::complex<double>(sum[0], sum[1]);
   }

   // Sums of squares

   /*
   * Compute the sum of squares of all array elements (real).
   */
   double sumSq(Array<double> const & in)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);

      // Kahan summation - to reduce accumulation of error
      double sum = 0.0;
      double err = 0.0;
      double x, tempVal, tempSum;
      for (int i = 0; i < n; ++i) {
         x = in[i];
         tempVal = x*x - err;
         tempSum = sum + tempVal;
         err = tempSum - sum - tempVal;
         sum = tempSum;
      }

      #if 0
      // Simple summation
      double val;
      double sum = 0.0;
      for (int i = 0; i < n; i++) {
         val = in[i];
         sum += val*val;
      }
      #endif

      return sum;
   }

   /*
   * Compute sum of squares of complex array elements.
   */
   std::complex<double> sumSq(Array<fftw_complex> const & a)
   {
      int n = a.capacity();
      UTIL_CHECK(n > 0);
      double ar, ai;

      // Simple summation
      fftw_complex sum;
      sum[0] = 0.0;
      sum[1] = 0.0;
      for (int i = 0; i < n; i++) {
         ar = a[i][0];
         ai = a[i][1];
         sum[0] += ar*ar - ai*ai;
         sum[1] += 2.0 * ar * ai;
      }

      return std::complex<double>(sum[0], sum[1]);
   }

   /*
   * Compute sum of squared abs. magnitude of complex array elements.
   */
   double sumSqAbs(Array<fftw_complex> const & a)
   {
      int n = a.capacity();
      UTIL_CHECK(n > 0);
      double ar, ai;
      double sum = 0.0;

      #if 0
      // Kahan summation
      double err = 0.0;
      double tempVal, tempSum;
      for (int i = 0; i < n; ++i) {
         ar = a[i][0];
         ai = a[i][1];
         tempVal = ar*ar + ai*ai - err;
         tempSum = sum + tempVal;
         err = tempSum - sum - tempVal;
         sum = tempSum;
      }
      #endif

      #if 1
      // Simple summation
      for (int i = 0; i < n; i++) {
         ar = a[i][0];
         ai = a[i][1];
         sum += ar*ar + ai*ai;
      }
      #endif

      return sum;
   }

   // Sums of products of array elements

   /*
   * Compute Euclidean inner product of two arrays (real).
   */
   double innerProduct(Array<double> const & a,
                       Array<double> const & b)
   {
      int n = a.capacity();
      UTIL_CHECK(n > 0);
      UTIL_CHECK(b.capacity() == n);

      // Kahan summation - to reduce accumulation of error
      double sum = 0.0;
      double err = 0.0;
      double tempVal, tempSum;
      for (int i = 0; i < n; ++i) {
         tempVal = a[i]*b[i] - err;
         tempSum = sum + tempVal;
         err = tempSum - sum - tempVal;
         sum = tempSum;
      }

      #if 0
      // Simple summation
      double sum = 0.0;
      for (int i = 0; i < n; i++) {
         sum += a[i]*b[i];
      }
      #endif

      return sum;
   }

   /*
   * Compute sum of element-wise product of two complex arrays.
   */
   std::complex<double> sumProduct(Array<fftw_complex> const & a,
                                   Array<fftw_complex> const & b)
   {
      int n = a.capacity();
      UTIL_CHECK(n > 0);
      UTIL_CHECK(b.capacity() == n);

      // Initialize sum to zero
      fftw_complex sum;
      sum[0] = 0.0;
      sum[1] = 0.0;

      // Simple summation
      for (int i = 0; i < n; i++) {
         sum[0] += a[i][0] * b[i][0] - a[i][1] * b[i][1];
         sum[1] += a[i][0] * b[i][1] + a[i][1] * b[i][0];
      }

      return std::complex<double>(sum[0], sum[1]);
   }

   // Maxima

   /*
   * Compute maximum of real array elements.
   */
   double max(Array<double> const & in)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);
      double max = in[0];
      for (int i = 1; i < n; i++) {
         if (in[i] > max) max = in[i];
      }
      return max;
   }

   /*
   * Compute maximum of real array slice elements.
   */
   double max(Array<double> const & in, int begin, int end)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= n);
      UTIL_CHECK(end > begin);
      double max = in[begin];
      for (int i = begin + 1; i < end; i++) {
         if (in[i] > max) max = in[i];
      }
      return max;
   }

   /*
   * Compute maximum absolute magnitude of real array elements.
   */
   double maxAbs(Array<double> const & in)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);
      double val;
      double max = std::abs(in[0]);
      for (int i = 1; i < n; i++) {
         val = std::abs(in[i]);
         if (val > max) max = val;
      }
      return max;
   }

   /*
   * Compute maximum absolute magnitude of real array slice elements.
   */
   double maxAbs(Array<double> const & in, int begin, int end)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= n);
      UTIL_CHECK(end > begin);
      double val;
      double max = std::abs(in[begin]);
      for (int i = begin + 1; i < end; i++) {
         val = std::abs(in[i]);
         if (val > max) max = val;
      }
      return max;
   }

   // Minima

   /*
   * Compute minimum of real array elements.
   */
   double min(Array<double> const & in)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);
      double min = in[0];
      for (int i = 1; i < n; i++) {
         if (in[i] < min) min = in[i];
      }
      return min;
   }

   /*
   * Compute minimum of real array slice elements.
   */
   double min(Array<double> const & in, int begin, int end)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= n);
      UTIL_CHECK(end > begin);
      double min = in[begin];
      for (int i = begin + 1; i < end; i++) {
         if (in[i] < min) min = in[i];
      }
      return min;
   }

   /*
   * Compute minimum absolute magnitude of real array elements.
   */
   double minAbs(Array<double> const & in)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);
      double val;
      double min = std::abs(in[0]);
      for (int i = 1; i < n; i++) {
         val = std::abs(in[i]);
         if (val < min) min = val;
      }
      return min;
   }

   /*
   * Compute minimum absolute magnitude of real array slice elements.
   */
   double minAbs(Array<double> const & in, int begin, int end)
   {
      int n = in.capacity();
      UTIL_CHECK(n > 0);
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= n);
      UTIL_CHECK(end > begin);
      double val;
      double min = std::abs(in[begin]);
      for (int i = begin + 1; i < end; i++) {
         val = std::abs(in[i]);
         if (val < min) min = val;
      }
      return min;
   }

} // Reduce
} // Pscf
