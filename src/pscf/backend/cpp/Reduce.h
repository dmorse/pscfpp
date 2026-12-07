#ifndef PSCF_CPU_REDUCE_H
#define PSCF_CPU_REDUCE_H

/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <pscf/backend/cpp/complex.h>
#include <fftw3.h>

// Forward declaration
namespace Util {
   template <typename T> class Array;
}

namespace Pscf {

   using namespace Util;

   /**
   * Functions that perform reductions (C++ CPU backend).
   *
   * A reduction is a operation that takes one or more arrays as inputs
   * and returns a scalar result, such as a sum of elements, a maximum
   * or minimum element, or an inner product.
   *
   * Complex reduction results are returned as std::complex<double>
   * values because the fftw_complex type is an alias for an array types,
   * double[2], that cannot be returned by value.
   *
   * \defgroup Pscf_Reduce_Cpp_Module Reduce (C++ backend)
   * \ingroup Pscf_Backend_Cpp_Module
   */

   /**
   * Functions that perform array reductions.
   */
   namespace Reduce {

      // Summation

      /**
      * Compute sum of real array elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \return  sum of all array elements
      */
      double sum(Array<double> const & in);

      /**
      * Compute sum of real array slice elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \param begin  index of first element in slice
      * \param end  index one past the last in slice
      * \return  sum of elements with indices [begin, end-1]
      */
      double sum(Array<double> const & in, int begin, int end);

      /**
      * Compute sum of complex array elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param a  input array
      * \return sum of all elements of complex array a
      */
      std::complex<double> sum(Array<fftw_complex> const & a);

      /**
      * Compute sum of of complex array slice elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param a  input array
      * \param begin  index of first element of slice
      * \param end  index one past the last element
      * \return sum of elements with indices [begin, end-1]
      */
      std::complex<double> sum(Array<fftw_complex> const & a,
                               int begin, int end);

      // Sums of squares of elements

      /**
      * Compute sum of of squares of real array elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \return sum of squares of elements
      */
      double sumSq(Array<double> const & in);

      /**
      * Compute sum of squared absolute magnitude of complex array elements.
      *
      * This returns the complex sum of squares of the elements of a
      * complex array. It is not the square of the Hilbert space norm.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param a  input array
      * \return complex sum of squares of complex array elements
      */
      std::complex<double> sumSq(Array<fftw_complex> const & a);

      /**
      * Compute sum of squared abs. magnitudes of complex array elements.
      *
      * This returns the square of the real-valued Hilbert space norm. 
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param a  input array
      * \return sum of squared abs. magnitudes of complex array elements
      */
      double sumSqAbs(Array<fftw_complex> const & a);

      // Element-wise array products

      /**
      * Compute Euclidean inner product of two real arrays .
      *
      * The result is a sum of a[i]*b[i], summed over all valid i.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param a  first input array
      * \param b  second input array
      */
      double innerProduct(Array<double> const & a,
                          Array<double> const & b);

      /**
      * Compute sum of complex products of elements of two complex arrays.
      *
      * The result is a sum of a[i]*b[i], summed over all valid i.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param a  first input array
      * \param b  second input array
      * \return sum of elementwise complex products a[i]*b[i]
      */
      std::complex<double> sumProduct(Array<fftw_complex> const & a,
                                      Array<fftw_complex> const & b);

      // Maxima

      /**
      * Compute maximum of real array elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      */
      double max(Array<double> const & in);

      /**
      * Compute maximum of real array slice elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \param begin  index of first element in slice
      * \param end  index one past the last in slice
      * \return  maximum of elements with indices [begin, end-1]
      */
      double max(Array<double> const & in, int begin, int end);

      /**
      * Compute maximum absolute magnitude of real array elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \return  maximum absolute value
      */
      double maxAbs(Array<double> const & in);

      /**
      * Compute maximum absolute magnitude of real array slice elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \param begin  index of first element in slice
      * \param end  index one past the last in slice
      * \return  maximum absolute value
      */
      double maxAbs(Array<double> const & in, int begin, int end);

      // Minima

      /**
      * Compute minimum of real array elements .
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \return  value of minimum element
      */
      double min(Array<double> const & in);

      /**
      * Compute value of minimum element in a real array slice.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \param begin  index of first element in slice
      * \param end  index one past the last in slice
      * \return  minimum of elements with indices [begin, end-1]
      */
      double min(Array<double> const & in, int begin, int end);

      /**
      * Compute minimum absolute magnitude of real array elements.
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \return  minimum absolute value of all elements
      */
      double minAbs(Array<double> const & in);

      /**
      * Compute minimum absolute magnitude of real array slice elements .
      *
      * \ingroup Pscf_Reduce_Cpp_Module
      *
      * \param in  input array
      * \param begin  index of first element in slice
      * \param end  index one past the last in slice
      * \return  minimum absolute value of all elements in slice
      */
      double minAbs(Array<double> const & in, int begin, int end);

   } // namespace Reduce
} // namespace Pscf
#endif
