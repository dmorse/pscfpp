#ifndef PSCF_CUDA_REDUCE_H
#define PSCF_CUDA_REDUCE_H

/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <pscf/backend/cuda/cudaTypes.h>
#include <pscf/backend/cuda/BackendArray.h>
#include <complex>

namespace Pscf {

   /**
   * Functions that perform parallel reductions on a GPU.
   *
   * A reduction is any operation that involves reducing all of the
   * elements of one or more arrays to a single scalar result. Examples
   * include taking the computation of the sum or the maximum of all
   * elements of a single array, or of a Euclidean inner product of
   * two real arrays.
   *
   * A public function is provided for each reduction operation, which
   * takes one or more BackendArray containers as inputs and returns a
   * single value. Each wrapper function is a standard C++ function that
   * may be called on the host CPU. The implementation of each such
   * wrapper function calls one of the device-wide algorithms defined
   * in the CUB library that is distributed as part of the CUDA Core
   * Compute library collection provided with the CUDA development kit.
   *
   * Reduction functions that return a real number return a value of
   * type cudaReal. Functions that return a complex number instead return
   * a value of type std::complex<cudaReal>. Complex values are returned
   * as std::complex<cudaReal> rather than cudaComplex to allow similar
   * interfaces to be used by reduction functions declared here and by
   * analogous functions defined in src/pscf/cpu/Reduced.h that take
   * take standard Array containers as inputs and perform calculations
   * on the CPU.
   *
   * \defgroup Pscf_Reduce_Cuda_Module Reduce (Cuda)
   * \ingroup Pscf_Backend_Cuda_Module
   */

   /**
   * Array reduction operations.
   *
   * \ingroup Pscf_Backend_Module
   */
   namespace Reduce {

      // Summation

      /**
      * Compute sum of real array elements.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \return  sum of elements
      */
      cudaReal sum(BackendArray<cudaReal,CUT> const & in);

      /**
      * Compute sum of real array slice elements.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \param begin  index of first element of slice
      * \param end  index one past last element
      * \return  sum of elements
      */
      cudaReal sum(BackendArray<cudaReal,CUT> const & in, 
                   int begin, int end);

      /**
      * Compute sum of complex array elements.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  complex input array
      * \return  complex sum of elements
      */
      std::complex<cudaReal> sum(BackendArray<cudaComplex,CUT> const & in);

      /**
      * Compute sum of complex array slice elements.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \param begin  index of first element of slice
      * \param end  index one past last element of slice
      * \return  sum of elements
      */
      std::complex<cudaReal> sum(BackendArray<cudaComplex,CUT> const & in,
                                 int begin, int end);

      // Sum of squares and array products

      /**
      * Compute sum of squares of real array elements.
      *
      * This function returns the square of the Euclidean norm for a
      * real array.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \return  sum of squares of elements
      */
      cudaReal sumSq(BackendArray<cudaReal,CUT> const & in);

      /**
      * Compute sum of squares of complex array elements.
      *
      * This function returns the complex sum of complex squares of
      * elements. This is not the square of the Hilbert space norm.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \return  sum of complex squares of elements
      */
      std::complex<cudaReal> sumSq(BackendArray<cudaComplex,CUT> const& in);

      /**
      * Compute sum of squared magnitudes of complex array elements.
      *
      * This function returns the real sum of the squared absolute
      * magnitude of all elements of a complex array. This is the square
      * of the conventional Hilbert space norm.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \return  sum of squared absolute magnitude of elements
      */
      cudaReal sumSqAbs(BackendArray<cudaComplex,CUT> const & in);

      // Sums of elementwise products

      /**
      * Compute the inner product of two real arrays.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param a  first real input array
      * \param b  second real input array
      * \return  Euclidean inner product
      */
      cudaReal innerProduct(BackendArray<cudaReal,CUT> const & a,
                            BackendArray<cudaReal,CUT> const & b);

      // Maxima - real array inputs

      /**
      * Compute maximum of all real array elements.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \return  value of maximum element
      */
      cudaReal max(BackendArray<cudaReal,CUT> const & in);

      /**
      * Compute maximum of elements of a real array slice.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \param begin  index of first element of slice
      * \param end  index one past last element
      * \return  value of maximum element
      */
      cudaReal max(BackendArray<cudaReal,CUT> const & in, 
                   int begin, int end);

      /**
      * Get maximum absolute magnitude of all real array elements.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \return  magnitude of the element of maximum magnitude
      */
      cudaReal maxAbs(BackendArray<cudaReal,CUT> const & in);

      /**
      * Get maximum absolute magnitude of elements of a real array slice.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \param begin  index of first element of the slice
      * \param end  index one past last element of the slice
      * \return  magnitude of the element of maximum magnitude
      */
      cudaReal maxAbs(BackendArray<cudaReal,CUT> const & in, 
                      int begin, int end);

      // Minima - real array inputs

      /**
      * Compute minimum of all real array elements.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \return  value of minimum element
      */
      cudaReal min(BackendArray<cudaReal,CUT> const & in);

      /**
      * Compute minimum of elements of a real array slice.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \param begin  index of first element of slice
      * \param end  index one past last element
      * \return  value of minimum element
      */
      cudaReal min(BackendArray<cudaReal,CUT> const & in, 
                   int begin, int end);

      /**
      * Compute minimum absolute magnitude of real array elements.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      *
      * \param in  real input array
      * \return  magnitude of element of minimum magnitude
      */
      cudaReal minAbs(BackendArray<cudaReal,CUT> const & in);

      // Memory management

      /**
      * Free any private work space currently allocated for reductions.
      *
      * \ingroup Pscf_Reduce_Cuda_Module
      */
      void freeWorkSpace();

   } // namespace Reduce
} // namespace Pscf
#endif
