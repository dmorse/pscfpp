/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "Reduce.h"
#include "VecOp.h"
#include <pscf/backend/cuda/ThreadArray.h>
#include <pscf/backend/cuda/HostSendArray.h>
#include <pscf/backend/cuda/HostRecvArray.h>
#include <pscf/backend/cuda/DeviceMemory.h>
#include <pscf/backend/cuda/cudaErrorCheck.h>
#include <pscf/backend/cuda/complex.h>
#include <util/misc/Log.h>

//#include <thrust/reduce.h>
//#include <thrust/device_vector.h>
//#include <cub/device/device_reduce.cuh>
#include <cub/cub.cuh>

#include <complex>
#include <cmath>

namespace Pscf {
namespace Reduce {

   /*
   * Reduction functions defined here use device-wide algorithms defined
   * in the CUB library. The CUB library is part of the CUDA Core Compute
   * Library collection that is distributed with the CUDA development kit.
   *
   * The CUB reduction functions require the user to provide workspace.
   * To minimize time spent repeatedly allocating this workspace, the
   * reduceSpace static variable is used as a memory block that grows as
   * needed, but that can be re-used for operations that require a work
   * space of size less than or equal to that of the largest previous
   * required work space.
   *
   * The static variable transformSpace is used as a memory block to
   * store the results of vector operations (such as taking the absolute
   * magnitude or square of all elements) that are sometimes applied
   * before applying a reduction operation.
   *
   * Both memory pools may be de-allocated by Reduce::freeWorkSpace(),
   * but otherwise persist in memory for use as needed.
   */

   // Memory used as workspace by CUB reduction functions
   static DeviceMemory reduceSpace_{};

   // Memory used as workspace for vector operations (e.g, max or square)
   static DeviceMemory transformSpace_{};

   // Anonymous namespace, for entities that are only used in this file
   namespace {

      /*
      * Functor for adding two cudaComplex values.
      */
      struct addComplexFunctor {

         __host__ __device__ inline
         cudaComplex operator() (cudaComplex const & a,
                                 cudaComplex const & b) const
         {
            cudaComplex result;
            result.x = a.x + b.x;
            result.y = a.y + b.y;
            return result;
         }

      };

      /*
      * Compute sum of real array elements.
      *
      * Implementation uses Nvidia CUB Library functions.
      */
      cudaReal sum(cudaReal* inPtr, const int n)
      {
         UTIL_CHECK(n > 0);

         // Create output pointer
         BackendArray<cudaReal,CUT> out(1);
         cudaReal* outPtr = out.cArray();

         // Determine size of required workspace, allocate if needed
         size_t workSize = 0;
         cudaError_t error;
         error = cub::DeviceReduce::Sum(nullptr, workSize,
                                        inPtr, outPtr, n);
         UTIL_CHECK(error == cudaSuccess);
         reduceSpace_.resize(workSize);
         UTIL_CHECK(reduceSpace_.capacity() >= workSize);

         // Perform reduction
         error = cub::DeviceReduce::Sum(reduceSpace_.cArray(), workSize,
                                        inPtr, outPtr, n);
         UTIL_CHECK(error == cudaSuccess);

         // Copy to host and return value
         HostRecvArray<cudaReal,CUT> out_h;
         out_h.allocate(1);
         out_h = out;
         return out_h[0];
      }

      /*
      * Compute sum of complex array elements.
      *
      * Implementation uses Nvidia CUB Library functions.
      */
      std::complex<cudaReal> sum(cudaComplex* inPtr, const int n)
      {
         UTIL_CHECK(n > 0);

         // Create output pointer
         BackendArray<cudaComplex,CUT> out(1);
         cudaComplex* outPtr = out.cArray();

         // Determine size of required workspace and allocate if necessary
         size_t workSize = 0;
         cudaError_t error;
         auto op = addComplexFunctor{};
         cudaComplex init = makeComplex(0.0, 0.0);
         error = cub::DeviceReduce::Reduce(nullptr, workSize,
                                           inPtr, outPtr, n, op, init);
         UTIL_CHECK(error == cudaSuccess);
         reduceSpace_.resize(workSize);

         // Perform reduction
         error = cub::DeviceReduce::Reduce(reduceSpace_.cArray(), workSize,
                                           inPtr, outPtr, n, op, init);
         UTIL_CHECK(error == cudaSuccess);

         // Copy to host and return value
         HostRecvArray<cudaComplex,CUT> out_h(1);
         out_h = out;
         return std::complex<cudaReal>(out_h[0].x, out_h[0].y);
      }

      /*
      * Compute max of real array elements.
      *
      * Implementation uses Nvidia CUB Library functions.
      */
      cudaReal max(cudaReal* inPtr, const int n)
      {
         UTIL_CHECK(n > 0);

         // Create input and output pointers
         BackendArray<cudaReal,CUT> out(1);
         cudaReal* outPtr = out.cArray();

         // Determine size of required workspace, allocated if needed
         size_t workSize = 0;
         cudaError_t error;
         error = cub::DeviceReduce::Max(nullptr, workSize,
                                        inPtr, outPtr, n);
         UTIL_CHECK(error == cudaSuccess);
         reduceSpace_.resize(workSize);

         // Perform reduction
         error = cub::DeviceReduce::Max(reduceSpace_.cArray(), workSize,
                                        inPtr, outPtr, n);
         UTIL_CHECK(error == cudaSuccess);

         // Copy to host and return value
         HostRecvArray<cudaReal,CUT> out_h(1);
         out_h = out;
         return out_h[0];
      }

      /*
      * Compute min of real array elements.
      *
      * Implementation uses Nvidia CUB Library functions.
      */
      cudaReal min(cudaReal* inPtr, const int n)
      {
         UTIL_CHECK(n > 0);

         // Create output pointer
         BackendArray<cudaReal,CUT> out(1);
         cudaReal* outPtr = out.cArray();

         // Determine size of required workspace, allocated if needed
         size_t workSize = 0;
         cudaError_t error;
         error = cub::DeviceReduce::Min(nullptr, workSize,
                                        inPtr, outPtr, n);
         UTIL_CHECK(error == cudaSuccess);
         reduceSpace_.resize(workSize);

         // Perform reduction
         error = cub::DeviceReduce::Min(reduceSpace_.cArray(), workSize,
                                        inPtr, outPtr, n);
         UTIL_CHECK(error == cudaSuccess);

         // Copy to host and return value
         HostRecvArray<cudaReal,CUT> out_h(1);
         out_h = out;
         return out_h[0];
      }

   } // anonmyous namespace Pscf::Reduce::(unnamed)

   // Memory management (public)

   void freeWorkSpace()
   {
      reduceSpace_.deallocate();
      transformSpace_.deallocate();
   }

   // Reduction function definitions (public)

   /*
   * Compute sum of elements of a real array.
   *
   * This implementation uses Nvidia CUB Library functions.
   */
   cudaReal sum(BackendArray<cudaReal,CUT> const & in)
   {
      UTIL_CHECK(in.isAllocated());
      const int n = in.capacity();
      UTIL_CHECK(n > 0);

      cudaReal* inPtr = const_cast<cudaReal*>( in.cArray() );
      return sum(inPtr, n);
   }

   /*
   * Compute sum of elements of a real array slice.
   *
   * This implementation uses Nvidia CUB Library functions.
   */
   cudaReal sum(BackendArray<cudaReal,CUT> const & in, int begin, int end)
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= in.capacity());
      const int n = end - begin;
      UTIL_CHECK(n > 0);

      cudaReal* inPtr = const_cast<cudaReal*>( in.cArray() );
      inPtr += begin;
      return sum(inPtr, n);
   }

   /*
   * Compute sum of elements of a complex array.
   *
   * Implementation uses Nvidia CUB Library functions.
   */
   std::complex<cudaReal> sum(BackendArray<cudaComplex,CUT> const & in)
   {
      UTIL_CHECK(in.isAllocated());
      const int n = in.capacity();
      UTIL_CHECK(n > 0);

      cudaComplex* inPtr = const_cast<cudaComplex*>( in.cArray() );
      return sum(inPtr, n);
   }

   /*
   * Compute sum of elements of a complex array slice.
   *
   * This implementation uses Nvidia CUB Library functions.
   */
   std::complex<cudaReal> sum(BackendArray<cudaComplex,CUT> const & in,
                              int begin, int end)
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= in.capacity());
      const int n = end - begin;
      UTIL_CHECK(n > 0);

      cudaComplex* inPtr = const_cast<cudaComplex*>( in.cArray() );
      inPtr += begin;
      return sum(inPtr, n);
   }

   /*
   * Compute the sum of squares of elements of a real array.
   */
   cudaReal sumSq(BackendArray<cudaReal,CUT> const & in)
   {
      UTIL_CHECK(in.isAllocated());
      int n = in.capacity();

      // Set up temporary array for result of vector operation
      int workSize = n * sizeof(cudaReal);
      transformSpace_.resize(workSize);
      BackendArray<cudaReal,CUT> temp;
      temp.associate(transformSpace_, n);

      // Compute an array of element-wise squares
      VecOp::sqV(temp, in);

      // Compute sum of array temp of element-wise squares
      cudaReal result = Reduce::sum(temp);
      temp.dissociate();

      return result;
   }

   /*
   * Compute the sum of squares of elements of a complex array.
   */
   std::complex<cudaReal> sumSq(BackendArray<cudaComplex,CUT> const & in)
   {
      UTIL_CHECK(in.isAllocated());
      int n = in.capacity();

      // Set up temporary array for result of vector operation
      int workSize = n * sizeof(cudaComplex);
      transformSpace_.resize(workSize);
      BackendArray<cudaComplex,CUT> temp;
      temp.associate(transformSpace_, n);

      // Compute an array of element-wise squares
      VecOp::sqV(temp, in);

      // Compute sum of array temp of element-wise squares
      std::complex<cudaReal> result = Reduce::sum(temp);
      temp.dissociate();

      return result;
   }

   /*
   * Compute the sum of square absolute magnitudes for a complex array.
   */
   cudaReal sumSqAbs(BackendArray<cudaComplex,CUT> const & in)
   {
      UTIL_CHECK(in.isAllocated());
      int n = in.capacity();

      // Set up temporary array for result of vector operation
      int workSize = n * sizeof(cudaReal);
      transformSpace_.resize(workSize);
      BackendArray<cudaReal,CUT> temp;
      temp.associate(transformSpace_, n);

      // Compute an array of element-wise square absolute magnitudes
      VecOp::sqAbsV(temp, in);

      // Compute sum of array temp of element-wise square magnitudes
      cudaReal result = Reduce::sum(temp);
      temp.dissociate();

      return result;
   }

   /*
   * Compute inner product of two real arrays.
   */
   cudaReal innerProduct(BackendArray<cudaReal,CUT> const & a,
                         BackendArray<cudaReal,CUT> const & b)
   {
      UTIL_CHECK(a.isAllocated());
      UTIL_CHECK(b.isAllocated());
      UTIL_CHECK(a.capacity() == b.capacity());
      int n = a.capacity();

      // Set up temporary array for result of vector operation
      int workSize = n * sizeof(cudaReal);
      transformSpace_.resize(workSize);
      BackendArray<cudaReal,CUT> temp;
      temp.associate(transformSpace_, n);

      // Perform element-wise multiplication v[i] = a[i] * b[i]
      VecOp::mulVV(temp, a, b);

      // Compute sum of element-wise products
      cudaReal result = Reduce::sum(temp);
      temp.dissociate();

      return result;
   }

   // Maxima

   /*
   * Compute the maximum of real array elements.
   */
   cudaReal max(BackendArray<cudaReal,CUT> const & in)
   {
      UTIL_CHECK(in.isAllocated());
      const int n = in.capacity();
      UTIL_CHECK(n > 0);

      cudaReal* inPtr = const_cast<cudaReal*>( in.cArray() );
      return max(inPtr, n);
   }

   /*
   * Compute the maximum of real array slice elements.
   */
   cudaReal max(BackendArray<cudaReal,CUT> const & in, int begin, int end)
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= in.capacity());
      const int n = end - begin;
      UTIL_CHECK(n > 0);

      cudaReal* inPtr = const_cast<cudaReal*>( in.cArray() );
      inPtr += begin;
      return max(inPtr, n);
   }

   /*
   * Compute maximum absolute magnitude of real array elements.
   */
   cudaReal maxAbs(BackendArray<cudaReal,CUT> const & in)
   {
      UTIL_CHECK(in.isAllocated());
      int n = in.capacity();

      // Set up temporary array for result of vector operation
      int workSize = n * sizeof(cudaReal);
      transformSpace_.resize(workSize);
      BackendArray<cudaReal,CUT> temp;
      temp.associate(transformSpace_, n);

      // Compute an array of absolute magnitudes
      VecOp::absV(temp, in);

      // Compute maximum of array temp of absolute magnitudes
      cudaReal result = Reduce::max(temp);
      temp.dissociate();

      return result;
   }

   /*
   * Compute maximum absolute magnitude of real array slice elements.
   */
   cudaReal maxAbs(BackendArray<cudaReal,CUT> const & in, 
                   int begin, int end)
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= in.capacity());
      const int n = end - begin;
      UTIL_CHECK(n > 0);

      // Set up temporary array for result of vector operation
      int workSize = n * sizeof(cudaReal);
      transformSpace_.resize(workSize);
      BackendArray<cudaReal,CUT> temp;
      temp.associate(transformSpace_, n);

      // Compute an array of absolute magnitudes
      VecOp::absV(temp, in, 0, begin, n);

      // Compute maximum of array temp of absolute magnitudes
      cudaReal result = Reduce::max(temp);
      temp.dissociate();

      return result;
   }

   // Minima

   /*
   * Compute minimum of all elements of a real array.
   */
   cudaReal min(BackendArray<cudaReal,CUT> const & in)
   {
      UTIL_CHECK(in.isAllocated());
      const int n = in.capacity();
      UTIL_CHECK(n > 0);

      cudaReal* inPtr = const_cast<cudaReal*>( in.cArray() );
      return min(inPtr, n);
   }

   /*
   * Compute minimum of elements of a real array slice.
   */
   cudaReal min(BackendArray<cudaReal,CUT> const & in, 
                int begin, int end)
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= in.capacity());
      const int n = end - begin;
      UTIL_CHECK(n > 0);

      cudaReal* inPtr = const_cast<cudaReal*>( in.cArray() );
      inPtr += begin;
      return min(inPtr, n);
   }

   /*
   * Compute the minimum absolute magnitude of array elements.
   */
   cudaReal minAbs(BackendArray<cudaReal,CUT> const & in)
   {
      UTIL_CHECK(in.isAllocated());
      int n = in.capacity();

      // Set up temporary array for result of vector operation
      int workSize = n * sizeof(cudaReal);
      transformSpace_.resize(workSize);
      BackendArray<cudaReal,CUT> temp;
      temp.associate(transformSpace_, n);

      // Compute an array of absolute magnitudes
      VecOp::absV(temp, in);

      // Compute minimum of array temp of absolute magnitudes
      cudaReal result = Reduce::min(temp);
      temp.dissociate();

      return result;
   }

   /*
   * Compute minimum absolute magnitude of real array slice elements.
   */
   cudaReal minAbs(BackendArray<cudaReal,CUT> const & in, 
                   int begin, int end)
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(begin >= 0);
      UTIL_CHECK(end <= in.capacity());
      const int n = end - begin;
      UTIL_CHECK(n > 0);

      // Set up temporary array for result of absV vector operation
      BackendArray<cudaReal,CUT> temp;
      int workSize = n * sizeof(cudaReal);
      transformSpace_.resize(workSize);
      temp.associate(transformSpace_, n);

      // Compute an array of absolute magnitudes
      VecOp::absV(temp, in, 0, begin, end);

      // Compute minimum of array temp of absolute magnitudes
      cudaReal result = Reduce::min(temp);
      temp.dissociate();

      return result;
   }

} // namespace Reduce
} // namespace Pscf
