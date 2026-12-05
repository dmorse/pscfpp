#ifndef PSCF_FFT_BATCHED_CU_H
#define PSCF_FFT_BATCHED_CU_H

/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <pscf/backend/cuda/CUT.h>           // class template argument
#include <pscf/backend/cuda/BackendArray.h>  // function parameter 
#include <pscf/backend/cuda/cudaTypes.h>     // function parameter argument
#include <pscf/math/IntVec.h>                // member

#include <cufft.h>                           // member (cufftHandle)

namespace Pscf {

   using namespace Util;

   // Primary template declaration
   template <int D, class T> class FFTBatched;

   /**
   * Batched Fourier transform wrapper for real data.
   *
   * \ingroup Pscf_Field_Cuda_Module
   */
   template <int D>
   class FFTBatched<D, CUT>
   {

   public:

      /**
      * Default constructor.
      */
      FFTBatched();

      /**
      * Destructor.
      */
      virtual ~FFTBatched();

      /**
      * Set up FFT calculation (get grid dimensions and make FFT plan)
      *
      * This function may only be called once, and isSetup() = true after
      * it is called. It sets the grid dimensions, which are immutable
      * thereafter, sets and initial batch size, and makes FFT plans for
      * forward and inverse batched transformations.
      *
      * \throw Exception if isSetup() == false
      *
      * \param meshDimensions  dimensions of real-space grid
      * \param batchSize  number of simultaneous FFTs to perform
      */
      void setup(IntVec<D> const & meshDimensions, int batchSize);

      /**
      * Set the batch size to a new value.
      *
      * This function must be called after setup.
      *
      * \throw Exception if isSetup() == false
      *
      * \param batchSize  new batch size.
      */
      void resetBatchSize(int batchSize);

      /**
      * Compute batched forward (real-to-complex) DFTs.
      *
      * The resulting complex array is the output of cuFFT's batched
      * forward transform method scaled by a factor of 1/N (where N is
      * the number of grid points). The scaling ensures that a round-trip
      * Fourier transform (forward + inverse) reproduces the original
      * input array.
      *
      * The number of Fourier transforms performed per batch, known as the
      * batch size, is initialized by the setup() function and may be reset
      * by the resetBatchSize() function.
      *
      * This transform is inherently "safe", meaning that the input array
      * will not be modified during the DFT.
      *
      * \param rFields  real values on r-grid (input, gpu mem)
      * \param kFields  complex values on k-grid (output, gpu mem)
      */
      void forwardTransform(BackendArray<cudaReal,CUT> const & rFields,
                            BackendArray<cudaComplex,CUT>& kFields) const;

      /**
      * Compute inverse (complex-to-real) Fourier transform.
      *
      * The resulting real array is the unaltered output of cuFFT's inverse
      * transform function.
      *
      * This transform is inherently "unsafe", meaning that the input array
      * will be overwritten during the DFT. Accordingly, the input array
      * is not const, as it is for safe transform methods.
      *
      * \param kFields  complex values on k-grid (input, gpu mem)
      * \param rFields  real values on r-grid (output, gpu mem)
      */
      void inverseTransformUnsafe(
                       BackendArray<cudaComplex,CUT>& kFields,
                       BackendArray<cudaReal,CUT>& rFields) const;

      /**
      * Return the dimensions of the grid for which this was allocated.
      */
      const IntVec<D>& meshDimensions() const;

      /**
      * Has the setup method been called?
      */
      bool isSetup() const;

   private:

      /// Vector containing number of r-grid points in each direction.
      IntVec<D> meshDimensions_;

      /// Vector containing number of k-grid points in each direction.
      IntVec<D> kMeshDimensions_;

      /// Number of FFTs in batch
      int batchSize_;

      /// Number of points in r-space grid
      int rSize_;

      /// Number of points in k-space grid
      int kSize_;

      /// Pointer to a plan for a forward transform.
      cufftHandle fPlan_;

      /// Pointer to a plan for an inverse transform.
      cufftHandle iPlan_;

      /// Have array dimension and plan been initialized?
      bool isSetup_;

      // Private member functions

      /**
      * Make cuFFT plans for transform and inverse transform.
      *
      * \param batchSize  number of simultaneous FFTs to perform
      */
      void makePlans(int batchSize);

      /**
      * Destroy any existing plans.
      */
      void destroyPlans();

   };

   // Inline member functions

   // Return the dimensions of the grid for which this was allocated.
   template <int D> inline
   const IntVec<D>& FFTBatched<D,CUT>::meshDimensions() const
   {  return meshDimensions_; }

   // Has the setup method been called?
   template <int D> inline
   bool FFTBatched<D,CUT>::isSetup() const
   { return isSetup_; }

   // Explicit instantiation declarations
   extern template class FFTBatched<1, CUT>;
   extern template class FFTBatched<2, CUT>;
   extern template class FFTBatched<3, CUT>;

}
#endif
