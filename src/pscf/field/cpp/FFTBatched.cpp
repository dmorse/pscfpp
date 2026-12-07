/*
* PSCF - Polymer Self-Consistent Field 
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "FFTBatched.h"
#include <pscf/backend/cpp/BackendArray.h>
#include <pscf/backend/cpp/VecOp.h>
#include <util/global.h>

/*
* A note about use of const_cast:
*
* The FFTW library is used in this file to perform discrete Fourier
* transforms. FFTW's complex-to-real inverse transform overwrites its
* input array, but all other out-of-place transforms leave the input
* array unaltered. However, all transforms in the FFTW library require
* non-const pointers to the input array, even though they do not alter
* the array. This interface is an unavoidable result of the fact that 
* the FFTW library is written in C (not C++), which does not define a 
* const attribute.
*
* In order to maintain const-correctness in PSCF, this class accepts
* const input arrays for its methods that perform Fourier transforms,
* unless the transform is expected to modify / overwrite its input (as
* is the case for complex-to-real inverse transforms). This indicates 
* to the caller of the method that the input array will not be altered, 
* which is an accurate representation of the expected behavior.
*
* However, the const-correctness of the interface of this class creates a 
* conflict with the FFTW library's use of non-const pointers. This conflict
* is resolved using a const_cast, in which the const pointer to the input
* array is made non-const when passed into FFTW functions. The use of
* const_cast is reserved only for cases in which we are confident that 
* the input array will not be modified.
*
* For more information about the relevant FFTW methods, see the FFTW
* documentation at https://www.fftw.org/fftw3_doc/index.html. In Section
* 4.3.2, it is stated that, by default, "an out-of-place transform must
* not change its input array," except for complex-to-real transforms, in
* which case "no input-preserving algorithms are implemented." Finally,
* we note that the unit tests for this FFT class check that the input
* array is unaltered, allowing developers to continually ensure that
* the FFTW functions do not modify their input unexpectedly.
*/

namespace Pscf {

   using namespace Util;

   /*
   * Constructor.
   */
   template <int D>
   FFTBatched<D,CPT>::FFTBatched()
    : meshDimensions_(0),
      kMeshDimensions_(0),
      rSize_(0),
      kSize_(0),
      batchSize_(0),
      fPlan_(nullptr),
      iPlan_(nullptr),
      isSetup_(false)
   {}

   /*
   * Destructor.
   */
   template <int D>
   FFTBatched<D,CPT>::~FFTBatched()
   {  destroyPlans(); }

   /*
   * Set up FFT calculation (store grid dimensions and make FFT plan)
   */
   template <int D>
   void FFTBatched<D,CPT>::setup(IntVec<D> const & meshDimensions, 
                                 int batchSize)
   {
      // Preconditions
      UTIL_CHECK(!isSetup_);
      UTIL_CHECK(batchSize > 0);

      // Set Mesh dimensions
      rSize_ = 1;
      kSize_ = 1;
      for (int i = 0; i < D; ++i) {
         UTIL_CHECK(meshDimensions[i] > 0);
         meshDimensions_[i] = meshDimensions[i];
         if (i < D - 1) {
            kMeshDimensions_[i] = meshDimensions[i];
         } else {
            kMeshDimensions_[i] = (meshDimensions[i]/2 + 1);
         }
         rSize_ *= meshDimensions_[i];
         kSize_ *= kMeshDimensions_[i];
      }

      // Make FFT plans
      makePlans(batchSize);

      isSetup_ = true;
   }

   /*
   * Set the batch size to a new value. isSetup() must already be true.
   */
   template <int D>
   void FFTBatched<D,CPT>::resetBatchSize(int batchSize)
   {
      // Preconditions
      UTIL_CHECK(isSetup_);
      UTIL_CHECK(batchSize > 0);

      if (batchSize != batchSize_) {
         destroyPlans();
         makePlans(batchSize);
      }
   }

   /*
   * Execute forward transform.
   */
   template <int D>
   void FFTBatched<D,CPT>::forwardTransform(
                        BackendArray<double,CPT> const & rFields,
                        BackendArray<fftw_complex,CPT>& kFields) const
   {
      // Preconditions
      UTIL_CHECK(isSetup_);
      UTIL_CHECK(rFields.capacity() == rSize_ * batchSize_);
      UTIL_CHECK(kFields.capacity() == kSize_ * batchSize_);

      // Perform FFT
      // (See note at top of file explaining this use of const_cast)
      fftw_execute_dft_r2c(fPlan_,
                           const_cast<double*>(rFields.cArray()),
                           kFields.cArray());

      // Rescale output data in-place
      double scale = 1.0/double(rSize_);
      VecOp::mulEqS(kFields, scale);
   }

   /*
   * Execute inverse (complex-to-real) transform.
   */
   template <int D>
   void FFTBatched<D,CPT>::inverseTransformUnsafe(
                           BackendArray<fftw_complex,CPT>& kFields,
                           BackendArray<double,CPT>& rFields) const
   {
      // Preconditions
      UTIL_CHECK(isSetup_);
      UTIL_CHECK(kFields.capacity() == kSize_ * batchSize_);
      UTIL_CHECK(rFields.capacity() == rSize_ * batchSize_);

      fftw_execute_dft_c2r(iPlan_, kFields.cArray(), rFields.cArray());

   }

   // Private member function

   /*
   * Make plans for batched FFTs with a specified batch size.
   */
   template <int D>
   void FFTBatched<D,CPT>::makePlans(int batchSize)
   {
      // Preconditions
      UTIL_CHECK(kSize_ > 0);
      UTIL_CHECK(rSize_ > 0);
      UTIL_CHECK(batchSize > 0);

      batchSize_ = batchSize;

      // Create parameters required by planning function
      int n[D];
      for(int i = 0; i < D; i++) {
         UTIL_CHECK(meshDimensions_[i] > 0);
         n[i] = meshDimensions_[i];
      }
      int rstride = 1;  // sequential elements
      int kstride = 1;  // sequential elements
      int rdist = rSize_;    
      int kdist = kSize_;
      int* rnembed = NULL;
      int* knembed = NULL;

      // Create local arrays used for planning
      BackendArray<double,CPT> rFields;
      BackendArray<fftw_complex,CPT> kFields;
      rFields.allocate(rSize_);
      kFields.allocate(kSize_);
      
      fPlan_ = fftw_plan_many_dft_r2c(
                       D, n, batchSize_,
                       rFields.cArray(), rnembed, rstride, rdist,
                       kFields.cArray(), knembed, kstride, kdist,
                       FFTW_ESTIMATE);
      iPlan_ = fftw_plan_many_dft_c2r(
                       D, n, batchSize_,
                       kFields.cArray(), knembed, kstride, kdist,
                       rFields.cArray(), rnembed, rstride, rdist,
                       FFTW_ESTIMATE);

      // Local arrays rFields & kFields deallocated upon destruction
   }

   /*
   * Destroy plans.
   */
   template <int D>
   void FFTBatched<D,CPT>::destroyPlans()
   {
      if (isSetup_) {
         fftw_destroy_plan(fPlan_);
         fftw_destroy_plan(iPlan_);
      }
   }

   // Explicit instantiation definitions
   template class FFTBatched<1,CPT>;
   template class FFTBatched<2,CPT>;
   template class FFTBatched<3,CPT>;

} 
