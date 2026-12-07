#ifndef PSCF_CUDA_FFT_TEST_H
#define PSCF_CUDA_FFT_TEST_H

#include <test/UnitTest.h>
#include <test/UnitTestRunner.h>

#include <pscf/field/cuda/FFT.h>
#include <pscf/field/cuda/FFTBatched.h>
#include <pscf/field/cuda/RField.h>
#include <pscf/field/cuda/RFieldDft.h>
#include <pscf/field/cuda/CField.h>
#include <pscf/field/cuda/RFieldDftComparison.h>

#include <pscf/backend/cuda/HostRecvArray.h>
#include <pscf/backend/cuda/HostSendArray.h>
#include <pscf/backend/cuda/VecOp.h>
#include <pscf/backend/cuda/Reduce.h>
#include <pscf/math/IntVec.h>

#include <util/math/Constants.h>
#include <util/format/Dbl.h>

using namespace Util;
using namespace Pscf;

class CudaFftTest : public UnitTest 
{


private:

   // Error tolerance for equality
   #ifdef SINGLE_PRECISION
   constexpr static cudaReal tolerance_ = 1E-5;
   #else
   #ifdef DOUBLE_PRECISION
   constexpr static cudaReal tolerance_ = 1E-10;
   #endif
   #endif

public:

   void setUp() {}
   void tearDown() {}

   void testConstructor();

   void testTransformReal1D();
   void testTransformReal2D();
   void testTransformReal3D();

   void testTransformComplex1D();
   void testTransformComplex2D();
   void testTransformComplex3D();

   void testBatchedTransformReal1D();
   void testBatchedTransformReal2D();
   void testBatchedTransformReal3D();

   template <int D>
   void testBatchedTransformReal(
               IntVec<D> const & d, 
               int rSize, int kSize, int batchSize,
               BackendArray<cudaReal, CUT>& rField);

};

void CudaFftTest::testConstructor()
{
   printMethod(TEST_FUNC);
   FFT<3,CUT> v1;
   FFTBatched<3,CUT> v2;
}

void CudaFftTest::testTransformReal1D() 
{
   printMethod(TEST_FUNC);

   // Create mesh
   int n = 100;
   int rSize = n;
   IntVec<1> d;
   d[0] = n;

   // Allocate backend arrays
   RField<1,CUT> rField(d);
   RFieldDft<1,CUT> kField(d);
   int kSize = kField.capacity();

   // Allocate non-const host array
   HostSendArray<cudaReal,CUT> rField1_h;
   rField1_h.associate(rField);

   // Allocate const host arrays
   HostRecvArray<cudaReal,CUT> rField2_h(rSize), rField3_h(rSize);
   HostRecvArray<cudaComplex,CUT> kField1_h(kSize), kField2_h(kSize);

   FFT<1,CUT> v;
   v.setup(d);

   // Initialize input data in host array rField1_h
   double x;
   double twoPi = 2.0*Constants::Pi;
   for (int i = 0; i < n; ++i) {
      x = twoPi*float(i)/float(n); 
      rField1_h[i] = cos(x);
   }

   // Copy data to device
   rField = rField1_h;

   // Transform forward, r to k
   v.forwardTransform(rField, kField);

   // Save a copy of rField on host
   // (to ensure input to forwardTransform was preserved)
   rField2_h = rField;

   // Save a copy of kField on host
   // (to ensure input to inverseTransformSafe is preserved)
   kField1_h = kField;

   // Inverse transform, k to r
   v.inverseTransformSafe(kField, rField);

   // Copy to host memory
   rField3_h = rField;
   kField2_h = kField;

   // Elementwise compare rField arrays for equality
   for (int i = 0; i < rField.capacity(); i++) {
      TEST_ASSERT(fabs(rField1_h[i] - rField2_h[i]) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i] - rField3_h[i]) < tolerance_);
   }

   // Elementwise compare kField arrays for equality
   for (int i = 0; i < kField.capacity(); i++) {
      TEST_ASSERT(fabs(kField1_h[i].x - kField2_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(kField1_h[i].y - kField2_h[i].y) < tolerance_);
   }

}

void CudaFftTest::testTransformReal2D() 
{
   printMethod(TEST_FUNC);
   
   // Create mesh
   int n1 = 12;
   int n2 = 32;
   int rSize = n1*n2;
   IntVec<2> d;
   d[0] = n1;
   d[1] = n2;

   // Allocate backend arrays
   RField<2,CUT> rField(d);
   RFieldDft<2,CUT> kField(d);
   int kSize = kField.capacity();

   // Instantiate non-const host array
   HostSendArray<cudaReal,CUT> rField1_h(rSize);

   // Instantiate const host array
   HostRecvArray<cudaReal,CUT>    rField2_h(rSize), rField3_h(rSize);
   HostRecvArray<cudaComplex,CUT> kField1_h(kSize), kField2_h(kSize);

   FFT<2,CUT> v;
   v.setup(d);

   // Initialize input data in host array rField1_h
   int rank = 0;
   double x, y, cx, sy;
   double twoPi = 2.0*Constants::Pi;
   for (int i = 0; i < n1; i++) {
      x = twoPi*float(i)/float(n1); 
      cx = cos(x);
      for (int j = 0; j < n2; j++) {
         y = twoPi*float(j)/float(n2); 
         sy = sin(y);
         rank = j + (i * n2);
         rField1_h[rank] = 0.5 + 0.2*cx + 0.6*cx*cx - 0.1*sy + 0.3*cx*sy;
      }
   }

   // Copy data to device
   rField = rField1_h;

   // Transform forward, r to k
   v.forwardTransform(rField, kField);

   // Save a copy of rField on host
   // (to ensure input to forwardTransform was preserved)
   rField2_h = rField;

   // Save a copy of kField on host
   // (to ensure input to inverseTransformSafe is preserved)
   kField1_h = kField;

   // Inverse transform, k to r
   v.inverseTransformSafe(kField, rField);

   // Copy to host memory
   rField3_h = rField;
   kField2_h = kField;

   // Elementwise compare rField arrays for equality
   for (int i = 0; i < rField.capacity(); i++) {
      TEST_ASSERT(fabs(rField1_h[i] - rField2_h[i]) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i] - rField3_h[i]) < tolerance_);
   }

   // Elementwise compare kField arrays for equality
   for (int i = 0; i < kField.capacity(); i++) {
      TEST_ASSERT(fabs(kField1_h[i].x - kField2_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(kField1_h[i].y - kField2_h[i].y) < tolerance_);
   }

}

void CudaFftTest::testTransformReal3D() 
{
   printMethod(TEST_FUNC);
   
   // create mesh
   int n1 = 12;
   int n2 = 32;
   int n3 = 16;
   int rSize= n1*n2*n3;
   IntVec<3> d;
   d[0] = n1;
   d[1] = n2;
   d[2] = n3;

   // Allocate Field arrays on device
   RField<3,CUT> rField(d);
   RFieldDft<3,CUT> kField(d);
   int kSize = kField.capacity();

   // Instantiate and allocate objects
   HostSendArray<cudaReal,CUT> rField1_h(rSize);
   HostRecvArray<cudaReal,CUT> rField2_h(rSize), rField3_h(rSize);
   HostRecvArray<cudaComplex,CUT> kField1_h(kSize), kField2_h(kSize);

   // Initialize input data in host memory 
   int rank = 0;
   for (int i = 0; i < n1; i++) {
      for (int j = 0; j < n2; j++) {
         for (int k = 0; k < n3; k++){
            rank = k + ((j + (i * n2)) * n3);
            rField1_h[rank] = 1.0 + double(rank)/double(n1*n2*n3);
         }
      }
   }

   // Copy data to device
   rField = rField1_h;

   // Transform forward, r to k
   FFT<3,CUT> v;
   v.setup(d);
   v.forwardTransform(rField, kField);

   // Save a copy of rField on host
   // (to ensure input to forwardTransform was preserved)
   rField2_h = rField;

   // Save a copy of kField on host
   // (to ensure input to inverseTransformSafe is preserved)
   kField1_h = kField;

   // Inverse transform, k to r
   v.inverseTransformSafe(kField, rField);

   // Copy to host memory
   rField3_h = rField;
   kField2_h = kField;

   // Elementwise compare rField arrays for equality
   for (int i = 0; i < rField.capacity(); i++) {
      TEST_ASSERT(fabs(rField1_h[i] - rField2_h[i]) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i] - rField3_h[i]) < tolerance_);
   }

   // Elementwise compare kField arrays for equality
   for (int i = 0; i < kField.capacity(); i++) {
      TEST_ASSERT(fabs(kField1_h[i].x - kField2_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(kField1_h[i].y - kField2_h[i].y) < tolerance_);
   }

}

void CudaFftTest::testTransformComplex1D() 
{
   printMethod(TEST_FUNC);

   // create mesh
   int n = 100;
   int rSize = n;
   IntVec<1> d;
   d[0] = n;

   // Instantiate and allocate objects
   CField<1,CUT> rField(d), kField(d);
   HostSendArray<cudaComplex,CUT> rField1_h(rSize);
   HostRecvArray<cudaComplex,CUT> rField2_h(rSize), 
	                          kField1_h(rSize),
                                  rField3_h(rSize), 
                                  kField2_h(rSize);


   // Initialize input data in a temporary array in host memory 
   double x, c, s;
   double twoPi = 2.0*Constants::Pi;
   for (int i = 0; i < n; ++i) {
      x = twoPi*float(i)/float(n); 
      c = cos(x);
      s = sin(x);
      rField1_h[i].x = c + 0.5*c*c;
      rField1_h[i].y = c + s + 0.5*c*c;
   }

   // Copy data to device
   rField = rField1_h;

   // Transform forward, r to k
   FFT<1,CUT> v;
   v.setup(d);
   v.forwardTransform(rField, kField);

   // Save a copy of rField on host
   // (to ensure input to forwardTransform was preserved)
   rField2_h = rField;

   // Save a copy of kField on host
   // (to ensure input to inverseTransform is preserved)
   kField1_h = kField;

   // Inverse transform, k to r
   v.inverseTransform(kField, rField);

   // Copy to host memory
   rField3_h = rField;
   kField2_h = kField;

   // Elementwise compare rField arrays for equality
   for (int i = 0; i < rField.capacity(); i++) {
      TEST_ASSERT(fabs(rField1_h[i].x - rField2_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i].y - rField2_h[i].y) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i].x - rField3_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i].y - rField3_h[i].y) < tolerance_);
   }

   // Elementwise compare kField arrays for equality
   for (int i = 0; i < kField.capacity(); i++) {
      TEST_ASSERT(fabs(kField1_h[i].x - kField2_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(kField1_h[i].y - kField2_h[i].y) < tolerance_);
   }

}

void CudaFftTest::testTransformComplex2D() {
   printMethod(TEST_FUNC);
   
   // create mesh
   int n1 = 12;
   int n2 = 32;
   int rSize= n1*n2;
   IntVec<2> d;
   d[0] = n1;
   d[1] = n2;

   // Instantiate and allocate objects
   CField<2,CUT> rField(d), 
                         kField(d);
   HostSendArray<cudaComplex,CUT> rField1_h(rSize);
   HostRecvArray<cudaComplex,CUT> rField2_h(rSize), 
                                  rField3_h(rSize), 
                                  kField1_h(rSize), 
                                  kField2_h(rSize);

   FFT<2,CUT> v;
   v.setup(d);

   // Initialize rField1_h on host
   int rank = 0;
   double x, y, cx, cy, sx, sy;
   double twoPi = 2.0*Constants::Pi;
   for (int i = 0; i < n1; i++) {
      x = twoPi*float(i)/float(n1); 
      cx = cos(x);
      cy = sin(x);
      for (int j = 0; j < n2; j++) {
         y = twoPi*float(j)/float(n2); 
         cy = cos(y);
         sy = sin(y);
         rank = j + (i * n2);
         rField1_h[rank].x =  0.5 + 0.2*cx + 0.6*cx*cx*sy - 0.1*sy + 0.3*cx*sy;
         rField1_h[rank].y = -0.2 - 0.2*cy + 0.4*sy*cx*sy + 0.2*cx - 0.7*sx*cy;
      }
   }

   // Copy data to device
   rField = rField1_h;

   // Transform forward, r to k
   v.forwardTransform(rField, kField);

   // Save a copy of rField on host
   // (to ensure input to forwardTransform was preserved)
   rField2_h = rField;

   // Save a copy of kField on host
   // (to ensure input to inverseTransform is preserved)
   kField1_h = kField;

   // Inverse transform, k to r
   v.inverseTransform(kField, rField);

   // Copy to host memory
   rField3_h = rField;
   kField2_h = kField;

   // Elementwise compare rField arrays for equality
   for (int i = 0; i < rField.capacity(); i++) {
      TEST_ASSERT(fabs(rField1_h[i].x - rField2_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i].y - rField2_h[i].y) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i].x - rField3_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i].y - rField3_h[i].y) < tolerance_);
   }

   // Elementwise compare kField arrays for equality
   for (int i = 0; i < kField.capacity(); i++) {
      TEST_ASSERT(fabs(kField1_h[i].x - kField2_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(kField1_h[i].y - kField2_h[i].y) < tolerance_);
   }

}

void CudaFftTest::testTransformComplex3D() {
   printMethod(TEST_FUNC);
   
   // create mesh
   int n1 = 12;
   int n2 = 32;
   int n3 = 16;
   int rSize= n1*n2*n3;
   IntVec<3> d;
   d[0] = n1;
   d[1] = n2;
   d[2] = n3;

   // Instantiate and allocate objects
   CField<3,CUT> rField(d);
   HostSendArray<cudaComplex,CUT> rField1_h(rSize);

   // Initialize input data in host memory 
   int rank = 0;
   double frac;
   for (int i = 0; i < n1; i++) {
      for (int j = 0; j < n2; j++) {
         for (int k = 0; k < n3; k++) {
            rank = k + ((j + (i * n2)) * n3);
            frac = double(rank)/double(n1*n2*n3);
            rField1_h[rank].x =  0.3 + frac;
            rField1_h[rank].y = -2.0 + frac*frac - 3.0*frac;
         }
      }
   }

   // Copy data to device
   rField = rField1_h;

   // Allocate other required information
   CField<3,CUT> kField(d);
   HostRecvArray<cudaComplex,CUT> rField2_h(rSize), 
                                  rField3_h(rSize), 
                                  kField1_h(rSize), 
                                  kField2_h(rSize);
   // Transform forward, r to k
   FFT<3,CUT> v;
   v.setup(d);
   v.forwardTransform(rField, kField);

   // Save a copy of rField on host
   // (to ensure input to forwardTransform was preserved)
   rField2_h = rField;

   // Save a copy of kField on host
   // (to ensure input to inverseTransform is preserved)
   kField1_h = kField;

   // Inverse transform, k to r
   v.inverseTransform(kField, rField);

   // Copy to host memory
   rField3_h = rField;
   kField2_h = kField;

   // Elementwise compare rField arrays for equality
   for (int i = 0; i < rField.capacity(); i++) {
      TEST_ASSERT(fabs(rField1_h[i].x - rField2_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i].y - rField2_h[i].y) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i].x - rField3_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(rField1_h[i].y - rField3_h[i].y) < tolerance_);
   }

   // Elementwise compare kField arrays for equality
   for (int i = 0; i < kField.capacity(); i++) {
      TEST_ASSERT(fabs(kField1_h[i].x - kField2_h[i].x) < tolerance_);
      TEST_ASSERT(fabs(kField1_h[i].y - kField2_h[i].y) < tolerance_);
   }

}

void CudaFftTest::testBatchedTransformReal1D() 
{
   printMethod(TEST_FUNC);

   // Create mesh
   int n = 100;
   int rSize = n;
   int kSize = n / 2 + 1;
   IntVec<1> d;
   d[0] = n;

   // Number of FFTs in batch
   int batchSize = 3;

   // Instantiate and allocate objects
   BackendArray<cudaReal,CUT> rField(batchSize * rSize);
   HostSendArray<cudaReal,CUT> rField1_h;
   rField1_h.associate(rField);

   // Initialize input data in host memory 
   double x;
   double twoPi = 2.0*Constants::Pi;
   for (int batch = 0; batch < batchSize; batch++) {
      int offset = batch * rSize;
      for (int i = 0; i < n; ++i) {
         x = twoPi*float(i)/float(n); 
         rField1_h[i + offset] = cos(x);
      }
   }
   rField = rField1_h;
   rField1_h.dissociate();

   testBatchedTransformReal(d, rSize, kSize, batchSize, rField);
}

void CudaFftTest::testBatchedTransformReal2D() 
{
   printMethod(TEST_FUNC);

   // create mesh
   int n1 = 12;
   int n2 = 32;
   int rSize = n1 * n2;
   int kSize = n1 * (n2/2 + 1);
   IntVec<2> d;
   d[0] = n1;
   d[1] = n2;

   // Number of FFTs in batch
   int batchSize = 3;

   // Instantiate and allocate objects
   BackendArray<cudaComplex,CUT> kField(batchSize * kSize);

   FFTBatched<2,CUT> v;
   v.setup(d, batchSize);

   // Initialize input data in host memory 
   BackendArray<cudaReal,CUT>  rField(batchSize * rSize);
   HostSendArray<cudaReal,CUT> rField_h;
   rField_h.associate(rField);
   int rank = 0;
   double x, y, cx, sy;
   double twoPi = 2.0*Constants::Pi;
   for (int batch = 0; batch < batchSize; batch++) {
      int offset = batch * rSize;
      for (int i = 0; i < n1; i++) {
         x = twoPi*float(i)/float(n1); 
         cx = cos(x);
         for (int j = 0; j < n2; j++) {
            y = twoPi*float(j)/float(n2); 
            sy = sin(y);
            rank = j + (i * n2) + offset;
            rField_h[rank] = 0.5 + 0.2*cx 
		            + 0.6*cx*cx - 0.1*sy + 0.3*cx*sy;
         }
      }
   }
   rField = rField_h;
   rField_h.dissociate();

   testBatchedTransformReal(d, rSize, kSize, batchSize, rField);
}

void CudaFftTest::testBatchedTransformReal3D() 
{
   printMethod(TEST_FUNC);

   // Create mesh
   int n1 = 12;
   int n2 = 32;
   int n3 = 16;
   int rSize= n1 * n2 * n3;
   int kSize= n1 * n2 * (n3/2 + 1);
   IntVec<3> d;
   d[0] = n1;
   d[1] = n2;
   d[2] = n3;

   // Number of FFTs in batch
   int batchSize = 3;

   // Initialize input data in host memory 
   BackendArray<cudaReal,CUT> rField(batchSize * rSize);
   HostSendArray<cudaReal,CUT> rField_h;
   rField_h.associate(rField);
   int offset, rank;
   for (int batch = 0; batch < batchSize; batch++) {
      offset = batch * rSize;
      for (int i = 0; i < n1; i++) {
         for (int j = 0; j < n2; j++) {
            for (int k = 0; k < n3; k++){
               rank = k + ((j + (i * n2)) * n3);
               rField_h[rank+offset] 
                     = 1.0 + double(rank+batch)/double(n1*n2*n3);
            }
         }
      }
   }
   rField = rField_h;
   rField_h.dissociate();

   testBatchedTransformReal(d, rSize, kSize, batchSize, rField);
}

template <int D>
void CudaFftTest::testBatchedTransformReal(
                       IntVec<D> const & d, 
                       int rSize, int kSize, int batchSize,
                       BackendArray<cudaReal, CUT>& rField)
{
   // Save a copy of the the original rField
   BackendArray<cudaReal,CUT> rField0(rField);

   // Allocate an array for the transformed fields
   BackendArray<cudaComplex,CUT> kField(batchSize * kSize);

   // Apply batched forward transform, rField to kField
   FFTBatched<D,CUT> v;
   v.setup(d, batchSize);
   v.forwardTransform(rField, kField);

   // Check that input array has not been changed
   BackendArray<cudaReal,CUT> rDiff(rField.capacity());
   VecOp::subVV(rDiff, rField, rField0);
   TEST_ASSERT(Reduce::maxAbs(rDiff) < tolerance_);

   // Compare individual and batched FFTs
   RField<D,CUT> rFieldSlice;
   RFieldDft<D,CUT> kFieldSlice;
   RFieldDft<D,CUT> kFieldAlt(d);
   RFieldDftComparison<D,CUT> compareDft;
   FFT<D,CUT> altFFT;
   altFFT.setup(d);
   double error;
   double errorMax = -1.0;
   for (int ib = 0; ib < batchSize; ++ib) {

      rFieldSlice.associate(rField, ib * rSize, d);
      TEST_ASSERT(rFieldSlice.capacity() == rSize);
      altFFT.forwardTransform(rFieldSlice, kFieldAlt);
      rFieldSlice.dissociate();

      kFieldSlice.associate(kField, ib * kSize, d);
      TEST_ASSERT(kFieldSlice.capacity() == kSize);
      TEST_ASSERT(kFieldAlt.capacity() == kSize);

      compareDft.compare(kFieldSlice, kFieldAlt);
      error = compareDft.maxDiff();
      if (error > errorMax) errorMax = error;
      TEST_ASSERT(error < tolerance_);

      kFieldSlice.dissociate();
   }
   //setVerbose(1);
   if (verbose() > 0) {
      Log::file() << std::endl 
	          << "Error (kFields) = " << Dbl(error);
   }

   // Inverse transform, k to r
   v.inverseTransformUnsafe(kField, rField);

   // Check recovery after a round trip
   VecOp::subVV(rDiff, rField, rField0);
   error = Reduce::maxAbs(rDiff);
   //setVerbose(1);
   if (verbose() > 0) {
      Log::file() << std::endl 
	          << "Error (rFields) = " << Dbl(error);
   }
   TEST_ASSERT(error < tolerance_);

}

TEST_BEGIN(CudaFftTest)
TEST_ADD(CudaFftTest, testConstructor)
TEST_ADD(CudaFftTest, testTransformReal1D)
TEST_ADD(CudaFftTest, testTransformReal2D)
TEST_ADD(CudaFftTest, testTransformReal3D)
TEST_ADD(CudaFftTest, testTransformComplex1D)
TEST_ADD(CudaFftTest, testTransformComplex2D)
TEST_ADD(CudaFftTest, testTransformComplex3D)
TEST_ADD(CudaFftTest, testBatchedTransformReal1D)
TEST_ADD(CudaFftTest, testBatchedTransformReal2D)
TEST_ADD(CudaFftTest, testBatchedTransformReal3D)
TEST_END(CudaFftTest)

#endif
