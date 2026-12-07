#ifndef PSCF_CPP_FFT_TEST_H
#define PSCF_CPP_FFT_TEST_H

#include <test/UnitTest.h>
#include <test/UnitTestRunner.h>

#include <pscf/field/cpp/FFT.h>
#include <pscf/field/cpp/FFTBatched.h>
#include <pscf/field/cpp/RField.h>
#include <pscf/field/cpp/RFieldDft.h>
#include <pscf/field/cpp/CField.h>
#include <pscf/field/cpp/RFieldComparison.h>
#include <pscf/field/cpp/RFieldDftComparison.h>

#include <pscf/backend/cpp/HostSendArray.h>
#include <pscf/backend/cpp/VecOp.h>
#include <pscf/backend/cpp/Reduce.h>
#include <pscf/math/IntVec.h>

#include <util/math/Constants.h>
#include <util/format/Dbl.h>

using namespace Util;
using namespace Pscf;

class CppFftTest : public UnitTest 
{
private:

   constexpr static double tolerance_ = 1.0E-10;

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
               BackendArray<double, CPT>& rField);

};

void CppFftTest::testConstructor()
{
   printMethod(TEST_FUNC);
   {
      FFT<1,CPT> v;
   }
} 

void CppFftTest::testTransformReal1D() 
{
   printMethod(TEST_FUNC);

   int n = 10;
   IntVec<1> d;
   d[0] = n;

   FFT<1,CPT> v;
   v.setup(d);

   RField<1,CPT> in;
   in.allocate(d);
   TEST_ASSERT(in.capacity() == n);

   // Initialize input data
   double x;
   double twoPi = 2.0*Constants::Pi;
   for (int i = 0; i < n; ++i) {
      x = twoPi*float(i)/float(n); 
      in[i] = cos(x);
   }

   // Save a copy of in (to ensure input to forwardTransform is preserved)
   RField<1,CPT> inCopy(in);

   // Transform in -> out
   RFieldDft<1,CPT> out;
   out.allocate(d);
   v.forwardTransform(in, out);

   // Save a copy of out (to ensure input to inverseTransformSafe is preserved)
   RFieldDft<1,CPT> outCopy(out);

   // Inverse transform out -> in2
   RField<1,CPT> in2;
   in2.allocate(d);
   v.inverseTransformSafe(out, in2);

   // Elementwise compare in, in2, and inCopy
   for (int i = 0; i < in.capacity(); i++) {
      TEST_ASSERT(eq(in[i], in2[i]));
      TEST_ASSERT(eq(in[i], inCopy[i]));
   }

   // Elementwise compare out and outCopy
   for (int i = 0; i < out.capacity(); i++) {
      TEST_ASSERT(eq(out[i][0], outCopy[i][0]));
      TEST_ASSERT(eq(out[i][1], outCopy[i][1]));
   }

}

void CppFftTest::testTransformReal2D() 
{
   printMethod(TEST_FUNC);

   // Create mesh
   int n1 = 3;
   int n2 = 4;
   IntVec<2> d;
   d[0] = n1;
   d[1] = n2;

   // Instantiate and initialize FFT
   FFT<2,CPT> v;
   v.setup(d);

   // Initialize input data
   RField<2,CPT> in;
   in.allocate(d);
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
         in[rank] = 0.5 + 0.2*cx + 0.6*cx*cx - 0.1*sy + 0.3*cx*sy;
      }
   }

   // Save a copy of in (to ensure input to forwardTransform is preserved)
   RField<2,CPT> inCopy(in);

   // Forward transform in -> out
   RFieldDft<2,CPT> out;
   out.allocate(d);
   TEST_ASSERT(eq(in.capacity() / in.meshDimensions()[1],
                  out.capacity() / (out.meshDimensions()[1]/2 + 1)));
   v.forwardTransform(in, out);

   // Save a copy of out (to ensure input to inverseTransformSafe is preserved)
   RFieldDft<2,CPT> outCopy(out);

   // Inverse transform out -> in2
   RField<2,CPT> in2;
   in2.allocate(d);
   v.inverseTransformSafe(out, in2);

   // Elementwise compare in, in2, and inCopy
   for (int i = 0; i < in.capacity(); i++) {
      TEST_ASSERT(eq(in[i], in2[i]));
      TEST_ASSERT(eq(in[i], inCopy[i]));
   }

   // Elementwise compare out and outCopy
   for (int i = 0; i < out.capacity(); i++) {
      TEST_ASSERT(eq(out[i][0], outCopy[i][0]));
      TEST_ASSERT(eq(out[i][1], outCopy[i][1]));
   }

}

void CppFftTest::testTransformReal3D() 
{
   printMethod(TEST_FUNC);

   // Create mesh
   int n1 = 3;
   int n2 = 3;
   int n3 = 3;
   IntVec<3> d;
   d[0] = n1;
   d[1] = n2;
   d[2] = n3;

   // Instantiate and initialize objects
   FFT<3,CPT> v;
   v.setup(d);

   RField<3,CPT> in;
   RFieldDft<3,CPT> out;
   in.allocate(d);
   out.allocate(d);

   TEST_ASSERT(eq(in.capacity() / in.meshDimensions()[2],
                  out.capacity() / (out.meshDimensions()[2]/2 + 1)));

   // Generate test data
   int rank = 0;
   for (int i = 0; i < n1; i++) {
      for (int j = 0; j < n2; j++) {
         for (int k = 0; k < n3; k++){
            rank = k + ((j + (i * n2)) * n3);
            in[rank] = 1.0 + double(rank)/double(in.capacity());
         }
      }
   }

   // Save a copy of in (to ensure input to forwardTransform is preserved)
   RField<3,CPT> inCopy(in);

   // Forward transform in -> out
   v.forwardTransform(in, out);

   // Save a copy of out (to ensure input to inverseTransformSafe is preserved)
   RFieldDft<3,CPT> outCopy(out);

   // Inverse transform out -> in2
   RField<3,CPT> in2;
   in2.allocate(d);
   v.inverseTransformSafe(out, in2);

   // Elementwise compare in, in2, and inCopy
   for (int i = 0; i < in.capacity(); i++) {
      TEST_ASSERT(eq(in[i], in2[i]));
      TEST_ASSERT(eq(in[i], inCopy[i]));
   }

   // Elementwise compare out and outCopy
   for (int i = 0; i < out.capacity(); i++) {
      TEST_ASSERT(eq(out[i][0], outCopy[i][0]));
      TEST_ASSERT(eq(out[i][1], outCopy[i][1]));
   }

}

void CppFftTest::testTransformComplex1D() 
{
   printMethod(TEST_FUNC);

   int n = 10;
   IntVec<1> d;
   d[0] = n;

   FFT<1,CPT> v;
   v.setup(d);

   CField<1,CPT> in;
   in.allocate(d);
   TEST_ASSERT(in.capacity() == n);

   // Initialize input data
   double x, c, s;
   double twoPi = 2.0*Constants::Pi;
   for (int i = 0; i < n; ++i) {
      x = twoPi*float(i)/float(n); 
      c = cos(x);
      s = sin(x);
      in[i][0] = c + 0.5*c*c;
      in[i][1] = c + s + 0.5*s*s;
   }

   // Save a copy of in (to ensure input to forwardTransform is preserved)
   CField<1,CPT> inCopy(in);

   // Transform in -> out
   CField<1,CPT> out;
   out.allocate(d);
   v.forwardTransform(in, out);

   // Save a copy of out (to ensure input to inverseTransform is preserved)
   CField<1,CPT> outCopy(out);

   // Inverse transform out -> in2
   CField<1,CPT> in2;
   in2.allocate(d);
   v.inverseTransform(out, in2);

   // Elementwise compare in, in2, and inCopy
   for (int i = 0; i < in.capacity(); i++) {
      TEST_ASSERT(eq(in[i][0], in2[i][0]));
      TEST_ASSERT(eq(in[i][1], in2[i][1]));
      TEST_ASSERT(eq(in[i][0], inCopy[i][0]));
      TEST_ASSERT(eq(in[i][1], inCopy[i][1]));
   }

   // Elementwise compare out and outCopy
   for (int i = 0; i < out.capacity(); i++) {
      TEST_ASSERT(eq(out[i][0], outCopy[i][0]));
      TEST_ASSERT(eq(out[i][1], outCopy[i][1]));
   }

}

void CppFftTest::testTransformComplex2D() 
{
   printMethod(TEST_FUNC);

   int n1 = 3;
   int n2 = 4;
   IntVec<2> d;
   d[0] = n1;
   d[1] = n2;

   FFT<2,CPT> v;
   v.setup(d);

   // Initialize test data
   CField<2,CPT> in;
   in.allocate(d);
   int rank = 0;
   double x, y, cx, sx, cy, sy;
   double twoPi = 2.0*Constants::Pi;
   for (int i = 0; i < n1; i++) {
      x = twoPi*float(i)/float(n1); 
      cx = cos(x);
      sx = sin(x);
      for (int j = 0; j < n2; j++) {
         y = twoPi*float(j)/float(n2); 
         cy = cos(y);
         sy = sin(y);
         rank = j + (i * n2);
         in[rank][0] = 0.5 + 0.2*cx + 0.6*cx*cx*sy - 0.1*sy + 0.3*cx*sy;
         in[rank][1] = -0.2 - 0.2*sy + 0.4*sy*cx*sy + 0.2*cx - 0.7*sx*cy;
      }
   }

   // Save a copy of in (to ensure input to forwardTransform is preserved)
   CField<2,CPT> inCopy(in);

   // Forward transform in -> out
   CField<2,CPT> out;
   out.allocate(d);
   v.forwardTransform(in, out);

   // Save a copy of out (to ensure input to inverseTransform is preserved)
   CField<2,CPT> outCopy(out);

   // Inverse transform out -> in2
   CField<2,CPT> in2;
   in2.allocate(d);

   v.inverseTransform(out, in2);

   // Elementwise compare in, in2, and inCopy
   for (int i = 0; i < in.capacity(); i++) {
      TEST_ASSERT(eq(in[i][0], in2[i][0]));
      TEST_ASSERT(eq(in[i][1], in2[i][1]));
      TEST_ASSERT(eq(in[i][0], inCopy[i][0]));
      TEST_ASSERT(eq(in[i][1], inCopy[i][1]));
   }

   // Elementwise compare out and outCopy
   for (int i = 0; i < out.capacity(); i++) {
      TEST_ASSERT(eq(out[i][0], outCopy[i][0]));
      TEST_ASSERT(eq(out[i][1], outCopy[i][1]));
   }

}

void CppFftTest::testTransformComplex3D() 
{
   printMethod(TEST_FUNC);

   // Create mesh
   int n1 = 3;
   int n2 = 3;
   int n3 = 3;
   IntVec<3> d;
   d[0] = n1;
   d[1] = n2;
   d[2] = n3;

   // Instantiate and initialize objects
   FFT<3,CPT> v;
   v.setup(d);

   CField<3,CPT> in;
   CField<3,CPT> out;
   in.allocate(d);
   out.allocate(d);

   // Generate test data
   int rank = 0;
   double frac;
   for (int i = 0; i < n1; i++) {
      for (int j = 0; j < n2; j++) {
         for (int k = 0; k < n3; k++){
            rank = k + ((j + (i * n2)) * n3);
            frac = double(rank)/double(in.capacity());
            in[rank][0] =  0.3 + frac;
            in[rank][1] = -2.0 + frac*frac - 3.0*frac;
         }
      }
   }

   // Save a copy of in (to ensure input to forwardTransform is preserved)
   CField<3,CPT> inCopy(in);

   // Forward transform in -> out
   v.forwardTransform(in, out);

   // Save a copy of out (to ensure input to inverseTransform is preserved)
   CField<3,CPT> outCopy(out);

   // Inverse transform out -> in2
   CField<3,CPT> in2;
   in2.allocate(d);
   v.inverseTransform(out, in2);

   // Elementwise compare in, in2, and inCopy
   for (int i = 0; i < in.capacity(); i++) {
      TEST_ASSERT(eq(in[i][0], in2[i][0]));
      TEST_ASSERT(eq(in[i][1], in2[i][1]));
      TEST_ASSERT(eq(in[i][0], inCopy[i][0]));
      TEST_ASSERT(eq(in[i][1], inCopy[i][1]));
   }

   // Elementwise compare out and outCopy
   for (int i = 0; i < out.capacity(); i++) {
      TEST_ASSERT(eq(out[i][0], outCopy[i][0]));
      TEST_ASSERT(eq(out[i][1], outCopy[i][1]));
   }

}

void CppFftTest::testBatchedTransformReal1D() 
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
   BackendArray<double,CPT> rField(batchSize * rSize);
   HostSendArray<double,CPT> rField1_h;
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

void CppFftTest::testBatchedTransformReal2D() 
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
   BackendArray<fftw_complex,CPT> kField(batchSize * kSize);

   FFTBatched<2,CPT> v;
   v.setup(d, batchSize);

   // Initialize input data in host memory 
   BackendArray<double,CPT>  rField(batchSize * rSize);
   HostSendArray<double,CPT> rField_h;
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

void CppFftTest::testBatchedTransformReal3D() 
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
   BackendArray<double,CPT> rField(batchSize * rSize);
   HostSendArray<double,CPT> rField_h;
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
void CppFftTest::testBatchedTransformReal(
                       IntVec<D> const & d, 
                       int rSize, int kSize, int batchSize,
                       BackendArray<double, CPT>& rField)
{
   // Save a copy of the the original rField
   BackendArray<double,CPT> rField0(rField);

   // Allocate an array for the transformed fields
   BackendArray<fftw_complex,CPT> kField(batchSize * kSize);

   // Apply batched forward transform, rField to kField
   FFTBatched<D,CPT> v;
   v.setup(d, batchSize);
   v.forwardTransform(rField, kField);

   // Check that input array has not been changed
   BackendArray<double,CPT> rDiff(rField.capacity());
   VecOp::subVV(rDiff, rField, rField0);
   TEST_ASSERT(Reduce::maxAbs(rDiff) < tolerance_);

   // Compare individual and batched FFTs
   RField<D,CPT> rFieldSlice;
   RFieldDft<D,CPT> kFieldSlice;
   RFieldDft<D,CPT> kFieldAlt(d);
   RFieldDftComparison<D,CPT> compareDft;
   FFT<D,CPT> altFFT;
   altFFT.setup(d);
   double error = 0.0;
   double errorMax = 0.0;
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
	          << "Error (kFields) = " << Dbl(errorMax);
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


TEST_BEGIN(CppFftTest)
TEST_ADD(CppFftTest, testConstructor)
TEST_ADD(CppFftTest, testTransformReal1D)
TEST_ADD(CppFftTest, testTransformReal2D)
TEST_ADD(CppFftTest, testTransformReal3D)
TEST_ADD(CppFftTest, testTransformComplex1D)
TEST_ADD(CppFftTest, testTransformComplex2D)
TEST_ADD(CppFftTest, testTransformComplex3D)
//TEST_ADD(CppFftTest, testBatchedTransformReal1D)
//TEST_ADD(CppFftTest, testBatchedTransformReal2D)
//TEST_ADD(CppFftTest, testBatchedTransformReal3D)
TEST_END(CppFftTest)

#endif
