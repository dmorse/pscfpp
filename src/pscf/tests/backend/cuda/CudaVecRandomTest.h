#ifndef PSCF_CUDA_RANDOM_TEST_H
#define PSCF_CUDA_RANDOM_TEST_H

#include <test/UnitTest.h>
#include <test/UnitTestRunner.h>

#include <pscf/backend/cuda/CUT.h>
#include <pscf/backend/cuda/VecRandom.h>
#include <pscf/backend/cuda/HostSendArray.h>
#include <pscf/backend/cuda/HostRecvArray.h>
#include <pscf/backend/cuda/VecOp.h>
#include <util/format/Int.h>
#include <util/format/Dbl.h>
#include <util/misc/Exception.h>

#include <iostream>
#include <fstream>

using namespace Util;
using namespace Pscf;

class CudaVecRandomTest : public UnitTest 
{

public:

   void setUp()
   {  setVerbose(0); }

   void tearDown()
   {}

   void testConstructor()
   {
      printMethod(TEST_FUNC);
      VecRandom<CUT> random;
      random.setSeed(6712983651284);
   }

   void testUniformDouble()
   {
      printMethod(TEST_FUNC);
      VecRandom<CUT> random;
      random.setSeed(6712983651284);

      int n = 100000;
      BackendArray<cudaReal,CUT> d_(n);
      HostRecvArray<cudaReal,CUT> h_(n);

      random.uniform(d_);

      h_ = d_;

      //setVerbose(1);
      if (verbose() > 0) {
         std::cout << std::endl;
      }

      cudaReal mean = 0.5;
      cudaReal stddev = 1.0/sqrt(12.0);
      cudaReal ave = 0.0;
      cudaReal var = 0.0;
      cudaReal val = 0.0;
      for (int i = 0; i < n; ++i) {
         TEST_ASSERT(h_[i] > 0.0);
         TEST_ASSERT(h_[i] <= 1.0);
         val = h_[i] - mean;
         ave += val;
         var += val*val;
         if (verbose() > 1) {
            std::cout << Int(i,5) << "  " 
                      << Dbl(h_[i]) << std::endl;
         }
      }
      ave = ave/cudaReal(n);
      var = var/cudaReal(n);
      ave = ave;
      var = sqrt(var) - stddev;
      ave = ave/stddev;
      var = var/stddev;
      if (verbose() > 0) {
         std::cout << "Average  " << ave << std::endl;
         std::cout << "StdDev   " << var << std::endl;
      }
      TEST_ASSERT(fabs(ave) < 0.1);
      TEST_ASSERT(fabs(var) < 0.1);

   }

   void testUniformFloat()
   {
      printMethod(TEST_FUNC);

      VecRandom<CUT> random;
      random.setSeed(6712983651284);

      int n = 100000;
      BackendArray<cudaReal,CUT> df_(n);
      HostRecvArray<cudaReal,CUT> hf_(n);

      random.uniform(df_);

      hf_ = df_;

      //setVerbose(1);
      if (verbose() > 0) {
         std::cout << std::endl;
      }

      cudaReal mean = 0.5;
      cudaReal stddev = 1.0/sqrt(12.0);
      cudaReal ave = 0.0;
      cudaReal var = 0.0;
      cudaReal val = 0.0;
      for (int i = 0; i < n; ++i) {
         TEST_ASSERT(hf_[i] > 0.0);
         TEST_ASSERT(hf_[i] <= 1.0);
         val = hf_[i] - mean;
         ave += val;
         var += val*val;
         if (verbose() > 1) {
            std::cout << Int(i,5) << "  " 
                      << Dbl(hf_[i]) << std::endl;
         }
      }
      ave = ave/cudaReal(n);
      var = var/cudaReal(n);
      ave = ave;
      var = sqrt(var) - stddev;
      ave = ave/stddev;
      var = var/stddev;
      if (verbose() > 0) {
         std::cout << "Average  " << ave << std::endl;
         std::cout << "StdDev   " << var << std::endl;
      }
      TEST_ASSERT(fabs(ave) < 0.1);
      TEST_ASSERT(fabs(var) < 0.1);

   }

   void testUniformRangeDouble()
   {
      printMethod(TEST_FUNC);
      VecRandom<CUT> random;
      random.setSeed(6712983651284);

      int n = 100000;
      BackendArray<cudaReal,CUT> d_(n);
      HostRecvArray<cudaReal,CUT> h_(n);

      const cudaReal min = -1.34;
      const cudaReal max =  3.57;
      random.uniform(d_, min, max);

      h_ = d_;

      //setVerbose(1);
      if (verbose() > 0) {
         std::cout << std::endl;
      }

      const cudaReal mean = 0.5*(min + max);
      const cudaReal diff = max - min;
      const cudaReal stddev = diff/sqrt(12.0);

      cudaReal ave = 0.0;
      cudaReal var = 0.0;
      cudaReal val = 0.0;
      for (int i = 0; i < n; ++i) {
         TEST_ASSERT(h_[i] >= min);
         TEST_ASSERT(h_[i] < max);
         val = h_[i] - mean;
         ave += val;
         var += val*val;
         if (verbose() > 1) {
            std::cout << Int(i,5) << "  " 
                      << Dbl(h_[i]) << std::endl;
         }
      }
      ave = ave/cudaReal(n);
      var = var/cudaReal(n);
      ave = ave;
      var = sqrt(var) - stddev;
      ave = ave/stddev;
      var = var/stddev;
      if (verbose() > 0) {
         std::cout << "Average  " << ave << std::endl;
         std::cout << "StdDev   " << var << std::endl;
      }
      TEST_ASSERT(fabs(ave) < 0.1);
      TEST_ASSERT(fabs(var) < 0.1);

   }

   void testNormalDouble()
   {
      printMethod(TEST_FUNC);
      VecRandom<CUT> random;
      random.setSeed(6712983651284);
      
      int n = 100000;
      BackendArray<cudaReal,CUT> d_(n);
      HostRecvArray<cudaReal,CUT> h_(n);

      cudaReal mean = 1.0;
      cudaReal stddev = 0.5; 
      random.normal(d_, stddev, mean);

      h_ = d_;

      //setVerbose(1);
      if (verbose() > 0) {
         std::cout << std::endl;
      }

      cudaReal ave = 0.0;
      cudaReal var = 0.0;
      cudaReal val = 0.0;
      for (int i = 0; i < n; ++i) {
         val = h_[i] - mean;
         ave += val;
         var += val*val;
      }
      ave = ave/cudaReal(n);
      var = var/cudaReal(n);
      ave = ave;
      var = sqrt(var) - stddev;
      ave = ave/stddev;
      var = var/stddev;
      if (verbose() > 0) {
         std::cout << "Average  " << ave << std::endl;
         std::cout << "StdDev   " << var << std::endl;
      }
      TEST_ASSERT(fabs(ave) < 0.1);
      TEST_ASSERT(fabs(var) < 0.1);
   }

   void testNormalFloat()
   {
      printMethod(TEST_FUNC);
      VecRandom<CUT> random;
      random.setSeed(6712983651284);

      int n = 100000;
      BackendArray<cudaReal,CUT> df_(n);
      HostRecvArray<cudaReal,CUT> hf_(n);

      cudaReal mean = 1.0;
      cudaReal stddev = 0.5; 
      random.normal(df_, stddev, mean);

      hf_ = df_;

      //setVerbose(1);
      if (verbose() > 0) {
         std::cout << std::endl;
      }

      cudaReal ave = 0.0;
      cudaReal var = 0.0;
      cudaReal val = 0.0;
      for (int i = 0; i < n; ++i) {
         val = hf_[i] - mean;
         ave += val;
         var += val*val;
      }
      ave = ave/cudaReal(n);
      var = var/cudaReal(n);
      ave = ave;
      var = sqrt(var) - stddev;
      ave = ave/stddev;
      var = var/stddev;
      if (verbose() > 0) {
         std::cout << "Average  " << ave << std::endl;
         std::cout << "StdDev   " << var << std::endl;
      }
      TEST_ASSERT(fabs(ave) < 0.1);
      TEST_ASSERT(fabs(var) < 0.1);
   }

   /*
   * Normal random numbers for arrays with an odd number of elements.
   *
   * Every element must be set, and the values of a large array must
   * have the requested mean and standard deviation.
   */
   void testNormalOdd()
   {
      printMethod(TEST_FUNC);

      VecRandom<CUT> random;
      random.setSeed(6712983651284);

      const cudaReal mean = 1.0;
      const cudaReal stddev = 0.5;
      const cudaReal unset = 1.0E+30;

      int sizes[3] = {1, 3, 100001};
      for (int s = 0; s < 3; ++s) {
         int n = sizes[s];
         BackendArray<cudaReal,CUT> d_(n);
	 VecOp::eqS(d_, unset);
         HostRecvArray<cudaReal,CUT> h_(n);
         h_ = d_;

         bool thrown = false;
         try {
            random.normal(d_, stddev, mean);
         } catch (Exception& e) {
            thrown = true;
         }
         TEST_ASSERT(!thrown);
         h_ = d_;

         cudaReal ave = 0.0;
         cudaReal var = 0.0;
         cudaReal val = 0.0;
         for (int i = 0; i < n; ++i) {
            val = h_[i] - mean;
            TEST_ASSERT(fabs(val) < 10.0*stddev);
            ave += val;
            var += val*val;
         }
         if (n > 1000) {
            ave = ave/cudaReal(n);
            var = var/cudaReal(n);
            var = sqrt(var) - stddev;
            ave = ave/stddev;
            var = var/stddev;
            TEST_ASSERT(fabs(ave) < 0.1);
            TEST_ASSERT(fabs(var) < 0.1);
         }
      }
   }

   /*
   * Normal random numbers for a slice of a larger array that begins at
   * index 1, which is not aligned to the size of a pair of values.
   *
   * The slice must get the same values as a separate array from a
   * generator with the same seed, and the rest of the larger array
   * must not change.
   */
   void testNormalSlice()
   {
      printMethod(TEST_FUNC);

      VecRandom<CUT> random, reference;
      random.setSeed(6712983651284);
      reference.setSeed(6712983651284);

      const cudaReal unset = 1.0E+30;

      int sizes[2] = {4, 5};
      for (int s = 0; s < 2; ++s) {
         int n = sizes[s];
         BackendArray<cudaReal,CUT> parent(n+2);
	 VecOp::eqS(parent, unset);
         HostRecvArray<cudaReal,CUT> h_(n+2), r_(n);
	 h_ = parent;

         BackendArray<cudaReal,CUT> slice, separate(n);
         slice.associate(parent, 1, n);

         bool thrown = false;
         try {
            random.normal(slice, 0.5, 1.0);
            reference.normal(separate, 0.5, 1.0);
            h_ = parent;
            r_ = separate;
         } catch (Exception& e) {
            thrown = true;
         }
         TEST_ASSERT(!thrown);

         TEST_ASSERT(h_[0] == unset);
         TEST_ASSERT(h_[n+1] == unset);
         for (int i = 0; i < n; ++i) {
            TEST_ASSERT(h_[i+1] == r_[i]);
         }
         slice.dissociate();
      }
   }

};

TEST_BEGIN(CudaVecRandomTest)
TEST_ADD(CudaVecRandomTest, testConstructor)
TEST_ADD(CudaVecRandomTest, testUniformDouble)
TEST_ADD(CudaVecRandomTest, testUniformFloat)
TEST_ADD(CudaVecRandomTest, testUniformRangeDouble)
TEST_ADD(CudaVecRandomTest, testNormalDouble)
TEST_ADD(CudaVecRandomTest, testNormalFloat)
TEST_ADD(CudaVecRandomTest, testNormalOdd)
TEST_ADD(CudaVecRandomTest, testNormalSlice)
TEST_END(CudaVecRandomTest)

#endif
