#ifndef PSCF_CPP_R_FIELD_TEST_H
#define PSCF_CPP_R_FIELD_TEST_H

#include <test/UnitTest.h>
#include <test/UnitTestRunner.h>

#include <pscf/field/cpp/RField.h>

#include <pscf/backend/cpp/HostRecvArray.h>
#include <pscf/backend/cpp/HostSendArray.h>

#include <util/archives/MemoryOArchive.h>
#include <util/archives/MemoryIArchive.h>
#include <util/archives/MemoryCounter.h>
#include <util/archives/BinaryFileOArchive.h>
#include <util/archives/BinaryFileIArchive.h>

using namespace Util;
using namespace Pscf;

class CppRFieldTest : public UnitTest 
{

private:

   typedef double Data;

public:

   void setUp() {}

   void tearDown() {}

   void testConstructor();
   void testAllocate3();
   void testSubscript();
   void testCopyConstructor();
   void testAssignment();
   void testHostSendArray();
   void testHostRecvArray();
   void testSerialize1Memory();
   void testSerialize2Memory();
   void testSerialize1File();
   void testSerialize2File();

};


void CppRFieldTest::testConstructor()
{

   printMethod(TEST_FUNC);
   {
      RField<3,CPT> v;
      TEST_ASSERT(v.capacity() == 0 );
      TEST_ASSERT(!v.isAllocated() );
   }
} 

void CppRFieldTest::testAllocate3()
{
   printMethod(TEST_FUNC);
   {
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      RField<3,CPT> v;
      v.allocate(d);
      int capacity = v.capacity();
      TEST_ASSERT(v.isAllocated());
      TEST_ASSERT(capacity == 24);
      TEST_ASSERT(v.meshDimensions() == d);
   }
}

void CppRFieldTest::testSubscript()
{
   printMethod(TEST_FUNC);
   {
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      RField<3,CPT> v;
      v.allocate(d);
      int capacity = v.capacity();
      TEST_ASSERT(v.isAllocated());
      TEST_ASSERT(capacity == 24);
      TEST_ASSERT(v.meshDimensions() == d);

      for (int i=0; i < capacity; i++ ) {
         v[i] = (i+1)*10.0 ;
      }
   
      TEST_ASSERT(v[0] == 10.0);
      TEST_ASSERT(v[2] == 30.0);
   }
}
 
void CppRFieldTest::testCopyConstructor()
{
   printMethod(TEST_FUNC);

   {
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      RField<3,CPT> v;
      v.allocate(d);
      int capacity = v.capacity();
      TEST_ASSERT(v.isAllocated());
      TEST_ASSERT(capacity == 24);
      TEST_ASSERT(v.meshDimensions() == d);
   
      for (int i=0; i < capacity; i++ ) {
         v[i] = (i+1)*10.0;
      }
   
      RField<3,CPT> u(v);
      TEST_ASSERT(u.capacity() == capacity);
      TEST_ASSERT(u.isAllocated() );
   
      TEST_ASSERT(v[0] == 10.0);
      TEST_ASSERT(v[2] == 30.0);
      TEST_ASSERT(u[0] == 10.0);
      TEST_ASSERT(u[2] == 30.0);
   }
} 

void CppRFieldTest::testAssignment()
{
   printMethod(TEST_FUNC);
   {
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      RField<3,CPT> v;
      v.allocate(d);
      int capacity = v.capacity();
      TEST_ASSERT(v.isAllocated());
      TEST_ASSERT(capacity == 24);
      TEST_ASSERT(v.meshDimensions() == d);
   
      RField<3,CPT> u;
      u.allocate(d);
      TEST_ASSERT(u.isAllocated() );
      TEST_ASSERT(u.capacity() == capacity);
   
      for (int i=0; i < capacity; i++ ) {
         v[i] = (i+1)*10.0;
      }
   
      u  = v;
   
      TEST_ASSERT(u.capacity() == capacity );
      TEST_ASSERT(u.isAllocated() );
      TEST_ASSERT(v[0] == 10.0);
      TEST_ASSERT(v[2] == 30.0);
      TEST_ASSERT(u[0] == 10.0);
      TEST_ASSERT(u[2] == 30.0);
   }
} 

void CppRFieldTest::testHostSendArray()
{
   printMethod(TEST_FUNC);
   {
      // Create vector of mesh dimensions
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      // Construct and allocate w
      RField<3,CPT> w;
      w.allocate(d);
      int capacity = w.capacity();
      TEST_ASSERT(capacity == 24);

      // Associate and initialize u
      HostSendArray<double,CPT> u;
      u.associate(w);
      for (int i=0; i < capacity; i++ ) {
         u[i] = double( (i+1)*10.0 );
      }
      w = u;
      TEST_ASSERT(w.isAllocated() );
      TEST_ASSERT(w.capacity() == capacity);
      TEST_ASSERT(!u.isAllocated());

      // Test element values
      TEST_ASSERT(eq(w[0], 10.0));
      TEST_ASSERT(eq(w[2], 30.0));
      for (int i=0; i < capacity; i++ ) {
         TEST_ASSERT(eq(w[i], (i+1)*10.0));
      }

   }
}

void CppRFieldTest::testHostRecvArray()
{
   printMethod(TEST_FUNC);
   {
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      // Allocate and initialize w
      RField<3,CPT> w;
      w.allocate(d);
      int capacity = w.capacity();
      for (int i=0; i < capacity; i++ ) {
         w[i] = (i+1)*10.0;
      }

      // Create const reference v
      RField<3,CPT> const & v = w;
      TEST_ASSERT(v.isAllocated());
      TEST_ASSERT(capacity == 24);
      TEST_ASSERT(v.meshDimensions() == d);
      TEST_ASSERT(v[0] == 10.0);
      TEST_ASSERT(v[2] == 30.0);
  
      // Test copy construction of u from const reference v
      HostRecvArray<double,CPT> u(v);
      TEST_ASSERT(u.isAllocated() );
      TEST_ASSERT(u.capacity() == capacity);
      TEST_ASSERT(u[0] == 10.0);
      TEST_ASSERT(u[2] == 30.0);
      TEST_ASSERT(v[0] == 10.0);
      TEST_ASSERT(v[2] == 30.0);

      // Dissociate from v
      u.dissociate();
      TEST_ASSERT(!u.isAllocated() );
      TEST_ASSERT(u.capacity() == 0);

      // Test assignment from v
      u = v;
      TEST_ASSERT(u.isAllocated() );
      TEST_ASSERT(u.capacity() == capacity);
      TEST_ASSERT(u[0] == 10.0);
      TEST_ASSERT(u[2] == 30.0);
      TEST_ASSERT(v[0] == 10.0);
   
   }
} 

void CppRFieldTest::testSerialize1Memory()
{
   printMethod(TEST_FUNC);
   {
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      RField<3,CPT> v;
      v.allocate(d);
      int capacity = v.capacity();
      TEST_ASSERT(v.isAllocated());
      TEST_ASSERT(capacity == 24);
      TEST_ASSERT(v.meshDimensions() == d);
   
      for (int i=0; i < capacity; i++ ) {
         v[i] = (i+1)*10.0;
      }
      int size = memorySize(v);
     
      int i1 = 13;
      int i2;
   
      MemoryOArchive oArchive;
      oArchive.allocate(size + 12);
   
      oArchive << v;
      TEST_ASSERT(oArchive.cursor() == oArchive.begin() + size);
      oArchive << i1;
   
      // Show that v is unchanged by packing
      TEST_ASSERT(v[1]==20.0);
      TEST_ASSERT(v.capacity() == capacity);
   
      RField<3,CPT> u;
      u.allocate(d);
   
      MemoryIArchive iArchive;
      iArchive = oArchive;
      TEST_ASSERT(iArchive.begin()  == oArchive.begin());
      TEST_ASSERT(iArchive.cursor() == iArchive.begin());
   
      // Load into u and i2
      iArchive >> u;
      TEST_ASSERT(iArchive.begin() == oArchive.begin());
      TEST_ASSERT(iArchive.end() == oArchive.cursor());
      TEST_ASSERT(iArchive.cursor() == iArchive.begin() + size);
   
      iArchive >> i2;
      TEST_ASSERT(iArchive.cursor() == iArchive.end());
      TEST_ASSERT(iArchive.begin() == oArchive.begin());
      TEST_ASSERT(iArchive.end() == oArchive.cursor());
   
      TEST_ASSERT(u[1] == 20.0);
      TEST_ASSERT(i2 == 13);
      TEST_ASSERT(u.capacity() == capacity);
   
      // Release
      iArchive.release();
      TEST_ASSERT(!iArchive.isAllocated());
      TEST_ASSERT(iArchive.begin() == 0);
      TEST_ASSERT(iArchive.cursor() == 0);
      TEST_ASSERT(iArchive.end() == 0);
      TEST_ASSERT(oArchive.cursor() == oArchive.begin() + size + sizeof(int));
   
      // Clear values of u and i2
      for (int i=0; i < capacity; i++ ) {
         u[i] = 0.0;
      }
      i2 = 0;
   
      // Reload into u and i2
      iArchive = oArchive;
      iArchive >> u;
      TEST_ASSERT(iArchive.begin() == oArchive.begin());
      TEST_ASSERT(iArchive.end() == oArchive.cursor());
      TEST_ASSERT(iArchive.cursor() == iArchive.begin() + size);
   
      iArchive >> i2;
      TEST_ASSERT(iArchive.cursor() == iArchive.end());
      TEST_ASSERT(iArchive.begin() == oArchive.begin());
      TEST_ASSERT(iArchive.end() == oArchive.cursor());
   
      TEST_ASSERT(u[1] == 20.0);
      TEST_ASSERT(i2 == 13);
      TEST_ASSERT(u.capacity() == capacity);
   }

}

void CppRFieldTest::testSerialize2Memory()
{
   printMethod(TEST_FUNC);
   {
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      RField<3,CPT> v;
      v.allocate(d);
      int capacity = v.capacity();
      TEST_ASSERT(v.isAllocated());
      TEST_ASSERT(capacity == 24);
      TEST_ASSERT(v.meshDimensions() == d);
   
      for (int i=0; i < capacity; i++ ) {
         v[i] = (i+1)*10.0;
      }
      int size = memorySize(v);
     
      MemoryOArchive oArchive;
      oArchive.allocate(size);
   
      oArchive << v;
      TEST_ASSERT(oArchive.cursor() == oArchive.begin() + size);
   
      // Show that v is unchanged by packing
      TEST_ASSERT(v[1] == 20.0);
      TEST_ASSERT(v.capacity() == capacity);
   
      RField<3,CPT> u;
   
      // Note: We do not allocate RField u in this test.
      // This is the main difference from testSerialize1Memory()
   
      MemoryIArchive iArchive;
   
      iArchive = oArchive;
   
      TEST_ASSERT(iArchive.begin()  == oArchive.begin());
      TEST_ASSERT(iArchive.cursor() == iArchive.begin());
   
      iArchive >> u;
   
      TEST_ASSERT(iArchive.cursor() == iArchive.begin() + size);
      TEST_ASSERT(u[1] == 20.0);
      TEST_ASSERT(u.capacity() == capacity);
   }
}

void CppRFieldTest::testSerialize1File()
{
   printMethod(TEST_FUNC);
   {
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      RField<3,CPT> v;
      v.allocate(d);
      int capacity = v.capacity();
      TEST_ASSERT(v.isAllocated());
      TEST_ASSERT(capacity == 24);
      TEST_ASSERT(v.meshDimensions() == d);
   
      for (int i=0; i < capacity; i++ ) {
         v[i] = (i+1)*10.0;
      }
     
      int i1 = 13;
      int i2;

      BinaryFileOArchive oArchive;
      openOutputFile("out/binary", oArchive.file());
      oArchive << v;
      oArchive << i1;
      oArchive.file().close();
   
      // Show that v is unchanged by packing
      TEST_ASSERT(v[1]==20.0);
      TEST_ASSERT(v.capacity() == capacity);
   
      RField<3,CPT> u;
      u.allocate(d);
   
      BinaryFileIArchive iArchive;
      openInputFile("out/binary", iArchive.file());
      iArchive >> u;
      iArchive >> i2;
      iArchive.file().close();
   
      TEST_ASSERT(u[1] == 20.0);
      TEST_ASSERT(i2 == 13);
      TEST_ASSERT(u.capacity() == capacity);
   
      // Clear values of u and i2
      for (int i=0; i < capacity; i++ ) {
         u[i] = 0.0;
      }
      i2 = 0;
   
      // Reload into u and i2
      openInputFile("out/binary", iArchive.file());
      iArchive >> u;
      iArchive >> i2;
   
      TEST_ASSERT(u[1] == 20.0);
      TEST_ASSERT(i2 == 13);
      TEST_ASSERT(u.capacity() == capacity);
   }
}

void CppRFieldTest::testSerialize2File()
{
   printMethod(TEST_FUNC);
   {
      IntVec<3> d;
      d[0] = 2;
      d[1] = 3;
      d[2] = 4;

      RField<3,CPT> v;
      v.allocate(d);
      int capacity = v.capacity();
      TEST_ASSERT(v.isAllocated());
      TEST_ASSERT(capacity == 24);
      TEST_ASSERT(v.meshDimensions() == d);
   
      for (int i=0; i < capacity; i++ ) {
         v[i] = (i+1)*10.0;
      }
     
      int i1 = 13;
      int i2;
  
      BinaryFileOArchive oArchive;
      openOutputFile("out/binary", oArchive.file());
      oArchive << v;
      oArchive << i1;
      oArchive.file().close();
   
      // Show that v is unchanged by packing
      TEST_ASSERT(v[1] == 20.0);
      TEST_ASSERT(v.capacity() == capacity);
   
      RField<3,CPT> u;
   
      // u.allocate(d); -> 
      // Note: We do not allocate first. This is the difference 
      // from the previous test
   
      BinaryFileIArchive iArchive;
      openInputFile("out/binary", iArchive.file());
      iArchive >> u;
      iArchive >> i2;
      iArchive.file().close();
   
      TEST_ASSERT(eq(u[1], 20.0));
      TEST_ASSERT(i2 == 13);
      TEST_ASSERT(u.capacity() == capacity);
   
      // Clear values of u and i2
      for (int i=0; i < capacity; i++ ) {
         u[i] = 0.0;
      }
      i2 = 0;
   
      // Reload into u and i2
      openInputFile("out/binary", iArchive.file());
      iArchive >> u;
      iArchive >> i2;
   
      TEST_ASSERT(eq(u[1], 20.0));
      TEST_ASSERT(i2 == 13);
      TEST_ASSERT(u.capacity() == capacity);
   }
}

TEST_BEGIN(CppRFieldTest)
TEST_ADD(CppRFieldTest, testConstructor)
TEST_ADD(CppRFieldTest, testAllocate3)
TEST_ADD(CppRFieldTest, testSubscript)
TEST_ADD(CppRFieldTest, testCopyConstructor)
TEST_ADD(CppRFieldTest, testAssignment)
TEST_ADD(CppRFieldTest, testHostSendArray)
TEST_ADD(CppRFieldTest, testHostRecvArray)
TEST_ADD(CppRFieldTest, testSerialize1Memory)
TEST_ADD(CppRFieldTest, testSerialize2Memory)
TEST_ADD(CppRFieldTest, testSerialize1File)
TEST_ADD(CppRFieldTest, testSerialize2File)
TEST_END(CppRFieldTest)

#endif
