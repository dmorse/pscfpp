#ifndef PSCF_BACKEND_ARRAY_CP_H
#define PSCF_BACKEND_ARRAY_CP_H

/*
* Util Package - C++ Utilities for Scientific Computation
*
* Copyright 2010 - 2017, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "FftwDRArray.h"         // base class
#include "CPT.h"                 // template argument

// Forward declaration
namespace Pscf {
   template <typename Data, typename T> class HostSendArray;
}

namespace Pscf {

   using namespace Util;

   // Declare primary template
   template <typename Data, typename T> class BackendArray;

   /**
   * Pseudo "device" array for use with C++ backend.
   *
   * Derived from FftwDRArray, and largely equivalent. 
   * 
   * The main difference from the base class is the addition of assignment 
   * (operator = ) from a HostSendArray<Data,CTP> to a BackendArray<Data,CTP>.
   * This operator checks for the existence of an association between the
   * backend array (LHS) and host array (RHS) in which both point to the
   * same memory, throws an Exception if such an association does not
   * already exist, and if it does, releases the association.
   *
   * Host to device data transfer:
   * 
   * Usage for transfer of data from an instance of HostSendArray<Data,CPT>
   * to an instance of BackendArray<Data,CPT> is discussed in the class
   * documentation for the HostSendArray class template. The most explicit
   * version of this pattern involves the following steps:
   *
   *    - Construct and allocate a backend array (denoted by dArray)
   *
   *    - Default construct a host array (denoted by hArray)
   * 
   *    - Create an association: hArray.associate(dArray)
   *
   *    - Initialize elements of hArray
   *
   *    - Assign from host to device: dArray = hArray;
   *
   *    - Deallocate or destroy the backend array dArray
   *
   * Comments:
   *
   *    - The operator v = u finalizes the transaction by destroying the
   *      association, leaving the host array un-allocated.  In analogous 
   *      GPU code, the assignment operator would instead actually transfer 
   *      data from CPU to GPU memory. 
   *
   *    - The host array may never be used to modify data after the 
   *      assignment operator is used, because the assignment operator
   *      destroys the association.
   *
   * \ingroup Pscf_Backend_Cpp_Module
   */
   template <typename Data>
   class BackendArray<Data, CPT> : public FftwDRArray<Data>
   {

   public:

      using typename FftwDRArray<Data>::ValueType;

      /**
      * Backend identifier class typename aliase.
      */
      using BackendIdClass = CPT;

      /**
      * Default constructor.
      */
      BackendArray() = default;

      /**
      * Allocating constructor.
      *
      * \param capacity number of elements to allocate
      */
      BackendArray(int capacity);

      /**
      * Copy constructor.
      *
      * This performs a deep copy.
      */
      BackendArray(BackendArray<Data,CPT> const & other) = default;

      /**
      * Destructor.
      */
      ~BackendArray() override = default;

      /**
      * Copy assignment.
      */
      BackendArray<Data,CPT>& 
      operator = (BackendArray<Data,CPT> const&) = default;

      /**
      * Pseudo-assignment from a HostSendArray.
      *
      * This function performs checks that the LHS array and RHS host are 
      * both allocated and point to the same memory.  If this is true, it 
      * destroys the association by calling the dissociate member function 
      * of the host array. Otherwise, an Exception is thrown.
      *
      * Rationale: Since the host send array acts as a shallow copy of this 
      * backend array, an association must be created first, then elements 
      * values must be set on the host, and then this operator is called to
      * finalizes the transaction by deleting the association.
      *
      * \throw Exception if this is not allocated
      * \throw Exception if other array is not allocated
      * \throw Exception if this and other do not refer to the same memory
      *
      * \param other  array container on RHS of assigment (input)
      */
      BackendArray<Data,CPT>& 
      operator = (HostSendArray<Data,CPT> & other);

      // Inherited public function (to prevent hiding)
      using FftwDRArray<Data>::operator =;

   };

   // Explicit instantiation declarations
   extern template class BackendArray<double,CPT>; 
   extern template class BackendArray<fftw_complex,CPT>; 

} // namespace Pscf

#include "HostSendArray.h"
namespace Pscf {

   /*
   * Allocating constructor.
   */
   template <typename Data>
   BackendArray<Data,CPT>::BackendArray(int capacity)
    : FftwDRArray<Data>(capacity)
   {}

   /*
   * Check for a association with other, then delete the association.
   */
   template <typename Data>
   BackendArray<Data,CPT>& 
   BackendArray<Data,CPT>::operator = (HostSendArray<Data,CPT> & other)
   {
      // Check for existing association
      UTIL_CHECK(Array<Data>::isAllocated());
      UTIL_CHECK(other.isAllocated());
      UTIL_CHECK(Array<Data>::capacity() == other.capacity());
      UTIL_CHECK(Array<Data>::cArray() == other.cArray());

      // Finalize transaction and free the host array
      other.dissociate();
      return *this;
   }

}
#endif
