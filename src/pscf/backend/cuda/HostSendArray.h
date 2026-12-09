#ifndef PSCF_HOST_SEND_ARRAY_CU_H
#define PSCF_HOST_SEND_ARRAY_CU_H

/*
* PSCF - Polymer Self-Consistent Field 
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <util/containers/DArray.h>   // base class template
#include <pscf/backend/cuda/CUT.h>    // template argument

namespace Pscf {

   // Forward declarations
   template <typename Data, typename T> class HostSendArray;
   template <typename Data, typename T> class BackendArray;

   using namespace Util;

   /**
   * Template for dynamic array stored in host CPU memory.
   *
   * This class template should be used to copy data from the CPU host 
   * to the GPU device.  The BackendArray<Data,CPT> template defines an 
   * assignment operator that assigns from a host array to a backend 
   * array, which performs this copy
   *
   * The "associate" member function allocates the array if not allocated
   * previously, or does nothing if the array is already allocated with
   * the correct capacity.
   *
   * <b> Usage </b>: 
   *
   * Typical usage for backend-independent template code is shown 
   * below for host-to-device transfer to a long lived instance of 
   * BackendArray<Data,CPT> named dArray from a shorter lived instance 
   * of HostSendArray<Data,CPT> named hArray. Here, the alias Data 
   * denotes the type of each array element.
   *
   * \code
   *    HostSendArray<Data,CPT> hArray;
   *    hArray.associate(dArray);
   *
   *    \\ ( Set values for all elements of hArray )
   *
   *    dArray = hArray
   * \endcode
   *
   * Comments:
   *
   *   - The associate function allocates the host array, if not 
   *     allocated previously, or does nothing if it is already allocated 
   *     with the same capacity as the backend array. 
   *     
   *   - The assignment (=) operator that assigns a RHS HostSendArray
   *     to a LHS BackendArray copies all elements from CPU to GPU memory.
   *     assignment operator does nothing. This is a member of the
   *     BackendArray class template.
   * 
   *   - In backend independent code, elements of the host array may only
   *     be accessed between the associate function and the assignment
   *     operator. This is to accomodate the behavior of the CPU
   *     specialization (T=CPT), for which the associate function creates
   *     a shallow copy and the assignment operator destroys it.
   *
   * \see Pscf::HostSendArray<Data,CPT>
   * \ingroup Pscf_Backend_Cuda_Module
   */
   template <typename Data>
   class HostSendArray<Data,CUT> : public DArray<Data>
   {

   public:

      /**
      * Data type of each element.
      */
      using ValueType = Data;

      /**
      * Backend identifier class type.
      */
      using BackendIdClass = CUT;

      // Public member functions

      // Default constructor (default)
      HostSendArray() = default;

      /**
      * Allocating constructor.
      *
      * This constructor allocates memory for the specified number of
      * elements. It is equivalent to default construction followed by
      * invocation of the inherited DArray::allocate member function.
      *
      * The allocating constructor or the allocate member function may
      * be used in code that is only intended for use with a CUDA backend
      * (T=CUT), but should not be used in backend-independent template
      * code, because these functions do not exist in the specialization
      * for a C++ backend (T=CPT).
      *
      * \param capacity  number of elements to allocate
      */
      HostSendArray(int capacity);

      /**
      * Associating constructor
      *
      * This constructor is equivalent to default construction followed by
      * invocation of the associate member function. It allocates memory 
      * for the host array with same capacity as the backend array. Either
      * the allocating constructor or default construction followed by the
      * associate member function may be used in backend-indepdendent
      * template code.
      *
      * \throw Exception if backendArray is not allocated on entry
      *
      * \param backendArray  backend array (must be allocated on entry)
      */
      HostSendArray(BackendArray<Data,CUT>& backendArray);

      // Copy constructor (deleted)
      HostSendArray(HostSendArray<Data,CUT> const & other) = delete;

      // Destructor (default).
      ~HostSendArray() = default;

      // Copy assignment (deleted).
      HostSendArray<Data,CUT>& 
      operator = (HostSendArray<Data,CUT> const & other) = delete;

      /**
      * Allocate if not allocated previously. 
      *
      * GPU specialization allocates host array with same dimensions as
      * the backend array, unless this is already the case.
      *
      * \throw Exception if backendArray is not allocated on entry
      * \throw Exception if arrays are allocated with mismatched capacities
      *
      * \param backendArray  backend array (must be allocated on entry)
      */
      void associate(BackendArray<Data,CUT>& backendArray);

      #if 0
      /**
      * Release host array for re-use.
      *
      * CUDA specialization (T=CUT) does nothing. The CPU specialization
      * (T=CPT) deletes an association between the host array and a
      * backend array. 
      */
      void dissociate()
      {}
      #endif

      // Inherited public member functions (selected)
      using DArray<Data>::allocate;
      using DArray<Data>::deallocate;
      using Array<Data>::operator [];
      using Array<Data>::cArray;
      using Array<Data>::isAllocated;
      using Array<Data>::capacity;

   };

   // Explicit instantiation declarations
   extern template class HostSendArray<cudaReal,CUT>;
   extern template class HostSendArray<cudaComplex,CUT>;

} // namespace Pscf

#include <pscf/backend/cuda/BackendArray.h>
#include <util/global.h>

namespace Pscf {

   /*
   * Allocating constructor.
   */
   template <typename Data>
   HostSendArray<Data,CUT>::HostSendArray(int capacity)
    : DArray<Data>(capacity) 
   {}

   /*
   * Associating constructor (default construction + associate).
   */
   template <typename Data>
   HostSendArray<Data,CUT>::HostSendArray(
                                BackendArray<Data,CUT>& backendArray)
   {  associate(backendArray); }

   /*
   * Allocate with capacity of BackendArray, if not already allocated.
   */
   template <typename Data>
   void HostSendArray<Data,CUT>::associate(
                                 BackendArray<Data,CUT>& backendArray)
   {
      UTIL_CHECK(backendArray.isAllocated());
      const int n = backendArray.capacity();
      if (!isAllocated()) {
         allocate(backendArray.capacity());
      }
      UTIL_CHECK(isAllocated());
      UTIL_CHECK(capacity() == n);
      // If backendArray is not allocated, throw Exception.
      // If this was allocated with capacity() != n, throw Exception.
      // If this was allocated with capacity() == n, do nothing.
   }

}
#endif
