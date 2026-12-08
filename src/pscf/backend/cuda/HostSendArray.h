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
   * This class template should be used in device-independent template
   * code in which an array is copied from host to device.  The
   * BackendArray<Data,CPT> template defines an assignment operator
   * that assigns from a host array to a backend array. 
   *
   * The "associate" member function allocates the array if not allocated
   * previously, or does nothing if the array is already allocated with
   * the correct capacity.
   *
   * The assignment (=) operator that copies a host array (RHS) to a
   * backend array (LHS) performs a deep copy from host to device memory.
   * This function is a member function of the backend array, defined by
   * the BackendArray<Data,CUT> class template. 
   *
   * <b> Usage </b>: 
   *
   * Typical usage for backend-independent template code is shown 
   * below for host-to-device transfer to a long lived instance of 
   * BackendArray<Data,CPT> named dArray from a shorter lived instance of 
   * HostSendArray<Data,CPT> named hArray. Here, the alias Data denotes the 
   * type of each array element.
   *
   * \code
   *    HostSendArray<Data,CPT> hArray;
   *    hArray.associate(dArray);
   *
   *    \\ ( Initialize data in hArray )
   *
   *    dArray = hArray
   *    hArray.dissociate();
   * \endcode
   *
   * Comments:
   *
   *   - In this specialization for a CUDA backend (T=CUT), the associate
   *     function allocates the host array, if not allocated previously,
   *     or does nothing if it is already allocated with the same 
   *     capacity as the backend array. In the specialization for a C++
   *     backend (T=CPT), the associate function creates an association 
   *     that make the host array refer to memory owned by the device 
   *     array.
   *     
   *   - In this specialization for a CUDA backend (T=CUT), the 
   *     assignment (=) operator that assigns a RHS HostSendArray<Data,CPT> 
   *     to a LHS BackendArray<Data,CPT> template copies all elements of
   *     an array from CPU host memory to GPU device memory. In the 
   *     corresponding specialization for a C++ backend (T=CPT), the
   *     assignment operator does nothing. 
   * 
   *   - In this specialization for a CUDA backend (T=CUT), the dissociate
   *     function does nothing. In the corresponding specialization for a
   *     C++ backend (T=CPT), this function destroys the association 
   *     between  the host and backend arrays, by nullifying a pointer 
   *     held by the host array. 
   *
   *   - The host array may never be used to modify data after the 
   *     assignment operator and before the dissociate function is
   *     invoked. Doing so would modify data owned by the backend array
   *     in CPU code (T=CPT) but would have no effect on data owned by
   *     the backend array in GPU code (T=CUT), causing inconsistent
   *     behavior. To enforce this, it is good practice to invoke the 
   *     dissociate member function immediately after host-to-device 
   *     assignment, as shown above.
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
      * \param capacity  number of elements to allocate
      */
      HostSendArray(int capacity);

      // Copy constructor (deleted)
      HostSendArray(HostSendArray<Data,CUT> const & other) = delete;

      // Destructor (default).
      ~HostSendArray() = default;

      // Assignment (deleted).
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

      /**
      * Release host array for re-use.
      *
      * CUDA specialization (T=CUT) does nothing. The CPU specialization
      * (T=CPT) deletes an association between the host array and a
      * backend array. 
      */
      void dissociate()
      {}

      // Inherited public member functions (selected)
      using Array<Data>::operator [];
      using Array<Data>::cArray;
      using Array<Data>::isAllocated;
      using Array<Data>::capacity;
      using DArray<Data>::allocate;
      using DArray<Data>::deallocate;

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
