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

// Forward declarations
namespace Pscf {
   template <typename Data, typename T> class HostSendArray;
   template <typename Data, typename T> class BackendArray;
}

namespace Pscf {

   using namespace Util;

   /**
   * Pseudo "device" array for use with C++ backend.
   *
   * Derived from FftwDRArray \<Data \>, and largely equivalent. 
   * The main difference from the base class is the definition of an 
   * assignment (operator = ) that assigns a HostSendArray \<Data,CTP\> 
   * to a BackendArray \<Data,CTP\>.  This operator is used as part of a 
   * communication pattern that uses a shallow copy to mimic the syntax 
   * of a host-to-device data copy, as discussed below.
   *
   * <b> Host-backend communication: </b>
   * 
   * The usage pattern for pseudo-transfer of data from an instance of 
   * HostSendArray \<Data,CPT\> to an instance of BackendArray \<Data,CPT\> 
   * is discussed in the documentation for the HostSendArray \<Data, CPT \> 
   * class template partial specialization.
   *
   * The usage pattern for pseudo-transfer of data from an instance of 
   * BackendArray \<Data,CPT\> to an instance of HostRecvArray \<Data,CPT\> 
   * is discussed in the documentation for the HostRecvArray \<Data,CPT\> 
   * class template partial specialization.
   *
   * Communication patterns for both C++ and CUDA backends and patterns
   * for backend-independent template code are discussed more broadly in
   * a related \ref developer_backend_comm_page "manual page". 
   *
   * \see \ref developer_backend_comm_page "manual page"
   * \see Pscf::HostSendArray<Data,CPT>
   * \see Pscf::HostRecvArray<Data,CPT>
   *
   * \ingroup Pscf_Backend_Cpp_Module
   */
   template <typename Data>
   class BackendArray<Data, CPT> : public FftwDRArray<Data>
   {

   public:

      using typename FftwDRArray<Data>::ValueType;

      /**
      * Backend identifier class typename alias.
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
      * Destructor (default).
      */
      ~BackendArray() override = default;

      /**
      * Copy assignment (default).
      */
      BackendArray<Data,CPT>& 
      operator = (BackendArray<Data,CPT> const&) = default;

      /**
      * Pseudo-assignment from a HostSendArray.
      *
      * This function performs checks that the LHS and RHS arrays are 
      * both allocated and associated with the same memory.  If this is 
      * true, it destroys the association.  Otherwise, an Exception is 
      * thrown. On successful exit, this backend array retains sole 
      * ownership of the underlying C array, and the host array "other" 
      * is unallocated.
      *
      * \see \ref developer_backend_comm_page "manual page"
      * \see HostSendArray<Data,CPT>
      *
      * \throw Exception if this is not allocated
      * \throw Exception if other array is not allocated
      * \throw Exception if this and other do not refer to the same memory
      *
      * \param other  array container on RHS of assigment
      */
      BackendArray<Data,CPT>& 
      operator = (HostSendArray<Data,CPT> & other);

      // Inherited public assignment operator (to prevent hiding)
      using FftwDRArray<Data>::operator =;

   };

   // Explicit instantiation declarations
   extern template class BackendArray<double,CPT>; 
   extern template class BackendArray<fftw_complex,CPT>; 

} // namespace Pscf

#include "HostSendArray.h"

namespace Pscf {

   // Member functions

   /*
   * Allocating constructor.
   */
   template <typename Data>
   BackendArray<Data,CPT>::BackendArray(int capacity)
    : FftwDRArray<Data>(capacity)
   {}

   /*
   * Check for an existing association, then destroy it.
   */
   template <typename Data>
   BackendArray<Data,CPT>& 
   BackendArray<Data,CPT>::operator = (HostSendArray<Data,CPT> & other)
   {
      // Precondition: check for an existing association
      UTIL_CHECK(Array<Data>::isAllocated());
      UTIL_CHECK(other.isAllocated());
      UTIL_CHECK(Array<Data>::capacity() == other.capacity());
      UTIL_CHECK(Array<Data>::cArray() == other.cArray());

      // Destroy the asociation
      other.dissociate();

      /*
      * Member function HostSendArray<Data,CPT>::dissociate is private,
      * but is made accessible by making this assignment operator a 
      * friend function of class HostSendArray<Data,CPT>.
      */

      return *this;
   }

}
#endif
