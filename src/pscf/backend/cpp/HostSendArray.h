#ifndef PSCF_HOST_SEND_ARRAY_CP_H
#define PSCF_HOST_SEND_ARRAY_CP_H

/*
* Util Package - C++ Utilities for Scientific Computation
*
* Copyright 2010 - 2017, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <util/containers/Array.h>          // base class template
#include <util/misc/CountedReference.h>     // member
#include <pscf/backend/cpp/CPT.h>           // template argument
#include <pscf/backend/cpp/BackendArray.h>  // friend

// Forward declaration
namespace Pscf {
   //template <typename Data, typename T> class BackendArray;
}

namespace Pscf {

   using namespace Util;

   // Declare primary template
   template <typename Data, typename T> class HostSendArray;

   /**
   * Psuedo-"host" array used for host-to-device data transfer.
   *
   * This class template should be used in device-independent template
   * code in contexts in which the specialization for the CUDA backend
   * (T=Pscf:CUT) would copy an array from the CPU host to the GPU device.  
   * This specialization for the C++ backend (T=Pscf::CPT) instead creates
   * a temporary shallow copy of the associated backend array to mimic the
   * syntax of a copy operation without the cost of an actual deep copy.
   *
   * <b> Usage </b>: 
   *
   * Typical usage is shown below for host-to-device transfer to a long
   * lived instance of BackendArray<Data,CPT> named dArray from a shorter
   * lived instance of HostSendArray<Data,CPT> named hArray, where Data
   * denotes the type of each array element:
   * \code
   *    HostSendArray<Data,CPT> hArray;
   *    hArray.associate(dArray);
   *
   *    \\ ( Set all element values for hArray )
   *
   *    dArray = hArray
   * \endcode
   *
   * The "associate" member function makes the HostSendArray a shallow 
   * copy of a C array that is owned by an associated backend array.  
   * After an association is created, elements of this host array can be 
   * modified in order to modify the data owned by the backend array. 
   *
   * Assignment to a BackendArray from a HostSendArray finalizes this
   * transaction by destroying the association between the two arrays. 
   * The host array may only be used to modify the backend array after
   * the associate function and before the assignment operation. 
   *
   * The lifetime of an association with a backend array should never be
   * allowed to extend beyond the function in which the association is
   * created. This is necessary to guarantee that no such association
   * remains when the backend array is deallocated or destroyed. Any
   * remaining association will be released by the host array destructor.
   *
   * A reference counting system is used to detect and report premature
   * de-allocation of a backend array when it is still referred to by one
   * or more other containers, which would create dangling references.
   *
   * \ingroup Pscf_Backend_Cpp_Module
   */
   template <typename Data>
   class HostSendArray<Data, CPT> final : public Array<Data> 
   {

   public:

      /**
      * Backend identifier class typename alias.
      */
      using BackendIdClass = CPT;

      /**
      * Default constructor.
      */
      HostSendArray() = default;

      /**
      * Associating constructor.
      *
      * This constructor is equivalent to default construction followed
      * by invocation of the associate member function.  It associates 
      * the new object with a backend array, thus constructing a shallow
      * copy that points to the same memory. 
      *
      * \throw Exception if source array is not allocated on entry
      *
      * \param other  backend array that owns the data
      */
      HostSendArray(BackendArray<Data,CPT> & other);

      // Copy construction (delete).
      HostSendArray(HostSendArray<Data,CPT> const &) = delete;

      /**
      * Destructor.
      */
      ~HostSendArray();

      // Assignment (delete).
      HostSendArray<Data,CPT>& 
      operator = (HostSendArray<Data,CPT> const&) = delete;

      /**
      * Associate this object with a backend array.
      *
      * Associates this object with a backend array, thus creating a
      * shallow copy that points to the same memory. After successful
      * return, isAllocated() will return true.
      *
      * If an association already exists on entry, the old association is
      * destroyed, and then a new assocation is created with the array 
      * that is passed as an argument
      *
      * \throw Exception if source array is not allocated on entry
      *
      * \param other  backend array that owns the data
      */
      void associate(BackendArray<Data,CPT> & other);

   private:

      /// Reference to a backend array that is referenced by this array.
      CountedReference ref_;

      // Hide inherited protected members by making them private.
      using Array<Data>::data_;
      using Array<Data>::capacity_;

      /**
      * Release association with a backend array, if any.
      *
      * If no association exists, this function does nothing and returns.
      * Upon successful return, isAllocated() will return false.
      *
      * This function is called by the assignment operator that assigns 
      * a HostSendArray to a BackendArray, which is a friend function.
      */
      void dissociate();

   //friend:

      friend BackendArray<Data,CPT>&
      BackendArray<Data,CPT>::operator = (HostSendArray<Data,CPT>&);

   };

   // Explicit instantiation declarations
   extern template class HostSendArray<double,CPT>;
   extern template class HostSendArray<fftw_complex,CPT>;

} // namespace Pscf

#include <pscf/backend/cpp/BackendArray.h>
#include <util/global.h>

namespace Pscf {

   // Member functions

   /*
   * Associating constructor
   */
   template <typename Data>
   HostSendArray<Data,CPT>::HostSendArray(BackendArray<Data,CPT>& source)
   {  associate(source); }

   /*
   * Destructor.
   */
   template <typename Data>
   HostSendArray<Data,CPT>::~HostSendArray()
   {
      if (ref_.isAssociated()) {
         ref_.dissociate(); // decrements counter of source array
      }
   }

   /*
   * Associate this object with a backend array.
   */
   template <typename Data>
   void
   HostSendArray<Data,CPT>::associate(BackendArray<Data,CPT> & source)
   {
      UTIL_CHECK(source.isAllocated());
      
      // Release any existing association
      dissociate();

      // Copy data pointer and size
      data_ = source.cArray();
      capacity_ = source.capacity();

      // Associate ReferenceCounter of the source array with this
      ref_.associate(source);

      // On exit, the ReferenceCounter sub-object of the data source is
      // incremented and the ref_ CountedReference member variable of
      // this object holds a pointer to that ReferenceCounter.
   }

   /*
   * Release any pre-existing association with a backend array.
   */
   template <typename Data>
   void HostSendArray<Data,CPT>::dissociate()
   {
      if (ref_.isAssociated()) {
         data_ = nullptr;
         capacity_ = 0;
         ref_.dissociate(); // decrements reference counter of source array
      }
   }

}
#endif
