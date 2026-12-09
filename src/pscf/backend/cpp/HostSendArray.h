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

#include <pscf/backend/cpp/BackendArray.h>  // member functions
#include <util/global.h>                    // member functions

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
   * Typical usage is shown below for host-to-device transfer that sets
   * element values of a short-lived instance HostSendArray<Data,CPT>, 
   * named hArray, and transfers the data to a longer lived instance of
   * values instance of BackendArray<Data,CPT>, named bArray. The alias
   * "Data" denotes the type of each array element. Array bArray is
   * assumed to have been constructed and allocated on entry to this
   * snippet:
   * \code
   *    HostSendArray<Data,CPT> hArray;
   *    hArray.associate(bArray);
   *
   *    \\ ( Assign values to elements of hArray )
   *
   *    bArray = hArray
   * \endcode
   * Comments:
   *
   * The function hArray.associate(bArray) temporarily converts the host 
   * array "hArray" into a shallow copy of the associated backend array
   * "bArray", such that both arrays refer to a same block of memory that
   * was previously accessed only the bArray.  While this association 
   * exists, elements of the host array are aliases for corresponding
   * elements of the backend array. 
   *
   * The assignment operation "bArray = hArray" finalizes the transaction
   * by destroying the association between the two arrays, leaving the
   * backend array in sole ownership of the relevant memory block, while 
   * leaving the host array unallocated. This assignment operator is a 
   * member function of the BackendArray class template.
   *
   * Construction and creation of an association may be combined by 
   * calling an associating constructor that takes the backend array as 
   * an argument. This constructor simply calls the associate member
   * function internally.  This allows the more concise usage:
   * \code
   *    HostSendArray<Data,CPT> hArray(bArray);
   *
   *    \\ ( Assign values to elements of hArray )
   *
   *    bArray = hArray
   * \endcode
   * Use of this associating constructor is equivalent to default 
   * construction followed by invocation of the associate function.
   *
   * The association between a host and backend array only exists after
   * the association is created by invoking an associating constructor or
   * the associate function, and before the assignment operation. Elements
   * of the host array may accessed and assigned values only during this
   * lifetime. Creation of an association and destruction by the assignment
   * operator should almost always occur within the same function to avoid
   * possible creation of dangling references. 
   *
   * In the corresponding pattern for a CUDA backend, the assignment 
   * operator actually copies data from the CPU memory to GPU memory.
   * See the relevant \ref developer_backend_comm_page "manual page" 
   * for reference.
   *
   * \see \ref developer_backend_comm_page "manual page"
   * \see Pscf::BackendArray<Data, CPT>
   * \see Pscf::HostRecvArray<Data, CPT>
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
      * the new object with backend array "other", thus temporarily making 
      * this host array a shallow copy of the backend array.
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
      * destroyed, and then a new assocation is created with the backend
      * array that is passed as an argument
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
      * Destroy association with a backend array, if any.
      *
      * If no association exists, this function does nothing and returns.
      * Upon successful return, isAllocated() will return false.
      *
      * This function is indirectly called by the assignment operator that
      * assigns HostSendArray to a BackendArray, thus deleting the 
      * association.
      */
      void dissociate();

   //friend:

      friend BackendArray<Data,CPT>&
      BackendArray<Data,CPT>::operator = (HostSendArray<Data,CPT>&);

   };

   // Explicit instantiation declarations
   extern template class HostSendArray<double,CPT>;
   extern template class HostSendArray<fftw_complex,CPT>;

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
   * Destroy any existing association with a backend array.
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
