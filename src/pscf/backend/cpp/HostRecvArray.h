#ifndef PSCF_HOST_RECV_ARRAY_CP_H
#define PSCF_HOST_RECV_ARRAY_CP_H

/*
* Util Package - C++ Utilities for Scientific Computation
*
* Copyright 2010 - 2017, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <util/containers/ConstArray.h>  // base class
#include <util/misc/CountedReference.h>  // member
#include <pscf/backend/cpp/CPT.h>        // template argument

// Forward declarations
namespace Pscf {
   template <typename Data, typename T> class BackendArray;
   template <typename Data, typename T> class HostRecvArray;
}

namespace Pscf {

   using namespace Util;

   /**
   * Array for pseudo device-to-host array transfer with C++ backend.
   *
   * This class template should be used in device-independent template
   * code in contexts in which the specialization for the CUDA backend
   * (T=Pscf:CUT) would copy an array from the GPU device to the CPU host.  
   * This specialization for the C++ backend (T=Pscf::CPT) instead creates
   * a temporary shallow copy of the associated backend array to mimic the
   * syntax of a copy operation without the cost of an actual deep copy.
   *
   * In the corresponding pattern for a CUDA backend, this assignment 
   * operator actually copies data from the CPU memory to GPU memory.
   * See the relevant \ref developer_backend_comm_page "manual page" 
   * for reference.
   *
   * <b> Usage: </b>
   *
   * Typical usage is shown below for a pseudo device-to-host transfer 
   * from a longer lived instance of BackendArray<Data,CPT> named 
   * backendArray to a shorter lived instance of HostRecvArray<Data,CPT> 
   * named hostArray. The alias Data denotes the data type of each array 
   * element. The container backendArray is assumed to have been constructed
   * and allocated prior to entry into this code fragment:
   * \code
   *    HostRecvArray<Data,CPT> hostArray;
   *    hostArray = backendArray
   *
   *    // Read elements of hostArray, and use them as needed.
   *
   *    hostArray.dissociate();
   * \endcode
   * The default constructor and assignment operations may also be combined 
   * into a single call of a conversion constructor that takes the backend
   * array as an argument, giving the shorter version:
   * \code
   *    HostRecvArray<Data,CPT> hostArray(backendArray)
   *
   *    // Read elements of hostArray, and use them as needed.
   *
   *    hostArray.dissociate();
   * \endcode
   * Comments:
   * 
   *  - The assignment (=) operator or conversion constructor each convert
   *    the hostArray to a temporary shallow copy of backendArray, such
   *    that both arrays reference the same block of memory. 
   *
   *  - The dissociate member function releases the association with the 
   *    backend array, by nullifying the private Data* pointer member of 
   *    host array that is used to point to an array. 
   *
   * After the dissociate function is called, the backend array retains
   * access to the relevant data, but the device array has a null data
   * pointer. All statements that access elements of the host array must 
   * thus be placed before the dissociate function.
   *
   * The destructor for a HostRecvArray releases any remaining
   * association with a BackendArray before destroying the host array. 
   * As a result, the dissociate function may sometimes be omitted in 
   * uses in which a HostRecvArray is a local variable that is defined 
   * within a function and that will thus be destroyed at the end of the 
   * function. Even in this case, however, the dissociate function may
   * be called explicitly to document the end of the block in which the
   * association is used, and to document the intent to release the 
   * association (explicit is better than implicit).
   *
   * Because Pscf::HostRecvArray<Data,CPT> is derived from 
   * Util::ConstArray \<Data\>, it provides read-only access to elements 
   * of an array. Attempts to use a HostRecvArray to modify element
   * values will not compile.
   *
   * \see \ref developer_backend_comm_page "Manual page"
   * \see Pscf::BackendArray<Data, CPT>
   * \see Pscf::HostSendArray<Data, CPT>
   *
   * \ingroup Pscf_Backend_Cpp_Module
   */
   template <typename Data>
   class HostRecvArray<Data, CPT> final : public Util::ConstArray<Data>
   {

   public:

      /**
      * Backend identifier class typename alias.
      */
      using BackendIdClass = CPT;

      /**
      * Default constructor.
      */
      HostRecvArray() = default;

      // Copy construction (delete)
      HostRecvArray(HostRecvArray<Data,CPT> const & other) = delete;

      /**
      * Destructor.
      *
      * Destroys any remaining association with a BackendArray.
      */
      ~HostRecvArray();

      // Assignment from another HostRecvArray (delete)
      HostRecvArray<Data,CPT>&
      operator = (HostRecvArray<Data,CPT> const&) = delete;

      /**
      * Conversion construction from a BackendArray.
      *
      * Create a read-only association with the backend array "other", 
      * thus creating a shallow copy that points to the memory referred
      * to by the backend array.
      *
      * \param other  array container
      */
      HostRecvArray(BackendArray<Data,CPT> const & other);

      /**
      * Create a read-only association with a BackendArray.
      *
      * Create an association with the other backend array, thus
      * creating a shallow copy that points to the memory owned by
      * the backend array. This array may not be allocated on entry.
      *
      * \throw Exception if other array is not allocated
      * \throw Exception if this is already associated with an array
      *
      * \param other  array container on RHS of assigment (input)
      */
      HostRecvArray<Data,CPT>& 
      operator = (BackendArray<Data,CPT> const & other);

      /**
      * Release association with a backend array.
      *
      * \throw Exception if no such association exists.
      */
      void dissociate();

   private:

      /// Reference to a backend array that owns memory referenced by this.
      CountedReference ref_;

      /**
      * Associate this object with source array.
      *
      * This private function associates this object with a source array.
      * It is called by the conversion constructor and assignment
      * operator.
      *
      * \throw Exception if this array is already associated.
      * \throw Exception if source array is not allocated on entry.
      *
      * \param source  array that owns the data
      */
      void associate(BackendArray<Data,CPT> const & source);

      using ConstArray<Data>::data_;
      using ConstArray<Data>::capacity_;

   };

   // Explicit instantiation declarations
   extern template class HostRecvArray<double,CPT>;
   extern template class HostRecvArray<fftw_complex,CPT>;

} // namespace Pscf

#include <pscf/backend/cpp/BackendArray.h>
#include <util/global.h>

namespace Pscf {

   // Public member function definitions

   /*
   * Destructor.
   */
   template <typename Data>
   HostRecvArray<Data,CPT>::~HostRecvArray()
   {
      if (ref_.isAssociated()) {
         ref_.dissociate(); // decrements counter of source array
      }
   }

   /*
   * Copy construction from a BackendArray.
   *
   * Creates an association with a BackendArray that owns the data.
   */
   template <typename Data>
   HostRecvArray<Data,CPT>::HostRecvArray(
                                    BackendArray<Data,CPT> const & other)
    : ConstArray<Data>()
   {  associate(other); }

   /*
   * Assignment from a BackendArray.
   *
   * Creates an association with a BackendArray that owns the data.
   */
   template <typename Data>
   HostRecvArray<Data,CPT>&
   HostRecvArray<Data,CPT>::operator = (BackendArray<Data,CPT> const& other)
   {
      associate(other);
      return *this;
   }

   /*
   * Release association with a backend array.
   */
   template <typename Data>
   void HostRecvArray<Data,CPT>::dissociate()
   {
      UTIL_CHECK(data_);
      UTIL_CHECK(ref_.isAssociated());

      data_ = nullptr;
      capacity_ = 0;
      ref_.dissociate(); // decrements reference counter of source array
   }

   // Private function

   /*
   * Associate this object with a backend array.
   */
   template <typename Data>
   void 
   HostRecvArray<Data,CPT>::associate(BackendArray<Data,CPT> const & source)
   {
      UTIL_CHECK(source.isAllocated());
      UTIL_CHECK(!ref_.isAssociated());

      // Copy data pointer and size
      data_ = const_cast<Data*>( source.cArray() );
      capacity_ = source.capacity();

      // Note: The const_cast to non-const pointer is permissible because
      // the public interface of the ConstArray<Data> base class does
      // not allow modification of array elements.

      // Associate ReferenceCounter of the source array with this 
      ref_.associate(source);

      // On exit, the ReferenceCounter sub-object of the source array is 
      // incremented and the ref_ CountedReference member variable of 
      // this object holds a pointer to that ReferenceCounter.
   }

}
#endif
