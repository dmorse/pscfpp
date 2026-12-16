/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "CField.h"
#include <util/global.h>

namespace Pscf {

   using namespace Util;

   /*
   * Default constructor.
   */
   template <int D>
   CField<D,CPT>::CField()
    : BackendArray<fftw_complex,CPT>(),
      meshDimensions_()
   {}

   /*
   * Allocating constructor.
   */
   template <int D>
   CField<D,CPT>::CField(IntVec<D> const & meshDimensions)
    : BackendArray<fftw_complex,CPT>(),
      meshDimensions_(0)
   {  allocate(meshDimensions); }

   /*
   * Copy constructor.
   *
   * Allocates new memory and copies all elements by value.
   */
   template <int D>
   CField<D,CPT>::CField(CField<D,CPT> const & other)
    : BackendArray<fftw_complex,CPT>(),
      meshDimensions_()
   {
      if (other.isAllocated() && other.capacity_ > 0) {
         FftwDRArray<fftw_complex>::allocate(other.capacity_);
         meshDimensions_ = other.meshDimensions_;
         for (int i = 0; i < capacity_; ++i) {
            data_[i][0] = other.data_[i][0];
            data_[i][1] = other.data_[i][1];
         }
      }
   }

   /*
   * Destructor.
   */
   template <int D>
   CField<D,CPT>::~CField()
   {}

   /*
   * Assignment, element-by-element.
   *
   * This operator will allocate memory if not allocated previously.
   */
   template <int D>
   CField<D,CPT>& CField<D,CPT>::operator = (CField<D,CPT> const & other)
   {
      // Check for self assignment
      if (this == &other) return *this;

      // Precondition
      if (!other.isAllocated()) {
         UTIL_THROW("Other CField must be allocated in assignment.");
      }

      if (!isAllocated()) {
         allocate(other.meshDimensions_);
      }
      UTIL_CHECK(capacity_ == other.capacity_);
      UTIL_CHECK(meshDimensions_ == other.meshDimensions_);

      // Copy elements
      for (int i = 0; i < capacity_; ++i) {
         data_[i][0] = other.data_[i][0];
         data_[i][1] = other.data_[i][1];
      }

      return *this;
   }

   /*
   * Pseudo-assignment from an associated HostSendArray.
   */
   template <int D>
   CField<D,CPT>&
   CField<D,CPT>::operator = (HostSendArray<fftw_complex,CPT> & other)
   {
      BackendArray<fftw_complex,CPT>::operator = (other);
      return *this;
   }

   /*
   * Allocate the underlying C array for an FFT grid.
   */
   template <int D>
   void CField<D,CPT>::allocate(const IntVec<D>& meshDimensions)
   {
      int size = 1;
      for (int i = 0; i < D; ++i) {
         UTIL_CHECK(meshDimensions[i] > 0);
         meshDimensions_[i] = meshDimensions[i];
         size *= meshDimensions[i];
      }
      FftwDRArray<fftw_complex>::allocate(size);
   }

   /*
   * Allocate the underlying C array for an FFT grid.
   */
   template <int D>
   void CField<D,CPT>::deallocate()
   {
      FftwDRArray<fftw_complex>::deallocate();
      for (int i = 0; i < D; ++i) {
         meshDimensions_[i] = 0;
      }
   }

   /*
   * Associate this object with an array owned by another container.
   */
   template <int D>
   void CField<D,CPT>::associate(
                          BackendArray<fftw_complex,CPT>& other, 
                          int beginId, 
                          IntVec<D> const & meshDimensions)
   {
      int size = 1;
      for (int i = 0; i < D; ++i) {
         UTIL_CHECK(meshDimensions[i] > 0);
         meshDimensions_[i] = meshDimensions[i];
         size *= meshDimensions[i];
      }
      BackendArray<fftw_complex,CPT>::associate(other, beginId, size);
   }

   /*
   * Destroy an association with an array owned by another container.
   */
   template <int D>
   void CField<D,CPT>::dissociate()
   {
      FftwDRArray<fftw_complex>::dissociate();
      for (int i = 0; i < D; ++i) {
         meshDimensions_[i] = 0;
      }
   }

   // Explicit instantiation definitions
   template class CField<1,CPT>;
   template class CField<2,CPT>;
   template class CField<3,CPT>;

}
