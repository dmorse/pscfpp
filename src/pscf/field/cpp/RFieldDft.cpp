/*
* PSCF - Polymer Self-Consistent Field 
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "RFieldDft.h"
#include <pscf/field/cpp/FFT.h>

namespace Pscf {

   using namespace Util;

   /*
   * Default constructor.
   */
   template <int D>
   RFieldDft<D,CPT>::RFieldDft()
    : BackendArray<fftw_complex,CPT>(),
      meshDimensions_(0),
      dftDimensions_(0)
   {}

   /**
   * Allocating constructor.
   */
   template <int D>
   RFieldDft<D,CPT>::RFieldDft(IntVec<D> const & meshDimensions)
    : BackendArray<fftw_complex,CPT>(),
      meshDimensions_(0),
      dftDimensions_(0)
   {  allocate(meshDimensions); }

   /*
   * Copy constructor.
   *
   * Allocates new memory and copies all elements by value.
   */
   template <int D>
   RFieldDft<D,CPT>::RFieldDft(const RFieldDft<D,CPT>& other)
    : BackendArray<fftw_complex,CPT>(),
      meshDimensions_(0),
      dftDimensions_(0)
   {
      if (!other.isAllocated()) {
         UTIL_THROW("Other Field must be allocated.");
      }
      allocate(other.meshDimensions_);
      for (int i = 0; i < capacity_; ++i) {
         data_[i][0] = other.data_[i][0];
         data_[i][1] = other.data_[i][1];
      }
   }

   /*
   * Destructor.
   */
   template <int D>
   RFieldDft<D,CPT>::~RFieldDft()
   {}

   /*
   * Assignment, element-by-element.
   *
   * This operator will allocate memory if not allocated previously.
   *
   * \throw Exception if other Field is not allocated.
   * \throw Exception if both Fields are allocated with unequal capacities.
   *
   * \param other the rhs Field
   */
   template <int D>
   RFieldDft<D,CPT>& 
   RFieldDft<D,CPT>::operator = (RFieldDft<D,CPT> const & other)
   {
      // Check for self assignment
      if (this == &other) return *this;

      // Precondition
      if (!other.isAllocated()) {
         UTIL_THROW("Other RFieldDft must be allocated.");
      }

      // Allocate if necessary, check dimensions
      if (!isAllocated()) {
         allocate(other.meshDimensions_);
      }
      UTIL_CHECK(capacity_ == other.capacity_);
      UTIL_CHECK(meshDimensions_ == other.meshDimensions_);
      UTIL_CHECK(dftDimensions_ == other.dftDimensions_);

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
   RFieldDft<D,CPT>&
   RFieldDft<D,CPT>::operator = (HostSendArray<fftw_complex,CPT> & other)
   {
      BackendArray<fftw_complex,CPT>::operator = (other);
      return *this;
   }

   /*
   * Allocate the underlying array for an FFT grid.
   */
   template <int D>
   void RFieldDft<D,CPT>::allocate(IntVec<D> const & meshDimensions)
   {
      // Copy real space grid dimensions
      for (int i = 0; i < D; ++i) {
         UTIL_CHECK(meshDimensions[i] > 0);
         meshDimensions_[i] = meshDimensions[i];
      }

      // Compute dimensions and size for k-space grid
      int kSize; 
      FFT<D,CPT>::computeKMesh(meshDimensions, dftDimensions_, kSize);

      // Allocate memory
      FftwDRArray<fftw_complex>::allocate(kSize);
   }

   /*
   * Deallocate the underlying C array and clear dimensions.
   */
   template <int D>
   void RFieldDft<D,CPT>::deallocate()
   {
      FftwDRArray<fftw_complex>::deallocate();
      for (int i = 0; i < D; ++i) {
         meshDimensions_[i] = 0;
         dftDimensions_[i] = 0;
      }
   }

   /*
   * Associate this object with an array owned by another container.
   */
   template <int D>
   void RFieldDft<D,CPT>::associate(
                             BackendArray<fftw_complex,CPT>& other, 
                             int beginId, 
                             IntVec<D> const & meshDimensions)
   {
      // Set r-grid dimensions
      for (int i = 0; i < D; ++i) {
         UTIL_CHECK(meshDimensions[i] > 0);
         meshDimensions_[i] = meshDimensions[i];
      }

      // Compute dimensions and size for k-space grid
      int kSize; 
      FFT<D,CPT>::computeKMesh(meshDimensions, dftDimensions_, kSize);

      BackendArray<fftw_complex,CPT>::associate(other, beginId, kSize);
   }

   /*
   * Deallocate the underlying C array and clear dimensions.
   */
   template <int D>
   void RFieldDft<D,CPT>::dissociate()
   {
      FftwDRArray<fftw_complex>::dissociate();
      for (int i = 0; i < D; ++i) {
         meshDimensions_[i] = 0;
         dftDimensions_[i] = 0;
      }
   }

   // Explicit instantiation definitions
   template class RFieldDft<1,CPT>;
   template class RFieldDft<2,CPT>;
   template class RFieldDft<3,CPT>;

}
