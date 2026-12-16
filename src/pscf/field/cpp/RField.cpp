/*
* PSCF - Polymer Self-Consistent Field 
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "RField.h"
#include <pscf/backend/cpp/HostSendArray.h>  
#include <util/global.h>

namespace Pscf {

   using namespace Util;

   /**
   * Default constructor.
   */
   template <int D>
   RField<D,CPT>::RField()
    : BackendArray<double,CPT>(),
      meshDimensions_(0)
   {}

   /**
   * Allocating constructor.
   */
   template <int D>
   RField<D,CPT>::RField(IntVec<D> const & meshDimensions)
    : BackendArray<double,CPT>(),
      meshDimensions_(0)
   {  allocate(meshDimensions); }

   /*
   * Copy constructor.
   *
   * Allocates new memory and copies all elements by value.
   *
   *\param other the Field to be copied.
   */
   template <int D>
   RField<D,CPT>::RField(RField<D,CPT> const & other)
    : BackendArray<double,CPT>(),
      meshDimensions_(0)
   {
      if (other.isAllocated()) {
         allocate(other.meshDimensions_);
         for (int i = 0; i < capacity_; ++i) {
            data_[i] = other.data_[i];
         }
      }
   }

   /*
   * Allocate the underlying C array for an FFT grid.
   */
   template <int D>
   void RField<D,CPT>::allocate(const IntVec<D>& meshDimensions)
   {
      int size = 1;
      for (int i = 0; i < D; ++i) {
         UTIL_CHECK(meshDimensions[i] > 0);
         meshDimensions_[i] = meshDimensions[i];
         size *= meshDimensions[i];
      }
      FftwDRArray<double>::allocate(size);
   }

   /*
   * Dellocate the underlying C array and clear meshDimensions.
   */
   template <int D>
   void RField<D,CPT>::deallocate()
   {
      FftwDRArray<double>::deallocate();
      for (int i = 0; i < D; ++i) {
         meshDimensions_[i] = 0;
      }
   }

   /*
   * Associate this object with an array owned by another container.
   */
   template <int D>
   void RField<D,CPT>::associate(BackendArray<double,CPT>& other, 
                                 int beginId, 
                                 IntVec<D> const & meshDimensions)
   {
      int size = 1;
      for (int i = 0; i < D; ++i) {
         UTIL_CHECK(meshDimensions[i] > 0);
         meshDimensions_[i] = meshDimensions[i];
         size *= meshDimensions[i];
      }
      BackendArray<double,CPT>::associate(other, beginId, size);
   }

   /*
   * Destroy an association with another BackendArray.
   */
   template <int D>
   void RField<D,CPT>::dissociate()
   {
      FftwDRArray<double>::dissociate();
      for (int i = 0; i < D; ++i) {
         meshDimensions_[i] = 0;
      }
   }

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
   RField<D,CPT>&
   RField<D,CPT>::operator = (RField<D,CPT> const & other)
   {
      // Check for self assignment
      if (this == &other) return *this;

      // Preconditions
      UTIL_CHECK (other.isAllocated());
      if (!isAllocated()) {
         allocate(other.meshDimensions_);
      }
      UTIL_CHECK(capacity_ == other.capacity_);
      UTIL_CHECK(meshDimensions_ == other.meshDimensions_);

      // Copy elements
      for (int i = 0; i < capacity_; ++i) {
         data_[i] = other[i];
      }

      return *this;
   }

   /*
   * Pseudo-assignment from an associated HostSendArray.
   */
   template <int D>
   RField<D,CPT>&
   RField<D,CPT>::operator = (HostSendArray<double,CPT>& other)
   {
      BackendArray<double,CPT>::operator = (other);
      return *this;
   }

   // Explicit instantiation definitions
   template class RField<1,CPT>;
   template class RField<2,CPT>;
   template class RField<3,CPT>;

}
