#ifndef PSCF_R_FIELD_CP_H
#define PSCF_R_FIELD_CP_H

/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <pscf/backend/cpp/BackendArray.h>  // base class template
#include <pscf/backend/cpp/CPT.h>           // template argument
#include <pscf/math/IntVec.h>               // member

// Forward declarations
namespace Pscf {
   template <int D, class T> class RField;
   template <typename Data, class T> class HostSendArray;
}

namespace Pscf {

   using namespace Util;

   /**
   * Field of real double precision values on a regular mesh.
   *
   * \ingroup Pscf_Field_Cpp_Module
   */
   template <int D>
   class RField<D,CPT> : public BackendArray<double,CPT>
   {

   public:

      // Public type alias

      using typename FftwDRArray<double>::ValueType;

      // Public member functions

      /**
      * Default constructor.
      */
      RField();

      /**
      * Allocating constructor.
      *
      * \param meshDimensions  numbers of grid points in each direction
      */
      RField(IntVec<D> const & meshDimensions);

      /**
      * Copy constructor.
      *
      * Allocates new memory and copies all elements by value.
      *
      *\param other the RField to be copied.
      */
      RField(RField<D,CPT> const & other);

      /**
      * Destructor (default).
      */
      ~RField() override = default;

      /**
      * Copy assignment operator.
      *
      * If this Field is not allocated, allocates and copies all elements.
      *
      * If this and the other Field are both allocated, the capacities must
      * be equal. If so, this function copies all elements.
      *
      * \param other  the RHS RField
      */
      RField<D,CPT>& operator = (RField<D,CPT> const& other);

      /**
      * Pseudo-assignment from an associated HostSendArray.
      *
      * This function calls the corresponding pseudo-assignment operator
      * of the BackendArray base class, then returns this RField object.
      *
      * \throw Exception if other (RHS) is not allocated
      * \throw Exception if other (RHS) is not associated with this (LHS)
      *
      * \param other  the RHS host array
      */
      RField<D,CPT>& operator = (HostSendArray<double,CPT> & other);

      /**
      * Allocate the underlying C array for values on a regular mesh.
      *
      * On entry, this object may not be allocated.  After exit, 
      * isAllocated() and isOwner() return true, while isAssociated() 
      * return false.
      *
      * \throw Exception if this RField is already allocated.
      *
      * \param meshDimensions vector of numbers of grid points per direction
      */
      void allocate(IntVec<D> const & meshDimensions);

      /**
      * Deallocate memory and return to unallocated state.
      *
      * After exit, isAllocated(), isOwner(), and isAssociated() will
      * all return false.
      *
      * \throw Exception if this object does not own data
      */
      void deallocate() override;

      /**
      * Associate this RField with an array owned by another container.
      *
      * On entry, this object may be not be allocated, i.e., it must
      * not have data that it either owns or references.  After exit,
      * isAllocated() and isAssociated() return true, while isOwner()
      * returns false.
      *
      * \throw Exception if this is allocated on entry
      * \throw Exception if other array is not a data owner on entry
      *
      * \param other  parent array that owns the data
      * \param beginId  index in other array at which this array starts
      * \param meshDimensions  number of grid points in each dimension
      */
      void associate(BackendArray<double,CPT>& other, int beginId,
                     IntVec<D> const & meshDimensions);

      /**
      * Destroy an association with another BackendArray.
      *
      * After exit, isAllocated(), isOwner(), and isAssociated() all
      * return false.
      *
      * \throw Exception if isAssociated() is false on entry
      */
      void dissociate();

      /**
      * Return mesh dimensions by constant reference.
      */
      IntVec<D> const & meshDimensions() const;

      /**
      * Serialize a Field to/from an Archive.
      *
      * \param ar       archive
      * \param version  archive version id
      */
      template <class Archive>
      void serialize(Archive& ar, const unsigned int version);

   private:

      // Vector containing number of grid points in each direction.
      IntVec<D> meshDimensions_;

      // Make private to prevent allocation without mesh dimensions.
      using BackendArray<double,CPT>::allocate;

      // Make private to prevent association without mesh dimensions.
      using BackendArray<double,CPT>::associate;

      // Make private to prevent association without mesh dimensions.
      using BackendArray<double,CPT>::dissociate;

      // Make private to prevent assignment without mesh dimensions.
      using BackendArray<double,CPT>::operator =;

   };

   /*
   * Return mesh dimensions by constant reference.
   */
   template <int D> inline
   IntVec<D> const & RField<D,CPT>::meshDimensions() const
   {  return meshDimensions_; }

   /*
   * Serialize a Field to/from an Archive.
   */
   template <int D>
   template <class Archive>
   void RField<D,CPT>::serialize(Archive& ar,
                                 const unsigned int version)
   {
      FftwDRArray<double>::serialize(ar, version);
      ar & meshDimensions_;
   }

   // Explicit instantiation declarations
   extern template class RField<1,CPT>;
   extern template class RField<2,CPT>;
   extern template class RField<3,CPT>;

} // namespace Pscf
#endif

