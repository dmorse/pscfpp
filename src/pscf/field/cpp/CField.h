#ifndef PSCF_C_FIELD_CP_H
#define PSCF_C_FIELD_CP_H

/*
* PSCF - Polymer Self-Consistent Field 
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <pscf/backend/cpp/BackendArray.h>  // base class
#include <pscf/backend/cpp/CPT.h>          // backend identifier class
#include <pscf/math/IntVec.h>              // member

#include <fftw3.h>

namespace Pscf {

   using namespace Util;

   // Declare primary template
   template <int D, class T> class CField;

   /**
   * Field of complex values defined on a mesh (CPP).
   * 
   * \ingroup Pscf_Field_Cpp_Module 
   */
   template <int D>
   class CField<D,CPT> 
    : public BackendArray<fftw_complex,CPT>
   {

   public:

      // Type aliases

      using FftwDRArray<fftw_complex>::ValueType;

      /**
      * Type of real and imaginary parts of a complex value
      */
      using RealType = double;

      // Member functions

      /**
      * Default constructor.
      */
      CField();

      /**
      * Allocating constructor.
      *
      * \param meshDimensions vector of numbers of grid points per direction
      */
      CField(IntVec<D> const & meshDimensions);

      /**
      * Copy constructor.
      *
      * Allocates new memory and copies all elements by value.
      *
      *\param other the CField to be copied.
      */
      CField(CField<D,CPT> const & other);

      /**
      * Destructor.
      *
      * Deletes underlying C array, if allocated previously.
      */
      virtual ~CField();

      /**
      * Copy assignment.
      *
      * If this field is not allocated, this function allocates the field
      * and copies all elements.
      *
      * If this and the other field are both allocated, the capacities must
      * be equal. If so, this functions copies all elements.
      *
      * \param other the RHS CField
      */
      CField<D,CPT>& operator = (CField<D,CPT> const & other);

      /**
      * Pseudo-assignment from an associated HostSendArray.
      *
      * This function simply calls the corresponding assignment operator
      * of the BackendArray base class, then returns this CField object.
      * It checks for existence of an association then, if found, destroys
      * the association.
      *
      * \throw Exception if other (RHS) is not allocated
      * \throw Exception if this (LHS) is not allocated
      * \throw Exception if other (RHS) is not associated with this (LHS)
      *
      * \param other  the RHS host send array
      */
      CField<D,CPT>& operator = (HostSendArray<fftw_complex,CPT> & other);

      /**
      * Allocate an underlying C array, which this object then owns.
      *
      * After exit, isAllocated() and isOwner() return true, while 
      * isAssociated() returns false.
      *
      * \throw Exception if isAllocated() == true on entry.
      *
      * \param meshDimensions  number of grid points for each direction
      */
      void allocate(const IntVec<D>& meshDimensions);

      /**
      * Deallocate an underlying C array owned by this object.
      *
      * After exit, isAllocated(), isOwner(), and isAssociated() all 
      * return false.
      *
      * \throw Exception if isOwner() == false on entry
      */
      virtual void deallocate();

      /**
      * Associate this object with a slice of another BackendArray.
      *
      * After exit, isAllocated() and isAssociated() return true, while 
      * isOwner() returns false.
      *
      * \throw Exception if isAllocated() == true on entry
      * \throw Exception if other.isOwner() == false on entry
      *
      * \param other  parent array that owns the data
      * \param beginId  index in parent array at which this array starts
      * \param meshDimensions  number of grid points in each dimension
      */
      void associate(BackendArray<fftw_complex,CPT>& other, int beginId,
                     IntVec<D> const & meshDimensions);

      /**
      * Dissociate this object from an externally owned array slice.
      *
      * After exit, isAllocated(), isOwner(), and isAssociated() will
      * all return false.
      *
      * \throw Exception isAssociated() == false on entry
      */
      void dissociate();

      /**
      * Return mesh dimensions by constant reference.
      */
      const IntVec<D>& meshDimensions() const;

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

      using FftwDRArray<fftw_complex>::allocate;

      // Make private to prevent allocation without mesh dimensions.
      using BackendArray<fftw_complex,CPT>::allocate;

      // Make private to prevent association without mesh dimensions.
      using BackendArray<fftw_complex,CPT>::associate;

      // Make private to prevent assignment without mesh dimensions.
      using BackendArray<fftw_complex,CPT>::operator =;

   };

   /*
   * Return mesh dimensions by constant reference.
   */
   template <int D> inline 
   IntVec<D> const & CField<D,CPT>::meshDimensions() const
   {  return meshDimensions_; }

   /*
   * Serialize a Field to/from an Archive.
   */
   template <int D>
   template <class Archive>
   void CField<D,CPT>::serialize(
                        Archive& ar, 
                        const unsigned int version)
   {
      FftwDRArray<fftw_complex>::serialize(ar, version);
      ar & meshDimensions_;
   }

   // Explicit instantiation declarations
   extern template class CField<1,CPT>;
   extern template class CField<2,CPT>;
   extern template class CField<3,CPT>;

} // namespace Pscf
#endif
