#ifndef PSCF_R_FIELD_DFT_CP_H
#define PSCF_R_FIELD_DFT_CP_H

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

// Forward declaration
namespace Pscf {
   template <typename Data, class T> class HostSendArray;
}

namespace Pscf {

   using namespace Util;

   // Declaration of primary template
   template <int D, class T> class RFieldDft;

   /**
   * Fourier transform of a real field on an FFT mesh (CPU version).
   *
   * \ingroup Pscf_Field_Cpp_Module
   */
   template <int D>
   class RFieldDft<D,CPT>
    : public BackendArray<fftw_complex,CPT>
   {

   public:

      // Type aliases

      /**
      * Complex type of an array element.
      */
      using FftwDRArray<fftw_complex>::ValueType;

      /**
      * Type of real and imaginary parts of a complex element value.
      */
      using RealType = double;

      // Member functions

      /**
      * Default constructor.
      */
      RFieldDft();

      /**
      * Allocating constructor.
      *
      * \param meshDimensions vector of numbers of grid points per direction
      */
      RFieldDft(IntVec<D> const & meshDimensions);

      /**
      * Copy constructor.
      *
      * Allocates new memory and copies all elements by value.
      *
      *\param other the RFieldDft to be copied.
      */
      RFieldDft(RFieldDft<D,CPT> const & other);

      /**
      * Destructor.
      *
      * Deletes underlying C array, if allocated previously.
      */
      virtual ~RFieldDft();

      /**
      * Assignment operator.
      *
      * Perform a deep copy of all elements of another RFieldDft array.
      * If this Field is not allocated, it first allocates this array.
      * If this and the other Field are both allocated on entry, the 
      * capacities must match. 
      *
      * \throw Exception if other is not allocated
      * \throw Exception if this and other have unequal nonzero capacities
      *
      * \param other  the field on the RHS of assignment
      */
      RFieldDft<D,CPT>& 
      operator = (RFieldDft<D,CPT> const & other);

      /**
      * Pseudo-assignment from an associated HostSendArray.
      *
      * This function simply calls the corresponding assignment operator 
      * of the BackendArray base class, then returns this RFieldDft object.
      * It checks if an association exists between the LHS and RHS arrays,
      * and does nothing if this is the case.
      *
      * \throw Exception if other (RHS) is not allocated
      * \throw Exception if other (RHS) is not associated with this (LHS)
      *
      * \param other  the RHS host array
      */
      RFieldDft<D,CPT>& 
      operator = (HostSendArray<fftw_complex,CPT> & other);

      /**
      * Allocate the underlying C array and set mesh dimensions.
      *
      * \throw Exception if the RFieldDft is already allocated.
      *
      * \param meshDimensions vector of grid points in each direction
      */
      void allocate(IntVec<D> const & meshDimensions);

      /**
      * Deallocate underlying C array and clear mesh dimensions.
      */
      virtual void deallocate();

      /**
      * Associate this object with a slice of another BackendArray.
      *
      * \throw Exception if the array is already allocated.
      *
      * \param arr parent array that owns the data
      * \param beginId index in the parent array at which this array starts
      * \param meshDimensions number of grid points in each dimension
      */
      void associate(BackendArray<fftw_complex,CPT>& arr, 
		     int beginId,
                     IntVec<D> const & meshDimensions);

      /**
      * Return vector of spatial mesh dimensions by const reference.
      */
      IntVec<D> const & meshDimensions() const;

      /**
      * Return vector of dft (Fourier) grid dimensions by const reference.
      *  
      * The last element of dftDimensions() and meshDimensions() differ by
      * about a factor of two: dftDimension()[D-1] = meshDimensions()/2 + 1.
      * For D > 1, other elements are equal. 
      */
      IntVec<D> const & dftDimensions() const;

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

      // Vector containing dimensions of dft (Fourier) grid.
      IntVec<D> dftDimensions_;

      // Declare private to prevent allocation without mesh dimensions.
      using BackendArray<fftw_complex,CPT>::allocate;

      // Declare private to prevent association without mesh dimensions.
      using BackendArray<fftw_complex,CPT>::associate;

      // Declare private to prevent assignment without mesh dimensions.
      using BackendArray<fftw_complex,CPT>::operator =;

   };

   /*
   * Return mesh dimensions by const reference.
   */
   template <int D> inline 
   IntVec<D> const & RFieldDft<D,CPT>::meshDimensions() const
   {  return meshDimensions_; }

   /*
   * Return dimensions of dft grid by const reference.
   */
   template <int D> inline 
   IntVec<D> const & RFieldDft<D,CPT>::dftDimensions() const
   {  return dftDimensions_; }

   /*
   * Serialize a Field to/from an Archive.
   */
   template <int D>
   template <class Archive>
   void RFieldDft<D,CPT>::serialize(Archive& ar, 
                                           const unsigned int version)
   {
      FftwDRArray<fftw_complex>::serialize(ar, version);
      ar & meshDimensions_;
      ar & dftDimensions_;
   }

   // Explicit instantiation declarations
   extern template class RFieldDft<1,CPT>;
   extern template class RFieldDft<2,CPT>;
   extern template class RFieldDft<3,CPT>;

} // namespace Pscf
#endif
