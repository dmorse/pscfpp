#ifndef RPG_MASK_GEN_FILM_U_H
#define RPG_MASK_GEN_FILM_U_H

/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <rp/environment/FilmFieldGenMaskBase.h>  // base class
#include <pscf/backend/cuda/CUT.h>                  // template argument
#include <rp/system/System.h>

// Forward declarations
namespace Pscf {
   namespace Rp {
      template <int D, class T> class FilmFieldGenMask;
      template <int D, class T> class System;
   }
}

namespace Pscf {
namespace Rp {

   using namespace Util;

   /**
   * Field generator for thin-film masks.
   *
   * The parent FilmFieldGenMaskBase class template defines all traits of 
   * a FilmFieldGenMask that do not require access to the System. This 
   * subclass defines all methods that need System access.
   * 
   * If a MixAndMatchEnv contains a FilmFieldGenMask, then the system will
   * contain two parallel hard surfaces ("walls"), confining the
   * polymers/solvents to a "thin film" region of the unit cell.
   *
   * \ingroup Rp_Environment_Module
   */
   template <int D>
   class FilmFieldGenMask<D,CUT> 
    : public FilmFieldGenMaskBase<D>
   {

   public:

      /**
      * Default constructor
      */
      FilmFieldGenMask();
      
      /**
      * Constructor
      * 
      * \param sys  System parent object
      */
      FilmFieldGenMask(System<D,CUT>& sys);

      /**
      * Destructor
      */
      ~FilmFieldGenMask();

      /**
      * Get contribution to the stress from this mask
      * 
      * The mask defined by this class changes in a non-affine manner 
      * upon changing the lattice parameter corresponding to normalVecId.
      * Thus, if this lattice parameter is allowed to be flexible, the 
      * "stress" used to optimize the parameter must contain an additional 
      * contribution arising from the mask. This method evaluates this
      * contribution and returns its value. 
      *
      * The derivation of the extra stress arising from a mask assumed
      * canonical ensemble, and is only valid in this case.
      *
      * \throws Exception if !system().mixture().isCanonical()
      * 
      * \param paramId  index of the lattice parameter being varied
      * \return additional stress contribution
      */
      double stress(int paramId) const;

      /**
      * Modify stress value in direction normal to the film.
      * 
      * The "stress" calculated by the System is used to minimize
      * fHelmholtz with respect to a given lattice parameter. In a thin 
      * film it is useful to instead minimize the excess free energy 
      * per unit area, (fHelmholtz - fRef) * Delta, where fRef is a 
      * reference free energy and Delta is the film thickness. The 
      * information needed to perform such a modification is contained 
      * within this object. This method performs this modification. The
      * stress will not be modified for lattice parameters that are 
      * parallel to the film.
      *
      * The derivation of the extra stress arising from a mask assumed
      * canonical ensemble, and is only valid in this case.
      *
      * \throws Exception if !system().mixture().isCanonical()
      * 
      * \param paramId  index of the lattice parameter with this stress
      * \param stress  stress value calculated by Mixture object
      * \return modified total stress value
      */
      double modifyStress(int paramId, double stress) const;

      using FilmFieldGenMaskBase<D>::normalVecId;
      using FilmFieldGenMaskBase<D>::interfaceThickness;
      using FilmFieldGenMaskBase<D>::excludedThickness;
      using FilmFieldGenMaskBase<D>::hasFBulk;

   protected:

      /**
      * Compute the field and store where the System can access.
      */
      void compute();

      /**
      * Modifies iterator().flexibleParams_ to be compatible with the mask.
      */
      void setFlexibleParams() const;

      /**
      * Get the System associated with this object by reference.
      */
      System<D,CUT>& system();
      /**
      * Get the System associated with this object by const reference.
      */
      System<D,CUT> const & system() const;

      /**
      * Get the space group name for this system.
      */
      std::string systemSpaceGroup() const;

      /**
      * Get one of the lattice vectors for this system.
      * 
      * \param id  index of the desired lattice vector
      */
      RealVec<D> systemLatticeVector(int id) const;

      using FilmFieldGenMaskBase<D>::modifyFlexibleParams;
      using FilmFieldGenMaskBase<D>::normalVecCurrent_;
      using FilmFieldGenMaskBase<D>::fBulk_;
      using ParamComposite::setClassName;

   private:

      /// Pointer to the associated system object.
      System<D,CUT>* sysPtr_;

   };

   // Inline member functions

   // Get parent System by non-const reference.
   template <int D> inline
   System<D,CUT>& 
   FilmFieldGenMask<D,CUT>::system() 
   {  
      UTIL_CHECK(sysPtr_);
      return *sysPtr_; 
   }

   // Get parent System by const reference.
   template <int D> inline
   System<D,CUT> const & 
   FilmFieldGenMask<D,CUT>::system() const
   {
      UTIL_CHECK(sysPtr_);
      return *sysPtr_; 
   }

   // Get space group name for this system.
   template <int D> inline 
   std::string 
   FilmFieldGenMask<D,CUT>::systemSpaceGroup() const
   {  return system().domain().groupName(); }

   // Get one of the lattice vectors for this system.
   template <int D> inline 
   RealVec<D> 
   FilmFieldGenMask<D,CUT>::systemLatticeVector(int id) const
   {  return system().domain().unitCell().rBasis(id); }

   // Explicit instantiation declarations
   extern template class FilmFieldGenMask<1,CUT>;
   extern template class FilmFieldGenMask<2,CUT>;
   extern template class FilmFieldGenMask<3,CUT>;

} // namespace Rp
} // namespace Pscf

#endif
