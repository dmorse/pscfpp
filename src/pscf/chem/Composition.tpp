/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "Composition.h"
#include "PolymerSpecies.h"
#include "SolventSpecies.h"

namespace Pscf
{

   /*
   * Constructor.
   */
   template <typename WT>
   Composition<WT>::Composition()
    : monomers_(),
      nMonomer_(0),
      nPolymer_(0),
      nSolvent_(0),
      nBlock_(0),
      vMonomer_(1.0),
      isCanonical_(false),
      hasIsCanonical_(false)
   {}

   /*
   * Set the monomer volume value.
   */
   template <typename WT>
   void Composition<WT>::setVmonomer(double vMonomer)
   {
      UTIL_CHECK(vMonomer > 0.0);  
      vMonomer_ = vMonomer; 
   }

   /*
   * Is the ensemble closed for all species?
   *
   * The return value is computed only once, the first time this function
   * is called.
   */
   template <typename WT>
   bool Composition<WT>::isCanonical() const
   {
      // Compute isCanonical_ , if not computed previously.
      if (!hasIsCanonical_) {
         isCanonical_ = true;

         // Check ensemble of all polymer species
         for (int i = 0; i < nPolymer(); ++i) {
            UTIL_CHECK(polymerSpecies(i).ensemble() != Ensemble::Unknown);
            if (polymerSpecies(i).ensemble() == Ensemble::Open) {
               isCanonical_ = false;
            }
         }
   
         // Check ensemble of all solvent species
         for (int i = 0; i < nSolvent(); ++i) {
            UTIL_CHECK(polymerSpecies(i).ensemble() != Ensemble::Unknown);
            if (solventSpecies(i).ensemble() == Ensemble::Open) {
               isCanonical_ = false;
            }
         }

         hasIsCanonical_ = true;
      }

      return isCanonical_;
   }

}
