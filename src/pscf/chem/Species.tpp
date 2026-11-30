/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "Species.h"
#include <pscf/math/arithmetic.h>
#include <util/misc/Log.h>
#include <cmath>
#include <complex>

namespace Pscf { 

   using namespace Util;

   /*
   * Default constructor.
   */
   template <typename WT>
   Species<WT>::Species()
    : phiMu_(0.0),
      ensemble_(Ensemble::Unknown)
   { 
      assign(phi_, 0.0); 
      assign(mu_, 0.0); 
      assign(q_, 1.0); 
      setClassName("Species"); 
   }

   /*
   * Read phi or mu (but not both) and set the ensemble accordingly
   */
   template <typename WT>
   void Species<WT>::readParameters(std::istream& in)
   {
      // Precondition
      UTIL_CHECK(ensemble_ == Ensemble::Unknown);

      // Read phi or mu (but not both)
      bool hasPhi = readOptional(in, "phi", phiMu_).isActive();
      if (hasPhi) {
         if (!(std::real(phiMu_) >= 0.0 && std::real(phiMu_) <= 1.0)) {
            Log::file() << "phi = " << phiMu_ << "\n";
            UTIL_THROW("Volume fraction phi must lie in [0, 1]");
         }
         ensemble_ = Ensemble::Closed;
         assign(phi_, phiMu_);
      } else {
         read(in, "mu", phiMu_);    
         // Note: This throws an Exception if phi and mu are both absent
         ensemble_ = Ensemble::Open;
         assign(mu_, phiMu_);
      }

      // Postcondition
      UTIL_CHECK(ensemble_ != Ensemble::Unknown);
   }

   /*
   *  Set volume fraction (if ensemble is closed).
   */ 
   template <typename WT>
   void Species<WT>::setPhi(double phi)
   {
      UTIL_CHECK(ensemble() == Ensemble::Closed);  
      UTIL_CHECK(phi >= 0.0);  
      UTIL_CHECK(phi <= 1.0);  
      assign(phiMu_, phi);
      assign(phi_, phi);

      // Note: phiMu_ stores the most recently read or set value of 
      // phi or mu (depending on the ensemble), which is the value written
      // by ParamComposite::writeParameters.
   }

   /*
   *  Set chemical potential (if ensemble is open).
   */ 
   template <typename WT>
   void Species<WT>::setMu(double mu)
   {
      UTIL_CHECK(ensemble() == Ensemble::Open);
      assign(phiMu_, mu);
      assign(mu_, mu);

      // Note: phiMu_ stores the most recently read or set value of 
      // phi or mu (depending on the ensemble), which is the value written
      // by ParamComposite::writeParameters.
   }

   /*
   * Set q and compute mu or phi (depending on ensemble).
   */
   template <typename WT>
   void Species<WT>::setQ(WT q)
   {
      assign(q_, q);
      if (ensemble() == Ensemble::Closed) {
         WT ratio;
         div(ratio, phi_, q_);
         assignLog(mu_, ratio);
         // Equivalent to mu_ = std::log(phi_/q_);
      } else
      if (ensemble() == Ensemble::Open) {
         WT lambda;
         assignExp(lambda, mu_);
         mul(phi_, lambda, q_);
         //Equivalent to phi_ = std::exp(mu_)*q_;
      }
   }

} // namespace Pscf
