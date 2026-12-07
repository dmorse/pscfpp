/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "ShiftMove_c.h"
#include <rp/fts/montecarlo/ShiftMoveBase.tpp>
#include <pscf/backend/cpp/HostRecvArray.h>

namespace Pscf {
namespace Rp {

   using namespace Util;

   /*
   * Constructor.
   */
   template <int D>
   ShiftMove<D,CPT>::ShiftMove(
		            McSimulator<D,CPT>& simulator)
    : ShiftMoveBaseT(simulator)
   {}

   #if 0
   /*
   * Setup immediately before starting a simulation.
   */
   template <int D>
   void ShiftMove<D,CPT>::setup()
   {
      ShiftMoveBaseT::setup();

      // Allocate CPU work space
      if (!wOld_.isAllocated()) {
	 UTIL_CHECK(!wNew_.isAllocated());
         const int meshSize = system().domain().mesh().size();
         wOld_.allocate(meshSize);
         wNew_.allocate(meshSize);
      }
   }
   #endif

   /*
   * Compute and store array w_ of shifted fields.
   */
   template <int D>
   void ShiftMove<D,CPT>::shiftFields(IntVec<D> const & shift)
   {
      IntVec<D> const& dimensions = system().domain().mesh().dimensions();
      const int nMonomer = system().mixture().nMonomer();

      for (int j = 0; j< nMonomer; ++j) {
         wOld_ = system().w().rgrid(j);
	 wNew_.associate(ShiftMoveBaseT::w_[j]);
	 ShiftMoveBaseT::shiftField(wNew_, wOld_, shift, dimensions);
	 wOld_.dissociate();
	 wNew_.dissociate();
      }
   }

   #if 0
   /*
   * Compute and store array w_ of shifted fields.
   */
   template <int D>
   void ShiftMove<D,CPT>::shiftFields(IntVec<D> const & shift)
   {
      IntVec<D> const& dimensions = system().domain().mesh().dimensions();
      const int nMonomer = system().mixture().nMonomer();
      for (int j = 0; j< nMonomer; ++j) {
         HostRecvArray<double,CPT> wOld(system().w().rgrid()); 
         //RField<D,CPT> const & wOld = system().w().rgrid(j);
         //HostSendArray<double> wNew = ShiftMoveBaseT::w_[j];
         RField<D,CPT> & wNew = ShiftMoveBaseT::w_[j];
	 ShiftMoveBaseT::shiftField(wNew, wOld, shift, dimensions);
      }
   }
   #endif

   // Explicit instantiation declarations
   template class ShiftMoveBase<1,CPT>;
   template class ShiftMoveBase<2,CPT>;
   template class ShiftMoveBase<3,CPT>;
   template class ShiftMove<1,CPT>;
   template class ShiftMove<2,CPT>;
   template class ShiftMove<3,CPT>;

}
}

