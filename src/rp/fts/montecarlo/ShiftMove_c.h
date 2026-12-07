#ifndef RP_SHIFT_MOVE_C_H
#define RP_SHIFT_MOVE_C_H

/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <rp/fts/montecarlo/ShiftMoveBase.h>  // base class template
#include <pscf/backend/cpp/CPT.h>             // base class argument
#include <pscf/backend/cpp/HostSendArray.h>   // member
#include <pscf/backend/cpp/HostRecvArray.h>   // member

namespace Pscf {
namespace Rp {

   using namespace Util;

   /**
   * ShiftMove shifts field.
   *
   * \see \ref rp_ShiftMove_page "Manual Page".
   * \ingroup Rp_Fts_MonteCarlo_Module
   */
   template <int D>
   class ShiftMove<D,CPT>
     : public ShiftMoveBase<D,CPT>
   {

   public:

      /**
      * Constructor.
      *
      * \param simulator  parent McSimulator
      */
      ShiftMove(McSimulator<D,CPT>& simulator);

   protected:

      using McMove<D,CPT>::system;

      /*
      * Compute and store shifted w fields.
      *
      * On return, shifted values of fields obtained from system().w()
      * are stored in the w_ member array.
      *
      * \param shift  vector of integer shift values
      */ 
      void shiftFields(IntVec<D> const & shift);

   private:

      // Work space for old unshifted fields
      HostRecvArray<double, CPT> wOld_;

      // Work space for new shifted fields
      HostSendArray<double, CPT> wNew_;

      using ShiftMoveBaseT = ShiftMoveBase<D,CPT>;

   };

   // Explicit instantiation declarations
   PSCF_TMPL_DECLARE_CPP(ShiftMove)

} // namespace Rp
} // namespace Pscf
#endif
