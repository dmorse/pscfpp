#ifndef RP_SHIFT_MOVE_H
#define RP_SHIFT_MOVE_H

/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <rp/fts/montecarlo/McMove.h>      // base class
#include <pscf/field/RField.h>             // member
#include <pscf/backend/HostSendArray.h>    // member
#include <pscf/backend/HostRecvArray.h>    // member
#include <pscf/math/IntVec.h>              // template with defaults
#include <util/containers/DArray.h>        // member

#include <pscf/backend/TmplDeclare.h>

// Forward declarations
namespace Util {
   template <typename Data> class Array;
   template <typename Data> class ConstArray;
}
namespace Pscf {
   namespace Rp {
      template <int D, class T> class System;
   }
}


namespace Pscf {
namespace Rp {

   using namespace Util;

   /**
   * ShiftMove rigidly translates all w fields.
   * 
   * An attempted ShiftMove rigidly translates all w fields by a random 
   * rigid translation, shifting each coordinate by an integer number of 
   * grid points in each direction.
   *
   * Template parameters:
   *
   *   - D : dimension
   *   - T : backend identifier class (CPT or CUT)
   *
   * \see \ref rp_ShiftMove_page "Manual Page".
   * \ingroup Rp_Fts_MonteCarlo_Module
   */
   template <int D, class T>
   class ShiftMove : public McMove<D,T>
   {

   public:

      /**
      * Constructor.
      *
      * \param simulator  parent McSimulator
      */
      ShiftMove(McSimulator<D,T>& simulator);

      /**
      * Destructor.
      */
      ~ShiftMove() = default;

      /**
      * Read body of parameter file block.
      *
      * \param in  input parameter file stream
      */
      void readParameters(std::istream &in) override;

      /**
      * Setup before the beginning of each simulation run
      */
      void setup() override;

   protected:

      /**
      *  Attempt a move that rigidly translates all w fields.
      */
      void attemptMove() override;

      /**
      * Compute and store all shifted w fields.
      *
      * On return, shifted values of fields obtained from system().w()
      * for all monomer types are stored in the w_ member array. This
      * operation requires transfer of data between host and device.
      *
      * \param shift  vector of integer shift values (# of grid points)
      */ 
      virtual void shiftFields(IntVec<D> const & shift);

      /**
      * Compute a shifted version of a single field.
      *
      * This operation is carried out on the host.
      * 
      * \param out  shifted field (output)
      * \param in   original field (input)
      * \param shift  vector of integer shift values
      * \param dimensions  dimensions of computational mesh
      */ 
      void shiftField(Array<double>& out, 
                      ConstArray<double> const & in,
                      IntVec<D> shift, 
                      IntVec<D> dimensions) const;

      // Inherited protected member functions (selected).
      using McMove<D,T>::system;
      using McMove<D,T>::simulator;

   private:

      /// Shifted field configurations.
      mutable DArray< RField<D,T> > w_;

      // Work space for old, unshifted field
      HostRecvArray<typename T::Real,T> wOld_h_;

      // Work space for new, shifted field
      HostSendArray<typename T::Real,T> wNew_h_;

      /// Maximum absolute value of shift components.
      int maxShift_;

      /// Has private memory been allocated?
      bool isAllocated_;

   };

   // Explicit instantiation declarations
   PSCF_TMPL_DECLARE(ShiftMove)

}
}
#endif
