/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include <rp/fts/montecarlo/ShiftMove.tpp>

namespace Pscf {
namespace Rp {

   // Explicit instantiation declarations
   template class ShiftMove<1,CPT>;
   template class ShiftMove<2,CPT>;
   template class ShiftMove<3,CPT>;

}
}

