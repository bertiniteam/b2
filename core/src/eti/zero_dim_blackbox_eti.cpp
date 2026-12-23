//This file is part of Bertini 2.
//
//src/eti/zero_dim_blackbox_eti.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/eti/zero_dim_blackbox_eti.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/eti/zero_dim_blackbox_eti.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file zero_dim_blackbox_eti.cpp

Explicit instantiation definitions for the User-homotopy ZeroDim combos, which
use the RefToGiven policy (the user owns the systems).  The clone-owned starts
(TotalDegreeLinearProduct, MHomogeneous, TotalDegreeBinomial, ...) are ALL covered by the six default
CloneGiven combos in zero_dim_eti.cpp now that ZeroDim is not templated on the
start-system type.  Pairs with the extern block at the bottom of
bertini2/nag_algorithms/zero_dim_solve.hpp.  See ADR-0014.
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/nag_algorithms/zero_dim_parsed_configs.hpp"   // ApplyParsedConfigs, instantiated here with the rest
#include "bertini2/endgames.hpp"
#include "bertini2/system/start_systems.hpp"

namespace bertini{ namespace algorithm{

using DPT  = tracking::DoublePrecisionTracker;
using MPT  = tracking::MultiplePrecisionTracker;
using AMPT = tracking::AMPTracker;

template struct HomotopySolver<DPT,  typename endgame::EndgameSelector<DPT>::PSEG,    System>;
template struct HomotopySolver<DPT,  typename endgame::EndgameSelector<DPT>::Cauchy,  System>;
template struct HomotopySolver<MPT,  typename endgame::EndgameSelector<MPT>::PSEG,    System>;
template struct HomotopySolver<MPT,  typename endgame::EndgameSelector<MPT>::Cauchy,  System>;
template struct HomotopySolver<AMPT, typename endgame::EndgameSelector<AMPT>::PSEG,   System>;
template struct HomotopySolver<AMPT, typename endgame::EndgameSelector<AMPT>::Cauchy, System>;

}} // namespaces
