/*

   Copyright (c) 2006-2010, The Scripps Research Institute

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

   Author: Dr. Oleg Trott <ot14@columbia.edu>, 
           The Olson Lab, 
           The Scripps Research Institute

*/

#ifndef VINA_MUTATE_H
#define VINA_MUTATE_H

#include "model.h"

// True for a non-native rotation (global or axial). The optional axis contains
// two model indices, resolved from the current ligand before starting workers.
bool mutate_conf(conf& c, model& m, fl amplitude, rng& generator, bool mixed_reorientation,
                 bool use_proposal_geometry = false, bool centered_rotation = false,
                 bool balanced_torsion = false, const std::pair<sz, sz>* rotation_axis = nullptr);

#endif
