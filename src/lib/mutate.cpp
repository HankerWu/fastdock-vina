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

#include "mutate.h"

sz count_mutable_entities(const conf& c) {
	sz counter = 0;
	VINA_FOR_IN(i, c.ligands)
		counter += 2 + c.ligands[i].torsions.size();
	VINA_FOR_IN(i, c.flex)
		counter += c.flex[i].torsions.size();
	return counter;
}

static void orient_about_centroid(conf& c, model& m, sz ligand, const qt& orientation) {
	m.set(c);
	const vec center = m.ligand_heavy_centroid(ligand);
	auto& rigid = c.ligands[ligand].rigid;
	rigid.orientation = orientation;
	m.set(c);
	rigid.position += center - m.ligand_heavy_centroid(ligand);
}

bool mutate_conf(conf& c, model& m, fl amplitude, rng& generator, bool mixed_reorientation,
                 bool use_proposal_geometry, bool centered_rotation, bool balanced_torsion,
                 const std::pair<sz, sz>* rotation_axis) {
	sz mutable_entities_num = count_mutable_entities(c);
	if(mutable_entities_num == 0) return false;
	// Split each entity's interval in two. The branch bit is independent
	// of the rotation vector, so the ordinary half remains isotropic.
	const int choices = rotation_axis ? 2 : 1;
	const int draw = random_int(0, int(choices * mutable_entities_num - 1), generator);
	const int which_int = draw / choices;
	VINA_CHECK(which_int >= 0);
	sz which = sz(which_int);
	VINA_CHECK(which < mutable_entities_num);

	VINA_FOR_IN(i, c.ligands) {
		if(which == 0) { c.ligands[i].rigid.position += amplitude * random_inside_sphere(generator); return false; }
		--which;
		if(which == 0) {
			if (mixed_reorientation && random_int(0, 3, generator) == 0) {
				orient_about_centroid(c, m, i, random_orientation(generator));
				return true;
			}
			if (use_proposal_geometry)
				m.set(c);
			fl gr = m.gyration_radius(i);
			if(gr > epsilon_fl) { // FIXME? just doing nothing for 0-radius molecules. do some other mutation?
				const vec rotation = amplitude / gr * random_inside_sphere(generator);
				if (rotation_axis && draw % 2) {
					// The model may still contain the last rejected trial.
					m.set(c);
					const vec pivot = m.get_coords(rotation_axis->first);
					const vec axis = m.get_coords(rotation_axis->second) - pivot;
					const fl length = axis.norm();
					if (length > epsilon_fl) {
						auto& rigid = c.ligands[i].rigid;
						const fl angle = std::copysign(rotation.norm(), rotation[1]);
						quaternion_increment(rigid.orientation, (angle / length) * axis);
						m.set(c);
						rigid.position += pivot - m.get_coords(rotation_axis->first);
						return true;
					}
				}
				if (centered_rotation) {
					qt orientation = c.ligands[i].rigid.orientation;
					quaternion_increment(orientation, rotation);
					orient_about_centroid(c, m, i, orientation);
				} else {
					quaternion_increment(c.ligands[i].rigid.orientation, rotation);
				}
			}
			return false;
		}
		--which;
		if (which < c.ligands[i].torsions.size()) {
			const fl angle = random_fl(-pi, pi, generator);
			if (balanced_torsion) m.set_balanced_torsion(c.ligands[i], i, which, angle);
			else c.ligands[i].torsions[which] = angle;
			return false;
		}
		which -= c.ligands[i].torsions.size();
	}
	VINA_FOR_IN(i, c.flex) {
		if(which < c.flex[i].torsions.size()) { c.flex[i].torsions[which] = random_fl(-pi, pi, generator); return false; }
		which -= c.flex[i].torsions.size();
	}
	return false;
}
