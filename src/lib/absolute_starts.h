// Absolute configurations on a box, SO(3) and a product of torsion circles.
#ifndef VINA_ABSOLUTE_STARTS_H
#define VINA_ABSOLUTE_STARTS_H

#include "conf.h"

enum class absolute_mode { off, iid, halton };

class absolute_starts {
	const absolute_mode mode;
	std::vector<unsigned> bases;
	flv shift;

	static fl radical_inverse(unsigned index, unsigned base) {
		fl value = 0, place = 1;
		while (index) {
			place /= base;
			value += place * (index % base);
			index /= base;
		}
		return value;
	}

public:
	absolute_starts(absolute_mode choice, sz dimensions, rng& generator) : mode(choice) {
		if (mode != absolute_mode::halton) return;
		for (unsigned candidate = 2; bases.size() < dimensions; ++candidate) {
			bool prime = true;
			for (unsigned p : bases) {
				if (p > candidate / p) break;
				if (candidate % p == 0) { prime = false; break; }
			}
			if (prime) {
				bases.push_back(candidate);
				shift.push_back(random_fl(0, 1, generator));
			}
		}
	}

	void generate(ligand_conf& ligand, unsigned index, const vec& lower, const vec& upper, rng& generator) const {
		sz d = 0;
		auto uniform = [&]() {
			if (mode == absolute_mode::iid) return random_fl(0, 1, generator);
			const fl x = shift[d] + radical_inverse(index, bases[d]);
			++d;
			return x - std::floor(x);
		};
		for (sz i = 0; i < 3; ++i)
			ligand.rigid.position[i] = lower[i] + (upper[i] - lower[i]) * uniform();
		const fl u = uniform();
		const fl a = 2 * pi * uniform();
		const fl b = 2 * pi * uniform();
		ligand.rigid.orientation = qt(std::sqrt(u) * std::cos(b),
			std::sqrt(1 - u) * std::sin(a), std::sqrt(1 - u) * std::cos(a),
			std::sqrt(u) * std::sin(b));
		for (fl& angle : ligand.torsions) angle = pi * (2 * uniform() - 1);
	}
};

#endif
