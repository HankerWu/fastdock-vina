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

/* Modified for FastDock Vina: symmetric BFGS storage in column order.
   Matrix products preserve each output's accumulation order.
   See docs/PROVENANCE.md for upstream and experimental source identities. */

#ifndef VINA_BFGS_H
#define VINA_BFGS_H

#include <cfenv>
#include <functional>

#include "conf.h"

// Only the local BFGS inverse Hessian uses this full symmetric storage.
class flmat {
	flv m_data;
	sz m_dim;
public:
	explicit flmat(sz n) : m_data(n * n), m_dim(n) {}
	void clear() { std::fill(m_data.begin(), m_data.end(), 0); }
	sz dim() const { return m_dim; }
	sz index(sz i, sz j) const { return i + j * m_dim; }
	const fl* column(sz j) const { return m_data.data() + j * m_dim; }
	const fl& operator()(sz i, sz j) const { return m_data[index(i, j)]; }
	fl& operator()(sz i, sz j) { return m_data[index(i, j)]; }
};

inline void minus_mat_vec_product(const flmat& m, const flv& values, flv& out) {
	const sz n = m.dim();
	std::fill(out.begin(), out.end(), 0);
	VINA_FOR(j, n) {
		const fl* column = m.column(j);
		const fl value = values[j];
		VINA_FOR(i, n)
			out[i] += column[i] * value;
	}
	for (fl& value : out)
		value = -value;
}

#if defined(__FMA__)
// Keep this result rounded to a double before the next operation.
inline fl bfgs_rounding_point(fl value) {
	__asm__("" : "+x"(value));
	return value;
}
#endif

inline fl scalar_product(const flv& a, const flv& b) {
	fl sum = 0;
	VINA_FOR_IN(i, a) {
#if defined(__FMA__)
		// A scalar accumulation permits the same contraction as in upstream.
		sum = bfgs_rounding_point(sum + a[i] * b[i]);
#else
		sum += a[i] * b[i];
#endif
	}
	return sum;
}

inline void bfgs_update(flmat& h, const flv& direction, flv& y, fl alpha, fl yp, flv& minus_hy) {
	const fl step_dot_y = alpha * yp;
	if (step_dot_y < epsilon_fl) return;
	minus_mat_vec_product(h, y, minus_hy);
	const fl yhy = -scalar_product(y, minus_hy);
	const fl r = 1 / step_dot_y;
	const fl cross_scale = alpha * r;
	const fl rank_one_scale = alpha * alpha * (r*r * yhy + r);
	// After yHy, reuse y's buffer for the row factor of the rank-one term.
	VINA_FOR_IN(i, y)
		y[i] = rank_one_scale * direction[i];

	VINA_FOR(j, h.dim()) {
		const fl pj = direction[j];
		const fl hyj = minus_hy[j];
		for (sz i = 0; i <= j; ++i) {
#if defined(__FMA__)
			const fl first_product = bfgs_rounding_point(minus_hy[i] * pj);
			const fl cross = bfgs_rounding_point(cross_scale * (first_product + hyj * direction[i]));
			h(i, j) += cross + y[i] * pj;
#else
			h(i, j) += cross_scale * (minus_hy[i] * pj + hyj * direction[i]) + y[i] * pj;
#endif
			h(j, i) = h(i, j);
		}
	}
}

struct trial_budget {
	fl f0;
	fl armijo_rhs;
	bool energy_only_allowed;
	// A proven rejection may return +infinity when the search can try again.
	bool can_prune;
};

using bfgs_trial_limit = std::function<fl(const conf&, const flv&, fl)>;

template<bool StrictArmijo = false, typename F>
fl line_search(F& f, const conf& x, fl f0, const flv& p, fl pg, bool first_step,
               bool will_terminate, bool preserve_force_timing, conf& x_new, flv& g_new, fl& f1, int& evalcount,
               int max_evals = 0, const bfgs_trial_limit& last_trial = {}) {
	if (!std::isfinite(pg) || pg >= 0)
		return 0;
	const fl c0 = 0.0001;
	const unsigned max_trials = 10;
	const fl multiplier = 0.5;
	fl alpha = 1;

	VINA_U_FOR(trial, max_trials) {
		if (StrictArmijo && max_evals > 0 && evalcount >= max_evals)
			return 0;
		if (trial + 1 == max_trials && last_trial)
			alpha = last_trial(x, p, alpha);
		x_new.set_incremented(x, p, alpha);
		const bool final_trial = trial + 1 == max_trials;
		const bool energy_only_allowed = preserve_force_timing ? !final_trial && trial != 0 :
		    will_terminate || (!final_trial && (first_step || trial != 0));
		const trial_budget budget{f0, c0 * alpha * pg, energy_only_allowed, !final_trial && !preserve_force_timing};
		f1 = f(x_new, g_new, budget);
		++evalcount;
		if (StrictArmijo) {
			if (std::isfinite(f1) && f1 < f0 && f1 - f0 <= c0 * alpha * pg &&
			    std::all_of(g_new.begin(), g_new.end(), [](fl x) { return std::isfinite(x); }))
				return alpha;
		} else if (f1 - f0 < c0 * alpha * pg) {
			return alpha;
		}
		alpha *= multiplier;
	}
	return 0; // No trial passed the acceptance test.
}

template<bool StrictArmijo = false, typename F>
fl line_search(F& f, const conf& x, fl f0, const flv& p, fl pg, conf& trial, flv& gradient,
               fl& energy, int& evalcount, int max_evals = 0, const bfgs_trial_limit& last_trial = {}) {
	auto evaluate = [&](const conf& c, flv& g, const trial_budget&) { return f(c, g); };
	return line_search<StrictArmijo>(evaluate, x, f0, p, pg, false, false, false, trial, gradient,
	                                 energy, evalcount, max_evals, last_trial);
}

inline void set_diagonal(flmat& m, fl x) {
	VINA_FOR(i, m.dim())
		m(i, i) = x;
}

struct bfgs_result {
	fl energy;
	bool restore_coordinates;
};

// Fixed centroid and length scale for rigid-body steps in a single ligand.
struct bfgs_rigid_metric {
	vec centroid_offset;
	fl inverse_rotation_scale;

	void to_conformation_step(flv& step) const {
		const vec angle = inverse_rotation_scale * vec(step[3], step[4], step[5]);
		const vec shift = vec(step[0], step[1], step[2]) - cross_product(angle, centroid_offset);
		VINA_FOR(i, 3) {
			step[i] = shift[i];
			step[i + 3] = angle[i];
		}
	}

	void to_centroid_gradient(flv& gradient) const {
		const vec force(gradient[0], gradient[1], gradient[2]);
		const vec torque(gradient[3], gradient[4], gradient[5]);
		const vec scaled = inverse_rotation_scale * (torque - cross_product(centroid_offset, force));
		VINA_FOR(i, 3)
			gradient[i + 3] = scaled[i];
	}
};

// Each search or refinement loop owns a workspace for its fixed conformation
// layout. Every minimization starts with a fresh positive diagonal inverse Hessian.
class bfgs_workspace {
	conf trial, original;
	flv gradient, trial_gradient, direction, minus_hy;
	flmat h;

public:
	explicit bfgs_workspace(const conf_size& size)
		: trial(size), original(size), gradient(size.num_degrees_of_freedom()),
		  trial_gradient(gradient.size()), direction(gradient.size()),
		  minus_hy(gradient.size()), h(gradient.size()) {}

	template<bool StrictArmijo = false, typename F>
	bfgs_result minimize(F& f, conf& x, unsigned max_steps, int& evalcount,
	                     const flv* inverse_metric = nullptr, int max_evals = 0,
	                     const bfgs_rigid_metric* rigid_metric = nullptr, const bfgs_trial_limit& last_trial = {}) {
		auto trial = [&](const conf& c, flv& g, const trial_budget&) { return f(c, g); };
		return minimize<StrictArmijo>(f, trial, [](flv&) {}, x, max_steps, evalcount, false,
		                              inverse_metric, max_evals, rigid_metric, last_trial);
	}

	template<typename F, typename Project>
	bfgs_result minimize(F& f, const Project& project, conf& x, unsigned max_steps, int& evalcount) {
		auto trial = [&](const conf& c, flv& g, const trial_budget&) { return f(c, g); };
		return minimize(f, trial, project, x, max_steps, evalcount);
	}

	template<bool StrictArmijo = false, typename F, typename Trial, typename Project>
	bfgs_result minimize(F& f, Trial& evaluate_trial, const Project& project, conf& x, unsigned max_steps,
	                     int& evalcount, bool preserve_force_timing = false, const flv* inverse_metric = nullptr,
	                     int max_evals = 0, const bfgs_rigid_metric* rigid_metric = nullptr,
	                     const bfgs_trial_limit& last_trial = {}) {
		if (inverse_metric) {
			VINA_CHECK(StrictArmijo && inverse_metric->size() == h.dim());
			h.clear();
			VINA_FOR(i, h.dim()) {
				VINA_CHECK(std::isfinite((*inverse_metric)[i]) && (*inverse_metric)[i] > 0);
				h(i, i) = (*inverse_metric)[i];
			}
		}
		original = x;
		fl energy = f(x, gradient);
		project(gradient);
		++evalcount;
		const fl initial_energy = energy;
		if (StrictArmijo && (!std::isfinite(energy) ||
		    !std::all_of(gradient.begin(), gradient.end(), [](fl x) { return std::isfinite(x); }) ||
		    std::sqrt(scalar_product(gradient, gradient)) < 1e-5))
			return {energy, false};

		bool restore_coordinates = false;
		VINA_U_FOR(step, max_steps) {
			const bool starts_at_identity = step == 0 && !inverse_metric && std::fegetround() == FE_TONEAREST &&
			    std::all_of(gradient.begin(), gradient.end(), [](fl value) { return std::isfinite(value); });
			fl initial_gradient_sqr = 0;
			fl pg;
			if (starts_at_identity) {
				// The first inverse Hessian is the identity. Starting the
				// sum at +0 preserves the dense product's signed zero.
				VINA_FOR_IN(i, gradient) {
					const fl value = gradient[i];
					direction[i] = -(fl(0) + value);
#if defined(__FMA__)
					initial_gradient_sqr = bfgs_rounding_point(initial_gradient_sqr + sqr(value));
#else
					initial_gradient_sqr += sqr(value);
#endif
				}
				// Round-to-nearest is symmetric under negation. The
				// subtraction also preserves +0 when the norm vanishes.
				pg = fl(0) - initial_gradient_sqr;
			} else {
				if (step == 0 && !inverse_metric) {
					h.clear();
					set_diagonal(h, 1);
				}
				minus_mat_vec_product(h, gradient, direction);
				pg = scalar_product(direction, gradient);
			}
			const bool will_terminate = step + 1 == max_steps ||
				(!StrictArmijo && !(std::sqrt(starts_at_identity ? initial_gradient_sqr : scalar_product(gradient, gradient)) >= 1e-5));
			const flv* conformation_step = &direction;
			if (StrictArmijo && rigid_metric) {
				minus_hy = direction;
				rigid_metric->to_conformation_step(minus_hy);
				conformation_step = &minus_hy;
			}
			fl trial_energy = 0;
			const fl alpha = line_search<StrictArmijo>(evaluate_trial, x, energy, *conformation_step, pg, step == 0,
			                                           will_terminate, preserve_force_timing,
			                                           trial, trial_gradient, trial_energy, evalcount, max_evals, last_trial);
			if (alpha == 0) {
				restore_coordinates = true; // The model may reflect the last rejected trial.
				break;
			}
			energy = trial_energy;
			std::swap(x, trial);
			// The inverse Hessian is only used by subsequent steps.
			if (will_terminate) break;
			project(trial_gradient);
			if (StrictArmijo && !(std::sqrt(scalar_product(trial_gradient, trial_gradient)) >= 1e-5)) break;
			if (starts_at_identity) {
				h.clear();
				set_diagonal(h, 1);
			}
			gradient.swap(trial_gradient);
			// The previous gradient is now scratch until the next trial.
			flv& y = trial_gradient;
			VINA_FOR_IN(i, y)
				y[i] = gradient[i] - y[i];

			const fl yp = scalar_product(y, direction);
			const fl sy = alpha * yp;
			// Armijo decrease alone does not guarantee positive secant curvature.
			// Keep the current positive metric when the pair cannot update it.
			if (!std::isfinite(sy) || sy < epsilon_fl)
				continue;
			if (step == 0) {
				fl yy = scalar_product(y, y);
				if (inverse_metric) {
					yy = 0;
					VINA_FOR_IN(i, y) yy += y[i] * y[i] * (*inverse_metric)[i];
				}
				if (std::isfinite(yy) && yy > epsilon_fl) {
					const fl scale = sy / yy;
					if (std::isfinite(scale) && scale > 0) {
						if (inverse_metric) {
							// Preserve the relative geometric scales during the first
							// secant rescaling, rather than replacing D by identity.
							bool valid = true;
							VINA_FOR(i, h.dim()) {
								const fl value = scale * (*inverse_metric)[i];
								valid = valid && std::isfinite(value) && value > 0;
							}
							if (valid) VINA_FOR(i, h.dim()) h(i, i) = scale * (*inverse_metric)[i];
						} else set_diagonal(h, scale);
					}
				}
			}
			bfgs_update(h, direction, y, alpha, yp, minus_hy);
		}

		if (!(energy <= initial_energy)) { // also reverts when the comparison is unordered
			std::swap(x, original);
			return {initial_energy, true};
		}
		return {energy, restore_coordinates};
	}
};

#endif
