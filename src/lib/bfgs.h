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

template<typename F>
fl line_search(F& f, const conf& x, fl f0, const flv& p, fl pg, bool first_step,
               bool will_terminate, bool preserve_force_timing, conf& x_new, flv& g_new, fl& f1, int& evalcount) {
	const fl c0 = 0.0001;
	const unsigned max_trials = 10;
	const fl multiplier = 0.5;
	fl alpha = 1;

	VINA_U_FOR(trial, max_trials) {
		x_new.set_incremented(x, p, alpha);
		// Retain the last trial even if it fails. When later calls reuse the
		// model's forces, keep the original writes on the first and last trial.
		const bool last_trial = trial + 1 == max_trials;
		const bool energy_only_allowed = preserve_force_timing ? !last_trial && trial != 0 :
		    will_terminate || (!last_trial && (first_step || trial != 0));
		const trial_budget budget{f0, c0 * alpha * pg, energy_only_allowed, !last_trial && !preserve_force_timing};
		f1 = f(x_new, g_new, budget);
		evalcount++;
		if (f1 - f0 < budget.armijo_rhs)
			break;
		alpha *= multiplier;
	}
	// Upstream retains the last evaluated pose even after ten failed trials,
	// with alpha halved once more for the Hessian update.
	return alpha;
}

inline void set_diagonal(flmat& m, fl x) {
	VINA_FOR(i, m.dim())
		m(i, i) = x;
}

struct bfgs_result {
	fl energy;
	bool reverted;
};

// Each search or refinement loop owns a workspace for its fixed conformation
// layout. Every minimization starts with a fresh identity inverse Hessian.
class bfgs_workspace {
	conf trial, original;
	flv gradient, trial_gradient, direction, minus_hy;
	flmat h;

public:
	explicit bfgs_workspace(const conf_size& size)
		: trial(size), original(size), gradient(size.num_degrees_of_freedom()),
		  trial_gradient(gradient.size()), direction(gradient.size()),
		  minus_hy(gradient.size()), h(gradient.size()) {}

	template<typename F>
	bfgs_result minimize(F& f, conf& x, unsigned max_steps, int& evalcount) {
		return minimize(f, [](flv&) {}, x, max_steps, evalcount);
	}

	template<typename F, typename Project>
	bfgs_result minimize(F& f, const Project& project, conf& x, unsigned max_steps, int& evalcount) {
		auto evaluate_trial = [&](const conf& c, flv& g, const trial_budget&) { return f(c, g); };
		return minimize(f, evaluate_trial, project, x, max_steps, evalcount);
	}

	template<typename F, typename Trial, typename Project>
	bfgs_result minimize(F& f, Trial& evaluate_trial, const Project& project, conf& x,
	                     unsigned max_steps, int& evalcount, bool preserve_force_timing = false) {
		original = x;
		fl energy = f(x, gradient);
		project(gradient);
		++evalcount;
		const fl initial_energy = energy;
		VINA_U_FOR(step, max_steps) {
			const bool starts_at_identity = step == 0 && std::fegetround() == FE_TONEAREST &&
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
				if (step == 0) {
					h.clear();
					set_diagonal(h, 1);
				}
				minus_mat_vec_product(h, gradient, direction);
				pg = scalar_product(direction, gradient);
			}
			const bool will_terminate = step + 1 == max_steps ||
				!(std::sqrt(starts_at_identity ? initial_gradient_sqr : scalar_product(gradient, gradient)) >= 1e-5);
			fl trial_energy = 0;
			const fl alpha = line_search(evaluate_trial, x, energy, direction, pg, step == 0,
			                             will_terminate, preserve_force_timing, trial, trial_gradient, trial_energy, evalcount);
			energy = trial_energy;
			std::swap(x, trial);
			// The inverse Hessian is only used by subsequent steps.
			if (will_terminate) break;
			// Only the retained trial supplies a gradient to the next step.
			project(trial_gradient);
			gradient.swap(trial_gradient);
			// The previous gradient is now scratch until the next trial.
			flv& y = trial_gradient;
			VINA_FOR_IN(i, y)
				y[i] = gradient[i] - y[i];

			const fl yp = scalar_product(y, direction);
			if (step == 0) {
				h.clear();
				const fl yy = scalar_product(y, y);
				set_diagonal(h, std::abs(yy) > epsilon_fl ? alpha * yp / yy : 1);
			}
			bfgs_update(h, direction, y, alpha, yp, minus_hy);
		}

		if (!(energy <= initial_energy)) { // also reverts when the comparison is unordered
			std::swap(x, original);
			return {initial_energy, true};
		}
		return {energy, false};
	}
};

#endif
