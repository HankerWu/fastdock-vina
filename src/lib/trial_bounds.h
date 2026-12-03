#ifndef VINA_TRIAL_BOUNDS_H
#define VINA_TRIAL_BOUNDS_H

#include <cfenv>
#include <cfloat>

#if defined(__x86_64__)
#include <pmmintrin.h>
#endif

// Bound and score expressions must round at the same points.
#if defined(__x86_64__) && !defined(__FMA__) && !defined(__FAST_MATH__) && \
    __FINITE_MATH_ONLY__ == 0 && FLT_EVAL_METHOD == 0
constexpr bool trial_bounds_supported = true;
#else
constexpr bool trial_bounds_supported = false;
#endif

inline bool trial_bounds_sse_mode_supported() {
#if defined(__x86_64__)
	return trial_bounds_supported &&
	       (_mm_getcsr() & (_MM_ROUND_MASK | _MM_FLUSH_ZERO_MASK | _MM_DENORMALS_ZERO_MASK)) == 0;
#else
	return false;
#endif
}

inline bool trial_bounds_rounding_supported() {
	return trial_bounds_sse_mode_supported() && std::fegetround() == FE_TONEAREST;
}

#endif
