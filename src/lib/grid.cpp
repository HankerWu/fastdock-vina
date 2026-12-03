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

// Modified for FastDock Vina: validate imported lattices and share map serialization.

#include "grid.h"
#include "trial_bounds.h"

#include <cfenv>
#include <clocale>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <type_traits>

void grid::init(const grid_dims& gd) {
	m_data.resize(gd[0].n_voxels + 1, gd[1].n_voxels + 1, gd[2].n_voxels + 1); // number of sample points == n_voxels + 1
	init_geometry(gd);
}

void grid::init_geometry(const grid_dims& gd) {
	m_trial_minimum = -std::numeric_limits<fl>::infinity();
	m_trial_maximum = std::numeric_limits<fl>::infinity();
	m_init = vec(gd[0].begin, gd[1].begin, gd[2].begin);
	m_range = vec(gd[0].span(), gd[1].span(), gd[2].span());
	assert(m_range[0] > 0);
	assert(m_range[1] > 0);
	assert(m_range[2] > 0);
	m_dim_fl_minus_1 = vec(m_data.dim0() - 1, 
	                       m_data.dim1() - 1,
			               m_data.dim2() - 1);
	VINA_FOR(i, 3) {
		m_factor[i] = m_dim_fl_minus_1[i] / m_range[i];
		m_factor_inv[i] = 1 / m_factor[i];
	}
}

void grid::prepare_trial_range() {
	if (!trial_bounds_rounding_supported()) return;
	// Large or degenerate lattices keep the ordinary evaluation path.
	constexpr fl limit = 1e100;
	VINA_FOR(axis, 3) {
		if (!std::isfinite(m_init[axis]) || !(m_dim_fl_minus_1[axis] > 0) ||
		    !(m_factor[axis] > 0 && m_factor[axis] <= limit) ||
		    !(m_factor_inv[axis] > 0 && m_factor_inv[axis] <= limit))
			return;
	}
	fl minimum = 0;
	fl maximum = 0;
	for (fl sample : m_data) {
		if (!(std::abs(sample) <= limit)) return;
		minimum = (std::min)(minimum, sample);
		maximum = (std::max)(maximum, sample);
	}
	// The exact trilinear weights are nonnegative and sum to 1. Each
	// term passes through at most 3 complementary weights, 3 products
	// and 7 sums. The margin also covers underflow and adjustment of
	// the endpoints. Curl moves positive energies toward zero.
	const fl margin = (64 * epsilon_fl) * (std::max)({fl(1), -minimum, maximum});
	m_trial_minimum = minimum - margin;
	m_trial_maximum = maximum + margin;
}

bool grid::same_lattice(const grid& other) const {
	VINA_FOR(axis, 3)
		if (m_init[axis] != other.m_init[axis] || m_factor[axis] != other.m_factor[axis] ||
		    m_dim_fl_minus_1[axis] != other.m_dim_fl_minus_1[axis] ||
		    m_factor_inv[axis] != other.m_factor_inv[axis])
			return false;
	return true;
}

namespace {

std::runtime_error invalid_map(const path& filename, const char* reason) {
	return std::runtime_error("Invalid affinity map " + filename.string() + ": " + reason);
}

// Leaves the stream at the first sample.
grid_dims read_map_header(std::istream& input, const path& filename) {
	std::string line;
	for (int i = 0; i < 3; ++i) {
		if (!std::getline(input, line))
			throw invalid_map(filename, "incomplete header");
	}

	std::string label;
	fl spacing;
	if (!std::getline(input, line) ||
	    !(std::istringstream(line) >> label >> spacing) ||
	    label != "SPACING" || !(spacing > 0) || !std::isfinite(spacing))
		throw invalid_map(filename, "expected positive SPACING");

	if (!std::getline(input, line))
		throw invalid_map(filename, "missing NELEMENTS");
	std::istringstream counts(line);
	if (!(counts >> label) || label != "NELEMENTS")
		throw invalid_map(filename, "missing NELEMENTS");
	grid_dims dimensions;
	for (auto& axis : dimensions) {
		std::ptrdiff_t voxels;
		if (!(counts >> voxels) || voxels <= 0 || voxels % 2 != 0)
			throw invalid_map(filename, "NELEMENTS must contain three positive even counts");
		axis.n_voxels = voxels;
	}

	if (!std::getline(input, line))
		throw invalid_map(filename, "missing CENTER");
	std::istringstream centers(line);
	if (!(centers >> label) || label != "CENTER")
		throw invalid_map(filename, "missing CENTER");
	for (auto& axis : dimensions) {
		fl center;
		if (!(centers >> center))
			throw invalid_map(filename, "CENTER must contain three coordinates");
		const fl halfspan = axis.n_voxels * spacing / 2.0;
		axis.begin = center - halfspan;
		axis.end = center + halfspan;
		if (!std::isfinite(axis.begin) || !std::isfinite(axis.end) || !(axis.begin < axis.end))
			throw invalid_map(filename, "invalid grid bounds");
	}

	return dimensions;
}

// Decode complete lines in place. Only lines spanning a buffer boundary
// need temporary string storage.
class map_lines {
public:
	explicit map_lines(std::istream& input_) : input(input_) {}

	bool next(const char*& line, const char*& end) {
		partial.clear();
		for (;;) {
			if (cursor == limit) {
				input.read(buffer, sizeof(buffer));
				cursor = buffer;
				limit = buffer + input.gcount();
				if (cursor == limit) {
					if (partial.empty()) return false;
					line = partial.c_str();
					end = line + partial.size();
					return true;
				}
			}
			char* newline = static_cast<char*>(std::memchr(cursor, '\n', limit - cursor));
			if (newline) {
				if (partial.empty()) {
					line = cursor;
					*newline = '\0';
					end = newline;
				} else {
					partial.append(cursor, newline);
					line = partial.c_str();
					end = line + partial.size();
				}
				cursor = newline + 1;
				return true;
			}
			partial.append(cursor, limit);
			cursor = limit;
		}
	}

private:
	std::istream& input;
	char buffer[64 * 1024];
	char* cursor = buffer;
	char* limit = buffer;
	std::string partial;
};

bool map_whitespace(const char* begin, const char* end) {
	return std::all_of(begin, end, [](char c) {
		return c == ' ' || c == '\t' || c == '\r' || c == '\f' || c == '\v';
	});
}

// Both integers fit exactly in a double, so one division rounds the exact
// decimal ratio just as strtod does. Long decimals and other forms use strtod.
bool parse_plain_map_decimal(const char* line, const char* end, fl& sample) {
	static constexpr fl powers_of_ten[] = {
		1, 10, 100, 1000, 10000, 100000, 1000000, 10000000,
		100000000, 1000000000, 10000000000, 100000000000,
		1000000000000, 10000000000000, 100000000000000, 1000000000000000
	};
	if (line == end) return false;
	const bool negative = *line == '-';
	if (negative || *line == '+') ++line;

	std::uint64_t digits = 0;
	unsigned count = 0;
	const auto read_digits = [&] {
		while (line != end && *line >= '0' && *line <= '9') {
			if (++count == 16) return false;
			digits = digits * 10 + (*line++ - '0');
		}
		return true;
	};
	if (!read_digits()) return false;
	unsigned decimals = 0;
	if (line != end && *line == '.') {
		++line;
		const unsigned whole = count;
		if (!read_digits()) return false;
		decimals = count - whole;
	}
	if (!count || !map_whitespace(line, end)) return false;

	const fl numerator = static_cast<fl>(digits);
	sample = (negative ? -numerator : numerator) / powers_of_ten[decimals];
	return true;
}

} // namespace

grid_dims grid::read_map_dimensions(const path& filename) {
	ifile input(filename);
	return read_map_header(input, filename);
}

grid_dims grid::read_map(const path& filename, const grid_dims* reference) {
	ifile input(filename);
	const auto dimensions = read_map_header(input, filename);

	if (reference) {
		constexpr fl tolerance = 1e-6; // Angstrom, to allow header rounding
		VINA_FOR_IN(axis, dimensions) {
			const auto& expected = (*reference)[axis];
			const auto& actual = dimensions[axis];
			if (expected.n_voxels != actual.n_voxels ||
			    std::abs(expected.begin - actual.begin) > tolerance ||
			    std::abs(expected.end - actual.end) > tolerance)
				throw invalid_map(filename, "inconsistent grid lattice");
		}
	}

	if (input.eof())
		throw invalid_map(filename, "too few samples");
	const auto sample_start = input.tellg();
	if (sample_start != std::streampos(-1)) {
		const auto sample_end = input.rdbuf()->pubseekoff(0, std::ios::end, std::ios::in);
		if (sample_end != std::streampos(-1)) {
			input.seekg(sample_start);
			if (!input)
				throw invalid_map(filename, "read failed");
			const auto bytes = sample_end - sample_start;
			if (bytes <= 0)
				throw invalid_map(filename, "too few samples");
			// Each sample requires a character and a newline, except for
			// an optional final newline. Divide before multiplying dimensions.
			auto available_samples = bytes / 2 + bytes % 2;
			for (const auto& axis : dimensions)
				available_samples /= axis.n_voxels + 1;
			if (available_samples == 0)
				throw invalid_map(filename, "too few samples");
		}
	}

	const sz nx = dimensions[0].n_voxels + 1;
	const sz ny = dimensions[1].n_voxels + 1;
	const sz nz = dimensions[2].n_voxels + 1;
	const sz count = checked_multiply(nx, ny, nz);
	flv samples;
	samples.reserve(count);
	map_lines lines(input);
	const char* decimal_point = std::localeconv()->decimal_point;
	const bool plain_decimals = decimal_point[0] == '.' && decimal_point[1] == '\0' &&
	                            std::fegetround() == FE_TONEAREST;
	const char* line;
	const char* line_end;
	VINA_FOR(i, count) {
		if (!lines.next(line, line_end))
			throw invalid_map(filename, "too few samples");
		fl sample;
		if (!plain_decimals || !parse_plain_map_decimal(line, line_end, sample)) {
			char* number_end;
			sample = std::strtod(line, &number_end);
			if (number_end == line || !std::isfinite(sample) || !map_whitespace(number_end, line_end))
				throw invalid_map(filename, "expected one finite number per sample");
		}
		samples.push_back(sample);
	}
	while (lines.next(line, line_end))
		if (!map_whitespace(line, line_end))
			throw invalid_map(filename, "too many samples");
	if (input.bad())
		throw invalid_map(filename, "read failed");

	grid loaded;
	loaded.m_data = array3d<fl>(nx, ny, nz, std::move(samples));
	loaded.init_geometry(dimensions);
	*this = std::move(loaded);
	return dimensions;
}

void write_grid_maps(const map_output_files& files, const std::vector<path>& protected_paths,
                     const std::string& gpf_filename, const std::string& fld_filename,
                     const std::string& receptor_filename) {
	file_destinations destinations;
	for (const auto& file : files)
		if (!destinations.insert(file.first))
			throw std::runtime_error("Multiple affinity maps would write to " + file.first.string());

	for (const auto& name : protected_paths)
		if (destinations.contains(name))
			throw std::runtime_error("Affinity map output would overwrite a protected file: " + name.string());

	for (const auto& file : files)
		file.second->write_map(file.first, gpf_filename, fld_filename, receptor_filename);
}

void grid::write_map(const path& filename, const std::string& gpf_filename,
                     const std::string& fld_filename, const std::string& receptor_filename) const {
	const sz nx = m_data.dim0() - 1, ny = m_data.dim1() - 1, nz = m_data.dim2() - 1;
	if (nx % 2 || ny % 2 || nz % 2)
		throw std::runtime_error("Cannot write affinity maps with odd voxel counts. Use --force_even_voxels.");

	ofile out(filename);
	out << "GRID_PARAMETER_FILE " << gpf_filename << '\n'
	    << "GRID_DATA_FILE " << fld_filename << '\n'
	    << "MACROMOLECULE " << receptor_filename << '\n'
	    << "SPACING " << m_factor_inv[0] << '\n'
	    << "NELEMENTS " << nx << ' ' << ny << ' ' << nz << '\n'
	    << "CENTER " << m_init[0] + m_range[0] * 0.5 << ' '
	                 << m_init[1] + m_range[1] * 0.5 << ' '
	                 << m_init[2] + m_range[2] * 0.5 << '\n'
	    << std::setprecision(4);
	for (fl sample : m_data)
		out << sample << '\n';
	out.finish();
}

template<bool Derivatives>
inline grid::interpolation_point grid::locate(const vec& location, fl slope) const {
	interpolation_point point{};
	vec& s = point.fraction;
	s = elementwise_product(location - m_init, m_factor);
	vec miss(0, 0, 0);
	auto& region = point.region;
	boost::array<sz, 3> a;

	VINA_FOR(i, 3) {
		if(s[i] < 0) {
			miss[i] = -s[i];
			if (Derivatives) region[i] = -1;
			a[i] = 0; 
			s[i] = 0;
		}       
		else if(s[i] >= m_dim_fl_minus_1[i]) {
			miss[i] = s[i] - m_dim_fl_minus_1[i];
			if (Derivatives) region[i] = 1;
			assert(m_data.dim(i) >= 2);
			a[i] = m_data.dim(i) -  2; 
			s[i] = 1;
		}
		else {
			if (Derivatives) region[i] = 0;
			// A valid grid index fits the signed difference type of the storage.
			const auto index = static_cast<std::ptrdiff_t>(s[i]);
			a[i] = index;
			s[i] -= index;
		}
		assert(s[i] >= 0);
		assert(s[i] <= 1);
		assert(a[i] >= 0);
		assert(a[i]+1 < m_data.dim(i));
	}
	point.offset = a[0] + m_data.dim0() * (a[1] + m_data.dim1() * a[2]);
	point.penalty = slope * (miss * m_factor_inv);
	assert(point.penalty > -epsilon_fl);
	return point;
}

template<bool Derivatives>
inline fl grid::interpolate(const interpolation_point& point, fl slope, fl v, vec* deriv) const {
	// Samples are stored x-fastest.
	const sz row = m_data.dim0();
	const fl* lower = &*(m_data.begin() + point.offset);
	const fl* upper = lower + row * m_data.dim1();
	// Corners differing only in x are consecutive. Each lane retains
	// the original sequence of products and the final sums stay ordered.
	typedef fl corner_pair __attribute__((vector_size(16)));
	const auto load_pair = [](const fl* samples) {
		corner_pair pair;
		std::memcpy(&pair, samples, sizeof(pair));
		return pair;
	};
	const corner_pair f00 = load_pair(lower);
	const corner_pair f10 = load_pair(lower + row);
	const corner_pair f01 = load_pair(upper);
	const corner_pair f11 = load_pair(upper + row);

	const fl x = point.fraction[0], y = point.fraction[1], z = point.fraction[2];
	const fl mx = 1 - x, my = 1 - y, mz = 1 - z;
	const corner_pair wx{mx, x}, wy{y, y}, wmy{my, my};

	const auto sum_rows = [mz, z](corner_pair row00, corner_pair row10,
	                              corner_pair row01, corner_pair row11) {
#if defined(__x86_64__) && !defined(__FMA__)
		const corner_pair wmz{mz, mz}, wz{z, z};
		const corner_pair lo00 = row00 * wmz, lo10 = row10 * wmz;
		const corner_pair hi01 = row01 * wz,  hi11 = row11 * wz;
		return lo00[0] + lo00[1] + lo10[0] + lo10[1] +
		       hi01[0] + hi01[1] + hi11[0] + hi11[1];
#else
		// Keep the scalar multiply-add expressions on targets that may fuse them.
		return row00[0] * mz + row00[1] * mz + row10[0] * mz + row10[1] * mz +
		       row01[0] * z  + row01[1] * z  + row11[0] * z  + row11[1] * z;
#endif
	};

	const corner_pair x00 = f00 * wx, x10 = f10 * wx;
	const corner_pair x01 = f01 * wx, x11 = f11 * wx;
	const corner_pair xy00 = x00 * wmy, xy10 = x10 * wy;
	const corner_pair xy01 = x01 * wmy, xy11 = x11 * wy;
	fl f = sum_rows(xy00, xy10, xy01, xy11);
	if (Derivatives) {
		const corner_pair signs{-1, 1};
		const fl x_g = sum_rows((f00 * signs) * wmy, (f10 * signs) * wy,
		                        (f01 * signs) * wmy, (f11 * signs) * wy);
		const fl y_g = sum_rows(-x00, x10, -x01, x11);
		const fl z_g = -xy00[0] - xy00[1] - xy10[0] - xy10[1] +
		                xy01[0] + xy01[1] + xy11[0] + xy11[1];
		vec gradient(x_g, y_g, z_g);
		curl(f, gradient, v);
		VINA_FOR(i, 3) {
			const int region = point.region[i];
			const fl gradient_inside = region == 0 ? gradient[i] : 0;
			(*deriv)[i] = m_factor[i] * gradient_inside + slope * region;
		}
	} else {
		curl(f, v);
	}
	return f + point.penalty;
}

// Keep the original scalar expression tree where multiply-adds can fuse.
fl grid::evaluate_reference(const vec& location, fl slope, fl v, vec* deriv) const {
#if defined(__FMA__)
	vec s  = elementwise_product(location - m_init, m_factor);

	vec miss(0, 0, 0);
	boost::array<int, 3> region;
	boost::array<sz, 3> a;

	VINA_FOR(i, 3) {
		if (s[i] < 0) {
			miss[i] = -s[i];
			region[i] = -1;
			a[i] = 0;
			s[i] = 0;
		}
		else if (s[i] >= m_dim_fl_minus_1[i]) {
			miss[i] = s[i] - m_dim_fl_minus_1[i];
			region[i] = 1;
			assert(m_data.dim(i) >= 2);
			a[i] = m_data.dim(i) - 2;
			s[i] = 1;
		}
		else {
			region[i] = 0;
			a[i] = sz(s[i]);
			s[i] -= a[i];
		}
		assert(s[i] >= 0);
		assert(s[i] <= 1);
		assert(a[i] >= 0);
		assert(a[i] + 1 < m_data.dim(i));
	}
	const fl penalty = slope * (miss * m_factor_inv);
	assert(penalty > -epsilon_fl);

	const sz x0 = a[0];
	const sz y0 = a[1];
	const sz z0 = a[2];

	const sz x1 = x0 + 1;
	const sz y1 = y0 + 1;
	const sz z1 = z0 + 1;

	const fl f000 = m_data(x0, y0, z0);
	const fl f100 = m_data(x1, y0, z0);
	const fl f010 = m_data(x0, y1, z0);
	const fl f110 = m_data(x1, y1, z0);
	const fl f001 = m_data(x0, y0, z1);
	const fl f101 = m_data(x1, y0, z1);
	const fl f011 = m_data(x0, y1, z1);
	const fl f111 = m_data(x1, y1, z1);

	const fl x = s[0], y = s[1], z = s[2];

	const fl mx = 1 - x, my = 1 - y, mz = 1 - z;

	fl f =
		f000 *  mx * my * mz  +
		f100 *   x * my * mz  +
		f010 *  mx *  y * mz  +
		f110 *   x *  y * mz  +
		f001 *  mx * my *  z  +
		f101 *   x * my *  z  +
		f011 *  mx *  y *  z  +
		f111 *   x *  y *  z;

	if (deriv) {
		const fl x_g =
			f000 * (-1)* my * mz  +
			f100 *   1 * my * mz  +
			f010 * (-1)*  y * mz  +
			f110 *   1 *  y * mz  +
			f001 * (-1)* my *  z  +
			f101 *   1 * my *  z  +
			f011 * (-1)*  y *  z  +
			f111 *   1 *  y *  z;

		const fl y_g =
			f000 *  mx *(-1)* mz  +
			f100 *   x *(-1)* mz  +
			f010 *  mx *  1 * mz  +
			f110 *   x *  1 * mz  +
			f001 *  mx *(-1)*  z  +
			f101 *   x *(-1)*  z  +
			f011 *  mx *  1 *  z  +
			f111 *   x *  1 *  z;

		const fl z_g =
			f000 *  mx * my *(-1) +
			f100 *   x * my *(-1) +
			f010 *  mx *  y *(-1) +
			f110 *   x *  y *(-1) +
			f001 *  mx * my *  1  +
			f101 *   x * my *  1  +
			f011 *  mx *  y *  1  +
			f111 *   x *  y *  1;

		vec gradient(x_g, y_g, z_g);
		curl(f, gradient, v);
		vec gradient_everywhere;

		VINA_FOR(i, 3) {
			gradient_everywhere[i] = ((region[i] == 0) ? gradient[i] : 0);
			(*deriv)[i] = m_factor[i] * gradient_everywhere[i] + slope * region[i];
		}

		return f + penalty;
	}
	else {
		curl(f, v);
		return f + penalty;
	}
#else
	return deriv ? evaluate_derivative(location, slope, v, *deriv)
	             : interpolate<false>(locate<false>(location, slope), slope, v, nullptr);
#endif
}

fl grid::evaluate_derivative(const vec& location, fl slope, fl v, vec& deriv) const {
#if defined(__FMA__)
	// A generic cache object can be linked to an FMA grid object.
	return evaluate_reference(location, slope, v, &deriv);
#else
	return interpolate<true>(locate<true>(location, slope), slope, v, &deriv);
#endif
}

std::vector<grid::channel_vertex> grid::interleave_channels(const grid& electrostatic, const grid& desolvation) {
	std::vector<channel_vertex> samples;
#if defined(__x86_64__) && !defined(__FMA__)
	const auto& e = electrostatic.m_data;
	const auto& d = desolvation.m_data;
	samples.reserve(e.end() - e.begin());
	auto desolvation_sample = d.begin();
	for (fl electrostatic_sample : e)
		samples.push_back({electrostatic_sample, *desolvation_sample++});
#endif
	return samples;
}

#if defined(__x86_64__) && !defined(__FMA__)
template<bool Derivatives>
inline std::array<fl, 2> grid::interpolate_channels(const grid& desolvation, const channel_vertex* samples,
                                                   const interpolation_point& point, fl slope, fl v,
                                                   vec* gradients) const {
	// Each load contains both channels of one vertex. For either lane the
	// products and sums follow the same order as the single-map interpolator.
	typedef fl channel_pair __attribute__((vector_size(16)));
	const auto load = [](const channel_vertex* vertex) {
		channel_pair pair;
		std::memcpy(&pair, vertex, sizeof(pair));
		return pair;
	};
	const auto both = [](fl value) { return channel_pair{value, value}; };
	const auto row = m_data.dim0();
	const auto* lower = samples + point.offset;
	const auto* upper = lower + row * m_data.dim1();
	const channel_pair f000 = load(lower),       f100 = load(lower + 1);
	const channel_pair f010 = load(lower + row), f110 = load(lower + row + 1);
	const channel_pair f001 = load(upper),       f101 = load(upper + 1);
	const channel_pair f011 = load(upper + row), f111 = load(upper + row + 1);

	const fl x = point.fraction[0], y = point.fraction[1], z = point.fraction[2];
	const auto wx = both(x), wy = both(y), wz = both(z);
	const auto mx = both(1 - x), my = both(1 - y), mz = both(1 - z);
	const auto sum_rows = [mz, wz](channel_pair a, channel_pair b, channel_pair c, channel_pair d,
	                               channel_pair e, channel_pair f, channel_pair g, channel_pair h) {
		return a * mz + b * mz + c * mz + d * mz + e * wz + f * wz + g * wz + h * wz;
	};

	const auto x000 = f000 * mx, x100 = f100 * wx, x010 = f010 * mx, x110 = f110 * wx;
	const auto x001 = f001 * mx, x101 = f101 * wx, x011 = f011 * mx, x111 = f111 * wx;
	const auto xy000 = x000 * my, xy100 = x100 * my, xy010 = x010 * wy, xy110 = x110 * wy;
	const auto xy001 = x001 * my, xy101 = x101 * my, xy011 = x011 * wy, xy111 = x111 * wy;
	const auto energies = sum_rows(xy000, xy100, xy010, xy110, xy001, xy101, xy011, xy111);
	fl electrostatic_energy = energies[0];
	fl desolvation_energy = energies[1];
	if (Derivatives) {
		const auto neg = both(-1), pos = both(1);
		const auto dx = sum_rows((f000 * neg) * my, (f100 * pos) * my, (f010 * neg) * wy, (f110 * pos) * wy,
		                         (f001 * neg) * my, (f101 * pos) * my, (f011 * neg) * wy, (f111 * pos) * wy);
		// Flip the sign before multiplying by the z weight. GCC otherwise
		// sometimes rounds the positive product before subtracting it.
		const auto negate_before_multiplying = [](channel_pair value) {
			using lane_bits = std::uint64_t __attribute__((vector_size(16)));
			constexpr std::uint64_t sign = std::uint64_t{1} << 63;
			lane_bits bits;
			std::memcpy(&bits, &value, sizeof(bits));
			bits ^= lane_bits{sign, sign};
			std::memcpy(&value, &bits, sizeof(value));
			return value;
		};
		const auto dy = sum_rows(negate_before_multiplying(x000), negate_before_multiplying(x100), x010, x110,
		                         negate_before_multiplying(x001), negate_before_multiplying(x101), x011, x111);
		const auto dz = -xy000 - xy100 - xy010 - xy110 + xy001 + xy101 + xy011 + xy111;
		vec electrostatic_gradient(dx[0], dy[0], dz[0]);
		vec desolvation_gradient(dx[1], dy[1], dz[1]);
		curl(electrostatic_energy, electrostatic_gradient, v);
		curl(desolvation_energy, desolvation_gradient, v);
		VINA_FOR(i, 3) {
			const int region = point.region[i];
			const fl electrostatic_inside = region == 0 ? electrostatic_gradient[i] : 0;
			const fl desolvation_inside = region == 0 ? desolvation_gradient[i] : 0;
			gradients[0][i] = m_factor[i] * electrostatic_inside + slope * region;
			gradients[1][i] = desolvation.m_factor[i] * desolvation_inside + slope * region;
		}
	} else {
		curl(electrostatic_energy, v);
		curl(desolvation_energy, v);
	}
	return {{electrostatic_energy + point.penalty, desolvation_energy + point.penalty}};
}
#endif

std::array<fl, 3> grid::evaluate_channels(const grid& electrostatic, const grid& desolvation,
                                         const channel_vertex* samples,
                                         const vec& location, fl slope, fl v, vec* gradients) const {
#if defined(__FMA__)
	return {{evaluate_reference(location, slope, v, gradients),
	         electrostatic.evaluate_reference(location, slope, v, gradients ? gradients + 1 : nullptr),
	         desolvation.evaluate_reference(location, slope, v, gradients ? gradients + 2 : nullptr)}};
#else
	const auto evaluate = [&](auto derivative_tag) {
		constexpr bool derivatives = decltype(derivative_tag)::value;
		const auto point = locate<derivatives>(location, slope);
#if defined(__x86_64__) && !defined(__FMA__)
		const fl atom_energy = interpolate<derivatives>(point, slope, v, gradients);
		const auto paired = electrostatic.interpolate_channels<derivatives>(desolvation, samples, point, slope, v,
		                                                                    derivatives ? gradients + 1 : nullptr);
		return std::array<fl, 3>{{atom_energy, paired[0], paired[1]}};
#else
		return std::array<fl, 3>{{
			interpolate<derivatives>(point, slope, v, gradients),
			electrostatic.interpolate<derivatives>(point, slope, v, derivatives ? gradients + 1 : nullptr),
			desolvation.interpolate<derivatives>(point, slope, v, derivatives ? gradients + 2 : nullptr)
		}};
#endif
	};
	return gradients ? evaluate(std::true_type{}) : evaluate(std::false_type{});
#endif
}
