#ifndef VINA_ATOM_MOBILITY_H
#define VINA_ATOM_MOBILITY_H

#include "common.h"

// Each movable atom belongs to one consecutive rigid fragment. Its distances
// to that fragment's two axis atoms are fixed too. Inflexible atoms follow
// the movable atoms and form one fixed group.
class atom_mobility {
    struct fragment {
        sz end;
        sz axis_begin;
        sz axis_end;

        bool has_axis_atom(sz index) const {
            return index == axis_begin || index == axis_end;
        }
    };

    std::vector<fragment> fragments;
    std::vector<std::pair<sz, sz>> rotors;

public:
    explicit atom_mobility(sz movable = 0) : fragments(movable) {}

    void add_fragment(sz begin, sz end, sz axis_begin, sz axis_end) {
        std::fill(fragments.begin() + begin, fragments.begin() + end, fragment{end, axis_begin, axis_end});
        if (axis_begin != max_sz && axis_end != max_sz)
            rotors.emplace_back((std::min)(axis_begin, axis_end), (std::max)(axis_begin, axis_end));
    }

    void finish() {
        std::sort(rotors.begin(), rotors.end());
    }

    sz end_of_fragment(sz atom) const { return fragments[atom].end; }

    // The axis ends of a rotor are either in the same earlier fragment,
    // connected by that fragment's axis constraint, or both inflexible.
    bool variable(sz lower, sz upper) const {
        assert(lower < upper);
        if (lower >= fragments.size()) return false;
        const auto& first = fragments[lower];
        return upper >= first.end &&
               (upper < fragments.size() ? !fragments[upper].has_axis_atom(lower)
                                         : !first.has_axis_atom(upper));
    }

    const std::vector<std::pair<sz, sz>>& declared_rotors() const { return rotors; }

    bool rotor(sz lower, sz upper) const {
        assert(lower < upper);
        return std::binary_search(rotors.begin(), rotors.end(), std::make_pair(lower, upper));
    }
};

#endif
