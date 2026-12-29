#include "coords.h"

#include <iostream>
#include <utility>

static output_type pose(fl energy, fl x) {
    output_type value(conf{}, energy);
    value.coords.emplace_back(x, 0, 0);
    return value;
}

static bool matches(const output_container& a, const output_container& b) {
    if (a.size() != b.size()) return false;
    VINA_FOR_IN(i, a)
        if (a[i].e != b[i].e || a[i].coords[0][0] != b[i].coords[0][0])
            return false;
    return true;
}

int main() {
    output_container tied;
    for (int i = 0; i < 24; ++i)
        tied.push_back(new output_type(pose(-1, 3 * i)));
    tied.sort();
    // Pro preserves the order of equal-energy residents after a rejected arrival.
    const output_container expected(tied);
    auto rejected = pose(-1, 10);
    add_to_output_container(tied, rejected, 1, tied.size());
    if (!matches(tied, expected)) return 1;

    output_container sorted;
    add_to_output_container(sorted, pose(-4, 0), 1, 2);
    add_to_output_container(sorted, pose(-2, 3), 1, 2);
    add_to_output_container(sorted, pose(-3, 0.5), 1, 2);  // Similar to the better pose.
    if (sorted.size() != 2 || sorted.back().e != -2) return 1;
    add_to_output_container(sorted, pose(-3, 6), 1, 2);    // Replaces the worst pose.
    add_to_output_container(sorted, pose(-5, 6.5), 1, 2);  // Replaces its closest pose.
    if (sorted.size() != 2 || sorted[0].e != -5 || sorted[0].coords[0][0] != 6.5 ||
        sorted[1].e != -4 || sorted[1].coords[0][0] != 0)
        return 1;

    const vecv query(24, vec(0, 0, 0));
    output_container distances;
    for (int i = 0; i < 4; ++i) {
        auto* value = new output_type(conf{}, 0);
        value->coords = query;
        distances.push_back(value);
    }
    distances[0].coords[0][0] = 3;
    distances[1].coords[0][0] = 3;
    distances[1].coords[23][0] = 1; // The first block ties, but the pose is farther.
    distances[2].coords[23][0] = 3; // Same full distance. The first pose must win.
    distances[3].coords[23][0] = 2; // A closer pose with the difference in the last block.
    auto closest = find_closest(query, distances);
    if (closest.first != 3 || closest.second != rmsd_upper_bound(query, distances[3].coords))
        return 1;
    distances.pop_back();
    closest = find_closest(query, distances);
    if (closest.first != 0 || closest.second != rmsd_upper_bound(query, distances[0].coords))
        return 1;

    std::cout << "Pose archive preserves ties, prunes farther poses and moves selected poses\n";
}
