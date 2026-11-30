"""Exact finite-site CHARMM water field for the archived nonperiodic wet system."""

from gzip import open as gzip_open
from xml.etree import ElementTree

import numpy as np
from scipy.spatial import cKDTree

RT = 0.00831446261815324 * 298.15  # kJ/mol
COULOMB = 138.935457644382  # OpenMM, kJ nm mol^-1 e^-2


class WaterField:
    """Separate permanent wet-system interactions at fixed water atom positions.

    Inputs use native OpenMM ordering, length in nm, energy in kJ/mol.
    one_body includes all non-water atoms and intra-water bonded energy.
    couplings contains symmetric, off-diagonal water–water pair energies.
    """

    def __init__(self, xml_path, water_indices, wet_base):
        with gzip_open(xml_path) as stream:
            system = ElementTree.parse(stream).getroot()
        forces = {f.get("name"): f for f in system.find("Forces")}
        electro = forces["NonbondedForce"]
        lj = forces["LennardJones"]
        assert electro.get("rfDielectric") == "1"
        assert lj.get("energy") == "acoef(type1, type2)/r^12 - bcoef(type1, type2)/r^6;"
        assert electro.get("method") == lj.get("method") == "1"
        assert electro.get("dispersionCorrection") == lj.get("useLongRangeCorrection") == "0"
        assert lj.get("useSwitchingFunction") == "1"
        self.cutoff = float(electro.get("cutoff"))
        self.switch = float(lj.get("switchingDistance"))
        assert self.cutoff == float(lj.get("cutoff")) and self.switch < self.cutoff
        assert all(float(p.get("eps")) == 0 for p in electro.find("Particles"))
        self.q = np.array([float(p.get("q")) for p in electro.find("Particles")])
        self.kind = np.array([int(p.get("param1")) for p in lj.find("Particles")])
        self.acoef, self.bcoef = [
            np.array([float(v.get("v")) for v in fn.find("Values")]).reshape(
                int(fn.get("ysize")), int(fn.get("xsize"))
            )
            for fn in (lj.find(f"Functions/Function[@name='{name}']") for name in ("acoef", "bcoef"))
        ]
        np.testing.assert_array_equal(self.acoef, self.acoef.T)
        np.testing.assert_array_equal(self.bcoef, self.bcoef.T)
        self.water = np.asarray(water_indices).reshape(-1, 3)
        self.wet_base = wet_base
        self.site = np.full(len(wet_base), -1, dtype=int)
        self.site[self.water.ravel()] = np.arange(len(self.water)).repeat(3)
        self.solute = np.flatnonzero(self.site == -1)
        self.internal = np.zeros(len(self.water))
        # The present XML has no cross-water exclusions, bonds or angles.
        for force, records in ((electro, "Exceptions"), (lj, "Exclusions")):
            for row in force.find(records):
                a, b = self.site[[int(row.get(k)) for k in ("p1", "p2")]]
                if max(a, b) >= 0:
                    assert a == b
                    if records == "Exceptions":
                        assert float(row.get("q")) == float(row.get("eps")) == 0
        for row in forces["HarmonicBondForce"].find("Bonds"):
            p, q = (int(row.get(k)) for k in ("p1", "p2"))
            i, j = self.site[[p, q]]
            if max(i, j) >= 0:
                assert i == j
                dr = np.linalg.norm(wet_base[p] - wet_base[q]) - float(row.get("d"))
                self.internal[i] += 0.5 * float(row.get("k")) * dr**2
        for row in forces["HarmonicAngleForce"].find("Angles"):
            p, q, r = (int(row.get(k)) for k in ("p1", "p2", "p3"))
            i, j, k = self.site[[p, q, r]]
            if max(i, j, k) >= 0:
                assert i == j == k
                u, v = wet_base[[p, r]] - wet_base[q]
                cosine = u.dot(v) / (np.linalg.norm(u) * np.linalg.norm(v))
                delta = np.arccos(np.clip(cosine, -1, 1)) - float(row.get("a"))
                self.internal[i] += 0.5 * float(row.get("k")) * delta**2
        for name, tag in (("PeriodicTorsionForce", "Torsions"), ("CustomTorsionForce", "Torsions"),
                          ("CMAPTorsionForce", "Torsions"), ("LennardJones14", "Bonds")):
            for row in forces[name].find(tag):
                atoms = [int(v) for k, v in row.attrib.items() if k[0] in "pab" and k[1:].isdigit()]
                assert all(self.site[a] < 0 for a in atoms)
        p, q = np.triu_indices(self.water.size, k=1)
        a, b = self.water.ravel()[p], self.water.ravel()[q]
        dist = np.linalg.norm(wet_base[a] - wet_base[b], axis=1)
        keep = (self.site[a] != self.site[b]) & (dist < self.cutoff)
        a, b = a[keep], b[keep]
        self.water_pair_count = len(a)
        self.couplings = np.zeros((len(self.water), len(self.water)))
        np.add.at(self.couplings, (self.site[a], self.site[b]), self.pair(a, b, dist[keep]))
        self.couplings += self.couplings.T.copy()

    def pair(self, a, b, r):
        """Evaluate nonexcluded Coulomb and LJ pairs strictly inside the cutoff."""
        inv = 1 / r
        elec = COULOMB * self.q[a] * self.q[b] * (inv - 1 / self.cutoff)
        i, j = self.kind[a], self.kind[b]
        inv6 = inv**6
        lj = inv6 * (self.acoef[i, j] * inv6 - self.bcoef[i, j])
        t = np.clip((r - self.switch) / (self.cutoff - self.switch), 0, 1)
        return elec + lj * (1 + t**3 * (-10 + t * (15 - 6 * t)))

    def one_body(self, positions):
        np.testing.assert_array_equal(positions[self.water], self.wet_base[self.water])
        indices = self.water.ravel()
        pairs = cKDTree(positions[indices]).sparse_distance_matrix(
            cKDTree(positions[self.solute]), self.cutoff, output_type="ndarray"
        )
        a, b = indices[pairs["i"]], self.solute[pairs["j"]]
        h = np.bincount(self.site[a], self.pair(a, b, pairs["v"]), minlength=len(self.water))
        return h + self.internal, len(a)


class Occupancies:
    """Enumerate every labelled subset at its water number without sampling."""

    def __init__(self, couplings):
        self.n = len(couplings)
        self.steps = []
        counts = np.zeros(2**self.n, dtype=int)
        for i in range(self.n):
            masks = np.arange(2**i)
            increment = np.zeros(len(masks))
            for j in range(i):
                increment += ((masks >> j) & 1) * couplings[i, j]
            self.steps.append(increment)
            counts[2**i : 2**(i+1)] = counts[:2**i] + 1
        self.layers = [np.flatnonzero(counts == i) for i in range(self.n + 1)]

    def free_energies(self, dry_energy, h):
        energy = np.zeros(2**self.n)
        for i, increment in enumerate(self.steps):
            k = 2**i
            energy[k : 2*k] = energy[:k] + (h[i] + increment)
        free = []
        for ix in self.layers:
            e = energy[ix]
            minimum = e.min()
            free.append(dry_energy + minimum - RT * np.log(np.exp(-(e - minimum) / RT).sum()))
        return np.array(free)
