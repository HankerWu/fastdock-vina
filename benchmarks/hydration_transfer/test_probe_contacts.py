"""Regression for orientation-dependent finite surface quadrature."""
from dataclasses import replace
import unittest

import numpy as np
from rdkit import Chem

from probe_contacts import Receptor, VDW, WATER_RADIUS, ligand_sites


class HydrationSurfaceTest(unittest.TestCase):
    def test_burial_follows_pose_and_is_invariant_to_ring_neighbor_order(self):
        ligand = np.array([[1.40, 0, 0], [.70, 1.21, 0], [-.70, 1.21, 0],
                           [-1.40, 0, 0], [-.70, -1.21, 0], [.70, -1.21, 0]])
        mol = Chem.MolFromSmiles("n1ccccc1")
        site, = ligand_sites(mol, {})
        radii = np.array([VDW[a.GetSymbol()]+WATER_RADIUS for a in mol.GetAtoms()])
        protein_atom = np.array([4.71, 1.27, -.39])

        def fraction(coords, carbon, ring_n):
            row = ("ATOM      1  CA  ALA A   1    "
                   + "".join(f"{value:8.3f}" for value in carbon)
                   + "  1.00  0.00     0.000 C")
            return Receptor(row).burial(ring_n, coords, radii)

        f = fraction(ligand, protein_atom, site)
        self.assertGreater(f, 0)
        self.assertLess(f, 1)
        rotation = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
        translation = np.array([10, -7, 2])
        for anchors in (site.frame_atoms, site.frame_atoms[::-1]):
            rotated = fraction(ligand @ rotation + translation,
                               protein_atom @ rotation + translation,
                               replace(site, frame_atoms=anchors))
            self.assertEqual(rotated, f)


if __name__ == "__main__":
    unittest.main()
