"""Independent native OpenMM partial-water systems and split-set partition check."""

import argparse
import copy
import csv
import gzip
import io
import json
import resource
import tarfile
import time
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import openmm
from openmm import unit
from scipy.special import logsumexp

RT = 0.00831446261815324 * 298.15


def rows(path):
    with (gzip.open(path,"rt") if path.suffix == ".gz" else path.open()) as f:
        return list(csv.DictReader(f))


def delete_waters(xml, removed):
    """Physically remove particles and their bonded/exclusion records in XML."""
    system = copy.deepcopy(xml)
    particles = system.find("Particles")
    retained = np.array([i for i in range(len(particles)) if i not in removed])
    remap = {p: i for i,p in enumerate(retained)}
    assert len(system.find("Constraints")) == 0
    for block in [particles, *system.findall("Forces/Force/Particles")]:
        for i, record in reversed(list(enumerate(block))):
            if i in removed:
                block.remove(record)
    for force in system.find("Forces"):
        for block in force:
            if block.tag not in ("Bonds","Angles","Torsions","Exclusions","Exceptions"):
                continue
            clean = []
            for row in block:
                keys = [k for k in row.attrib if k[0] in "pab" and k[1:].isdigit()]
                if any(int(row.get(k)) in removed for k in keys):
                    continue
                for k in keys:
                    row.set(k,str(remap[int(row.get(k))]))
                clean.append(row)
            block[:] = clean
    return openmm.XmlSerializer.deserialize(ElementTree.tostring(system, encoding="unicode")), retained


def split_layers(h, J):
    """Evaluate a direct dense bilinear form in a 9 × 10 site bipartition."""
    left = ((np.arange(512)[:,None] >> np.arange(9)) & 1).astype(float)
    right = ((np.arange(1024)[:,None] >> np.arange(10)) & 1).astype(float)
    x = left@h[:9] + np.einsum("bi,ij,bj->b",left,J[:9,:9],left)*0.5
    y = right@h[9:] + np.einsum("bi,ij,bj->b",right,J[9:,9:],right)*0.5
    e = x[:,None] + y + (left@J[:9,9:])@right.T
    n = left.sum(axis=1)[:,None] + right.sum(axis=1)
    return np.array([-RT*logsumexp(-e[n==i]/RT) for i in range(20)])


def verify(source, out):
    tick = time.process_time(), time.perf_counter()
    data = np.load(source/"prepared/inputs.npz")
    raw = rows(out/"poses.csv")
    ids = [r["id"] for r in raw]
    dry = np.array([float(r["dry_kJ_mol"]) for r in raw])
    rmsd = np.array([float(r["rmsd_A"]) for r in raw])
    expected = np.zeros((47,20))
    for row in rows(out/"rankings.csv.gz"):
        expected[int(row["pose"]),int(row["N"])] = float(row["F_kJ_mol"])
    h, J = np.zeros((47,19)), np.zeros((19,19))
    for row in rows(out/"solute_water.csv.gz"):
        h[int(row["pose"]),int(row["site"])] = float(row["h_kJ_mol"])
    for row in rows(out/"couplings.csv"):
        i,j,e = int(row["site_i"]),int(row["site_j"]),float(row["J_kJ_mol"])
        J[i,j] = J[j,i] = e
    split = np.array([offset+split_layers(hi,J) for offset,hi in zip(dry,h,strict=True)])
    np.testing.assert_allclose(split,expected,rtol=1e-12,atol=1e-8)
    np.testing.assert_array_equal(split.argsort(axis=0), expected.argsort(axis=0))
    # Posterior analytic certificate. A uniform convex combination of coefficient
    # vectors guarantees some individual competitor beats the tested pose at
    # each activity, even if no single pose dominates at every activity.
    winners = np.unique(split.argmin(axis=0))
    near = np.flatnonzero(rmsd < 2)
    bounds = {}
    for p in near:
        margin = RT*(logsumexp((split[p]-split[winners])/RT,axis=0)-np.log(len(winners)))
        bounds[int(p)] = float(margin.min())
    with tarfile.open(source/"raw.tar.xz") as archive:
        block = np.load(io.BytesIO(archive.extractfile("primary/joint-00-47.npz").read()))
    assert ids == block["ids"].tolist()
    xml = ElementTree.fromstring(gzip.decompress((source/"prepared/wet.xml.gz").read_bytes()))
    water = data["wet_water"].reshape(19,3)
    base = data["wet_base"]
    solute = np.delete(np.arange(len(base)), water.ravel())
    mobile = solute[block["mobile"]]
    masks = [0,1,1<<18,0x55555,(2**19-1)^(1<<9),2**19-1]
    checks = []
    for mask in masks:
        occupied = ((mask >> np.arange(19)) & 1).astype(bool)
        model, kept = delete_waters(xml,set(water[~occupied].ravel()))
        ctx = openmm.Context(model,openmm.VerletIntegrator(0.001),openmm.Platform.getPlatformByName("Reference"))
        reference, prediction = [], []
        for p,xyz in enumerate(block["coordinates"]):
            start = base.copy()
            start[-data["ligands"].shape[1]:] = data["ligands"][p]
            full = start.copy()
            full[mobile] = xyz
            restraint = 0.5*418.4*np.square((full-start)[data["wet_is_heavy"]]).sum()
            ctx.setPositions(full[kept])
            reference.append(ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
                unit.kilojoule_per_mole)+restraint)
            prediction.append(dry[p] + h[p,occupied].sum() + np.triu(J[occupied][:,occupied],1).sum())
        del ctx
        reference, prediction = np.asarray(reference), np.asarray(prediction)
        np.testing.assert_allclose(prediction, reference, rtol=1e-9, atol=2e-5)
        np.testing.assert_array_equal(prediction.argsort(), reference.argsort())
        residual = abs(reference-prediction)
        checks.append(dict(mask=mask, n=int(occupied.sum()), n_poses=47,
                max_abs_error_kJ_mol=float(residual.max()),
                winner_abs_error_kJ_mol=float(residual[np.argmin(reference)]),
                max_scaled_error=float((residual/np.maximum(1,abs(reference))).max())))
    result = dict(openmm=openmm.__version__,platform="Reference",whole_system_E=47*len(masks),G=0,
                  partial_and_endpoint_masks=checks,all_mask_ranks_identical=True,split_enum_masks=47*2**19,
                  all_20_layer_ranks_identical=True,max_split_scaled_error=float(
                  (abs(split-expected)/np.maximum(1,abs(expected))).max()),
                  convex_competitors=winners.tolist(),strict_lower_margin_kJ_mol=bounds)
    (out/"independent.json").write_text(json.dumps(result,indent=2)+"\n")
    (out/"independent_cost.json").write_text(json.dumps(dict(cpu_s=time.process_time()-tick[0],
                wall_s=time.perf_counter()-tick[1], peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
                indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    verify(**vars(parser.parse_args()))
