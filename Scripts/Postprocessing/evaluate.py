"""Summarize Elliptica histories in chronological order."""

import argparse
import csv
import math
import sys
from pathlib import Path

from diagnostics import patch_rows, properties

CONSTRAINTS = ["ham1", "mom1_U0", "mom1_U1", "mom1_U2"]


def stage_rows(directory, allow_patch_changes):
    stage = directory.parent.name
    grid = stage.rsplit("_", 2)[-2]
    project = stage.split("_")[0]
    if project not in ("SBH", "NSNS"):
        raise ValueError(f"Expected SBH or NSNS, found {project}")
    columns = CONSTRAINTS + (["psi_eq_residual"] if project == "NSNS" else [])
    files = sorted(directory.glob("*_0d.txt"))
    if not files:
        raise ValueError(f"No patch files in {directory}")
    rows = {}
    for step, fields in properties(directory / f"{project}_properties.txt"):
        row = dict(grid=grid, iteration=step, patches=0)
        if project == "SBH":
            row["ADM_mass"] = float(fields["SBH_adm_mass"])
            row["irreducible_mass"] = float(fields["BH_irreducible_mass"])
        else:
            for name in ("ADM_mass", "Komar_mass", "Virial_error", "angular_velocity"):
                row[name] = float(fields["NSNS_" + name])
            row["P_ADM"] = math.sqrt(sum(float(fields[f"NSNS_P{axis}_ADM"])**2 for axis in "xyz"))
            for star in ("NS1", "NS2"):
                target = float(fields[star + "_baryonic_mass"])
                current = float(fields[star + "_baryonic_mass_current"])
                if target <= 0:
                    raise ValueError(f"Invalid mass target for {star} at iteration {step}")
                row[star + "_target"] = target
                row[star + "_error_percent"] = 100 * (current / target - 1)
                row[star + "_spin_z"] = float(fields[star + "_spin_z"])
        if step in rows:
            raise ValueError(f"Duplicate iteration {step} in {directory}")
        if any(isinstance(v, float) and not math.isfinite(v) for v in row.values()):
            raise ValueError(f"Invalid nonfinite value at iteration {step} in {directory}")
        rows[step] = row

    for path in files:
        seen = set()
        for step, values in patch_rows(path, [name + "|Linf" for name in columns]):
            if step not in rows:
                raise ValueError(f"{path} has no properties for iteration {step}")
            seen.add(step)
            row = rows[step]
            row["patches"] += 1
            for key, value in zip(columns, values):
                row[key] = max(row.get(key, 0), value)
        if not allow_patch_changes and seen != rows.keys():
            raise ValueError(f"{path} missing iterations {sorted(rows.keys() - seen)}")
    for step, row in rows.items():
        if not row["patches"]:
            raise ValueError(f"No patch data for iteration {step}")
    return list(rows.values())


def evaluate(run, allow_patch_changes=False, stage_local=False):
    folders = sorted(run.glob("*/Diagnostics_*"))
    if not folders:
        raise ValueError(f"No stage diagnostics in {run}")
    rows = []
    previous_grid = None
    if stage_local:
        def grid_size(folder):
            label = folder.parent.name.rsplit("_", 2)[-2]
            return tuple(int(n) for n in label.split("x"))

        folders.sort(key=grid_size)

    for folder in folders:
        stage = stage_rows(folder, allow_patch_changes)
        if stage_local:
            grid = grid_size(folder)
            if grid == previous_grid or (previous_grid and any(a < b for a, b in zip(grid, previous_grid))):
                raise ValueError("Stage-local numbering requires distinct, increasing grid sizes")
            previous_grid = grid
            for local, row in enumerate(stage):
                if row["iteration"] != local:
                    raise ValueError(f"Iterations must start at zero and be consecutive in {folder}")
                row["local_iteration"] = local
                row["iteration"] = len(rows) + local
        rows.extend(stage)

    seen = set()
    for row in rows:
        step = row["iteration"]
        if step in seen:
            raise ValueError(f"Ambiguous iteration {step} across stages in {run}")
        seen.add(step)
        if row.keys() != rows[0].keys():
            raise ValueError("Mixed projects in one run")
    return sorted(rows, key=lambda row: row["iteration"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="NSNS or SBH run directory containing resolution folders")
    parser.add_argument("--stage-local", action="store_true",
                        help="join increasing resolutions whose iteration numbers restart at zero")
    parser.add_argument("--allow-patch-changes", action="store_true",
                        help="include partial patch sets after verifying grid changes")
    args = parser.parse_args()
    try:
        rows = evaluate(args.run, args.allow_patch_changes, args.stage_local)
    except (KeyError, ValueError, OSError) as error:
        parser.error(str(error))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
