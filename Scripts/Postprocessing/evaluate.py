"""Write a run history as CSV or report mass errors or peak residuals for one stage."""

import argparse
import csv
import math
import sys
from pathlib import Path

CONSTRAINTS = ["ham1", "mom1_U0", "mom1_U1", "mom1_U2"]


def properties(path):
    records = path.read_text().split("# iteration =")[1:]
    if not records:
        raise ValueError(f"No iteration records in {path}")

    for record in records:
        iteration, *lines = record.splitlines()
        iteration = int(iteration)
        fields = {}
        for line in lines:
            key, sep, value = line.partition("=")
            if sep:
                fields[key.strip()] = value.strip()

        yield iteration, fields


def stellar_mass(fields, star, step):
    target = float(fields[star + "_baryonic_mass"])
    current = float(fields[star + "_baryonic_mass_current"])
    if target <= 0 or not math.isfinite(target) or not math.isfinite(current):
        raise ValueError(f"Invalid mass for {star} at iteration {step}")
    return target, 100 * (current / target - 1)


def masses(directory):
    print("iteration NS1_error_percent NS2_error_percent")
    for step, fields in properties(directory / "NSNS_properties.txt"):
        errors = [stellar_mass(fields, star, step)[1] for star in ("NS1", "NS2")]
        print(step, *(f"{error:.3f}" for error in errors))


def patch_rows(path, columns):
    with path.open() as stream:
        header = stream.readline().lstrip("#").split()
        for name in ["iteration", *columns]:
            if name not in header:
                raise ValueError(f"{path} is missing {name}")
        step_index = header.index("iteration")
        indices = [header.index(name) for name in columns]
        seen = set()
        for line_number, line in enumerate(stream, 2):
            row = line.split()
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"Incomplete row in {path} at line {line_number}")
            iteration = int(row[step_index])
            values = [float(row[i]) for i in indices]
            if iteration in seen or not all(map(math.isfinite, values)):
                raise ValueError(f"Duplicate iteration or nonfinite norm in {path} at iteration {iteration}")
            seen.add(iteration)
            yield iteration, values
        if not seen:
            raise ValueError(f"No data rows in {path}")


def patch_maxima(directory, columns, allow_patch_changes=False):
    files = sorted(directory.glob("*_0d.txt"))
    if not files:
        raise ValueError(f"No patch files in {directory}")
    norms = [key + "|Linf" for key in columns]
    counts = {}
    records = {}
    for path in files:
        patch = path.name[:-len("_0d.txt")]
        for step, values in patch_rows(path, norms):
            counts[step] = counts.get(step, 0) + 1
            maxima = records.setdefault(step, {})
            for key, value in zip(columns, values):
                if key not in maxima or value > maxima[key][0]:
                    maxima[key] = (value, [patch])
                elif value == maxima[key][0]:
                    maxima[key][1].append(patch)

    for step in sorted(records):
        if not allow_patch_changes and counts[step] != len(files):
            raise ValueError(f"Patch files missing iterations in {directory}. "
                             f"Only {counts[step]} of {len(files)} patches at iteration {step}")
        yield step, counts[step], records[step]


def peaks(directory):
    print("iteration patches ham1|Linf ham_patch psi_eq_residual|Linf psi_patch")
    for step, count, maxima in patch_maxima(directory, ["ham1", "psi_eq_residual"]):
        ham, ham_patches = maxima["ham1"]
        psi, psi_patches = maxima["psi_eq_residual"]
        print(step, count, ham, ",".join(ham_patches), psi, ",".join(psi_patches))


def stage_rows(directory, allow_patch_changes):
    stage = directory.parent.name
    grid = stage.rsplit("_", 2)[-2]
    project = stage.split("_")[0]
    if project not in ("SBH", "NSNS"):
        raise ValueError(f"Expected SBH or NSNS, found {project}")
    columns = CONSTRAINTS + (["psi_eq_residual"] if project == "NSNS" else [])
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
                target, error = stellar_mass(fields, star, step)
                row[star + "_target"] = target
                row[star + "_error_percent"] = error
                row[star + "_spin_z"] = float(fields[star + "_spin_z"])
        if step in rows:
            raise ValueError(f"Duplicate iteration {step} in {directory}")
        if any(isinstance(v, float) and not math.isfinite(v) for v in row.values()):
            raise ValueError(f"Invalid nonfinite value at iteration {step} in {directory}")
        rows[step] = row

    for step, count, maxima in patch_maxima(directory, columns, allow_patch_changes):
        if step not in rows:
            raise ValueError(f"No properties for iteration {step} in {directory}")
        rows[step]["patches"] = count
        for key, (value, _) in maxima.items():
            rows[step][key] = value
    for step, row in rows.items():
        if not row["patches"]:
            raise ValueError(f"Patch files missing iterations including {step} in {directory}")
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
    parser.add_argument("path", type=Path, help="NSNS or SBH run directory, or Diagnostics directory for reports")
    reports = parser.add_mutually_exclusive_group()
    reports.add_argument("--masses", dest="report", action="store_const", const=masses,
                         help="signed NSNS mass errors for one stage")
    reports.add_argument("--peaks", dest="report", action="store_const", const=peaks,
                         help="Hamiltonian and ψ maxima and patch names for one stage")
    parser.add_argument("--stage-local", action="store_true",
                        help="join increasing resolutions whose iteration numbers restart at zero")
    parser.add_argument("--allow-patch-changes", action="store_true",
                        help="include partial patch sets after verifying grid changes")
    args = parser.parse_args()
    if args.report and (args.stage_local or args.allow_patch_changes):
        parser.error("Stage reports do not accept run-level options")
    try:
        if args.report:
            args.report(args.path)
        else:
            rows = evaluate(args.path, args.allow_patch_changes, args.stage_local)
            writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    except (KeyError, ValueError, OSError) as error:
        parser.error(str(error))
