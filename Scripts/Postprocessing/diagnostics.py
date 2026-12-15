"""Read Elliptica text diagnostics from one resolution stage."""

import argparse
import math
from pathlib import Path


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


def masses(directory):
    print("iteration NS1_error_percent NS2_error_percent")
    for iteration, fields in properties(directory / "NSNS_properties.txt"):
        errors = []
        for star in ("NS1", "NS2"):
            key = star + "_baryonic_mass"
            try:
                target = float(fields[key])
                current = float(fields[key + "_current"])
                if target <= 0 or not math.isfinite(target) or not math.isfinite(current):
                    raise ValueError
            except (KeyError, ValueError):
                raise ValueError(f"Missing or invalid {star} mass at iteration {iteration}")
            errors.append(f"{100 * (current / target - 1):.3f}")
        print(iteration, *errors)


def patch_rows(path, columns):
    with path.open() as stream:
        header = stream.readline().lstrip("#").split()
        for name in ["iteration", *columns]:
            if name not in header:
                raise ValueError(f"{path} is missing {name}")
        indices = [header.index(name) for name in columns]
        seen = set()
        for line_number, line in enumerate(stream, 2):
            row = line.split()
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"Incomplete row in {path} at line {line_number}")
            iteration = int(row[header.index("iteration")])
            values = [float(row[i]) for i in indices]
            if iteration in seen or not all(map(math.isfinite, values)):
                raise ValueError(f"Duplicate iteration or nonfinite norm in {path} at iteration {iteration}")
            seen.add(iteration)
            yield iteration, values
        if not seen:
            raise ValueError(f"No data rows in {path}")


def patch(path):
    columns = ["ham1|Linf", "ham1|L2", "psi_eq_residual|Linf"]
    print("iteration", *columns)
    for iteration, values in patch_rows(path, columns):
        print(iteration, *values)


def peaks(directory):
    files = sorted(directory.glob("*_0d.txt"))
    if not files:
        raise ValueError(f"No *_0d.txt files in {directory}")

    records = {}
    for path in files:
        name = path.name[:-len("_0d.txt")]
        for iteration, values in patch_rows(path, ["ham1|Linf", "psi_eq_residual|Linf"]):
            records.setdefault(iteration, {})[name] = values

    print("iteration patches ham1|Linf ham_patch psi_eq_residual|Linf psi_patch")
    for iteration, rows in sorted(records.items()):
        if len(rows) != len(files):
            raise ValueError(f"Only {len(rows)} of {len(files)} patches at iteration {iteration}")
        result = [iteration, len(rows)]
        for column in (0, 1):
            peak = max(values[column] for values in rows.values())
            names = [name for name, values in rows.items() if values[column] == peak]
            result.extend([peak, ",".join(names)])
        print(*result)


if __name__ == "__main__":
    commands = {"masses": masses, "patch": patch, "peaks": peaks}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=commands,
                        help="masses for NSNS mass errors, patch for one patch, peaks for grid maxima")
    parser.add_argument("path", type=Path, help="Diagnostics directory, or one *_0d.txt file for patch")
    args = parser.parse_args()
    try:
        commands[args.mode](args.path)
    except (OSError, ValueError) as error:
        parser.error(str(error))
