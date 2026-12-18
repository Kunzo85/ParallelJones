"""Convert protein C-alpha coordinates in a PDB file to ParallelJones input.

This module deliberately keeps PDB parsing and protein-specific preprocessing
separate from the Jones-polynomial implementation in ParJones.py.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import sys
from typing import Iterable, Sequence


@dataclass(frozen=True)
class CAlpha:
    model: int
    chain: str
    residue_number: int
    insertion_code: str
    residue_name: str
    xyz: tuple[float, float, float]

    @property
    def label(self) -> str:
        return f"{self.residue_number}{self.insertion_code}"


def read_c_alphas(pdb_path: Path) -> list[CAlpha]:
    """Read one representative CA atom per residue from a legacy PDB file.

    Blank alternate locations are preferred over alternate location A. Other
    alternate locations are ignored.
    """
    atoms: dict[tuple[int, str, int, str], CAlpha] = {}
    altlocs: dict[tuple[int, str, int, str], str] = {}
    order: list[tuple[int, str, int, str]] = []
    current_model = 1

    with pdb_path.open(encoding="utf-8", errors="replace") as pdb_file:
        for line in pdb_file:
            record = line[0:6].strip()
            if record == "MODEL":
                model_text = line[10:14].strip()
                current_model = int(model_text) if model_text else current_model + 1
                continue
            if record != "ATOM" or line[12:16].strip() != "CA":
                continue

            altloc = line[16].strip()
            if altloc not in ("", "A"):
                continue

            chain = line[21].strip() or "_"
            residue_number = int(line[22:26])
            insertion_code = line[26].strip()
            key = (current_model, chain, residue_number, insertion_code)

            # If both blank and A alternate locations occur, retain blank.
            if key in atoms and altlocs[key] == "":
                continue

            atom = CAlpha(
                model=current_model,
                chain=chain,
                residue_number=residue_number,
                insertion_code=insertion_code,
                residue_name=line[17:20].strip(),
                xyz=(float(line[30:38]), float(line[38:46]), float(line[46:54])),
            )
            if key not in atoms:
                order.append(key)
            atoms[key] = atom
            altlocs[key] = altloc

    if not atoms:
        raise ValueError(f"No C-alpha ATOM records found in {pdb_path}")
    return [atoms[key] for key in order]


def inspect_structure(atoms: Sequence[CAlpha]) -> str:
    lines: list[str] = []
    models = sorted({atom.model for atom in atoms})
    lines.append(f"models: {', '.join(map(str, models))}")
    for model in models:
        chains = sorted({atom.chain for atom in atoms if atom.model == model})
        for chain in chains:
            residues = [atom for atom in atoms if atom.model == model and atom.chain == chain]
            lines.append(
                f"model {model}, chain {chain}: {len(residues)} C-alpha atoms "
                f"({residues[0].label} {residues[0].residue_name} -> "
                f"{residues[-1].label} {residues[-1].residue_name})"
            )
    return "\n".join(lines)


def select_residues(
    atoms: Sequence[CAlpha],
    model: int,
    chain: str | None,
    start: int | None,
    end: int | None,
) -> list[CAlpha]:
    model_atoms = [atom for atom in atoms if atom.model == model]
    if not model_atoms:
        available = sorted({atom.model for atom in atoms})
        raise ValueError(f"Model {model} not found; available models: {available}")

    available_chains = sorted({atom.chain for atom in model_atoms})
    if chain is None:
        if len(available_chains) != 1:
            raise ValueError(
                "More than one chain is present; choose one with --chain. "
                f"Available chains: {available_chains}"
            )
        chain = available_chains[0]
    if chain not in available_chains:
        raise ValueError(f"Chain {chain!r} not found; available chains: {available_chains}")

    selected = [
        atom
        for atom in model_atoms
        if atom.chain == chain
        and (start is None or atom.residue_number >= start)
        and (end is None or atom.residue_number <= end)
    ]
    if not selected:
        raise ValueError("The model/chain/residue-range selection contains no C-alpha atoms")
    return selected


def warn_about_long_backbone_edges(residues: Sequence[CAlpha], threshold: float = 4.5) -> None:
    for left, right in zip(residues, residues[1:]):
        distance = math.dist(left.xyz, right.xyz)
        if distance > threshold:
            print(
                f"warning: {left.label}->{right.label} is {distance:.2f} angstrom; "
                "the selected chain may contain a missing-residue break",
                file=sys.stderr,
            )


def midpoint(left: Sequence[float], right: Sequence[float]) -> list[float]:
    return [(a + b) / 2.0 for a, b in zip(left, right)]


def residue_segments(residues: Sequence[CAlpha]) -> list[list[list[float]]]:
    """Cut a C-alpha chain at adjacent midpoints, as in Song et al."""
    if len(residues) < 2:
        raise ValueError("At least two C-alpha atoms are needed to define midpoint segments")

    coordinates = [list(atom.xyz) for atom in residues]
    cuts = [midpoint(left, right) for left, right in zip(coordinates, coordinates[1:])]
    segments: list[list[list[float]]] = []
    for index, coordinate in enumerate(coordinates):
        if index == 0:
            segments.append([coordinate, cuts[0]])
        elif index == len(coordinates) - 1:
            segments.append([cuts[-1], coordinate])
        else:
            segments.append([cuts[index - 1], coordinate, cuts[index]])
    return segments


def parse_facet_labels(value: str) -> list[str]:
    labels = [label.strip() for label in value.split(",") if label.strip()]
    if not labels:
        raise argparse.ArgumentTypeError("--facet requires comma-separated residue labels")
    return labels


def facet_curves(residues: Sequence[CAlpha], facet_labels: Iterable[str]) -> list[list[list[float]]]:
    """Turn selected residue segments into maximal connected polygonal curves."""
    label_to_index = {atom.label: index for index, atom in enumerate(residues)}
    labels = list(facet_labels)
    missing = [label for label in labels if label not in label_to_index]
    if missing:
        raise ValueError(f"Facet residues not found in the selected chain: {missing}")

    indices = sorted({label_to_index[label] for label in labels})
    segments = residue_segments(residues)
    runs: list[list[int]] = []
    for index in indices:
        if not runs or index != runs[-1][-1] + 1:
            runs.append([index])
        else:
            runs[-1].append(index)

    curves: list[list[list[float]]] = []
    for run in runs:
        curve = list(segments[run[0]])
        for index in run[1:]:
            curve.extend(segments[index][1:])
        curves.append(curve)
    return curves


def as_parjones_input(residues: Sequence[CAlpha], facet: Sequence[str] | None) -> list[list[list[float]]]:
    if facet is not None:
        return facet_curves(residues, facet)
    return [[list(atom.xyz) for atom in residues]]


def add_selection_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("pdb_file", type=Path)
    parser.add_argument("--model", type=int, default=1, help="PDB model number (default: 1)")
    parser.add_argument("--chain", help="PDB chain identifier; inferred if only one is present")
    parser.add_argument("--start", type=int, help="first residue number to include")
    parser.add_argument("--end", type=int, help="last residue number to include")
    parser.add_argument(
        "--facet",
        type=parse_facet_labels,
        help="comma-separated residue labels whose midpoint segments form a facet",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Extract protein C-alpha curves from PDB files for ParallelJones"
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    inspect_parser = subparsers.add_parser("inspect", help="list models, chains, and C-alpha ranges")
    inspect_parser.add_argument("pdb_file", type=Path)

    coords_parser = subparsers.add_parser("coords", help="print selected curves as ParallelJones JSON")
    add_selection_arguments(coords_parser)

    jones_parser = subparsers.add_parser("jones", help="calculate the Jones polynomial of a selection")
    add_selection_arguments(jones_parser)
    jones_parser.add_argument("--projections", type=int, default=10)
    jones_parser.add_argument("--parallel", action="store_true")
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    try:
        atoms = read_c_alphas(args.pdb_file)
        if args.command == "inspect":
            print(inspect_structure(atoms))
            return

        residues = select_residues(atoms, args.model, args.chain, args.start, args.end)
        warn_about_long_backbone_edges(residues)
        curves = as_parjones_input(residues, args.facet)

        if args.command == "coords":
            print(json.dumps(curves, separators=(",", ":")))
            return

        from ParJones import jones_execution

        polynomial = jones_execution(
            args.projections,
            curves,
            closed=False,
            parallel=args.parallel,
        )
        labels = ", ".join(atom.label for atom in residues)
        print(f"selected residues: {labels}")
        if args.facet is not None:
            print(f"facet: {', '.join(args.facet)} ({len(curves)} open curve component(s))")
        print(f"Jones polynomial: {polynomial}")
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
