"""Replay the saved lattice inputs with the original numerical kernels."""

import argparse
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(variable, "1")

import numpy as np


def open_engine(engine, work):
    sys.path.insert(0, str(ROOT / engine))
    work.mkdir(parents=True, exist_ok=True)
    os.chdir(work)
    Path("runs").mkdir(exist_ok=True)
    Path("results").mkdir(exist_ok=True)


def evolve(tag, recipe, steps):
    import projected

    options = dict(recipe["options"])
    if steps is not None:
        if not 1 <= steps <= options["n"]:
            raise ValueError(f"steps must be between 1 and {options['n']}")
        options["n"] = steps
    if Path("runs", tag).exists() or Path("runs", f"{tag}.npz").exists():
        raise FileExistsError(f"{tag} already exists in this working directory")
    if tag.startswith("g2"):
        import g2run

        projected.shift = g2run.local
    data = projected.run(
        np.array(recipe["weights"]), options, tag,
        first=recipe["first"], gain=recipe["gain"], cap=recipe["cap"],
        D=np.array(recipe["directions"]), lin=recipe["linear"],
    )
    # Check that the supplied microscopic weights and truncation produce
    # the saved early vacuum and gap values before any tuning takes place.
    for row, expected in zip(data, recipe["initial_steps"]):
        np.testing.assert_allclose(row["G"], expected["gaps"], rtol=0, atol=2e-6)
        if expected["c"] is not None:
            np.testing.assert_allclose(row["c"], expected["c"], rtol=0, atol=2e-6)
    print(f"Early-step check passed. Run saved to {Path.cwd() / 'runs' / tag}.")


def measure_six_state(tag, measurements):
    for step, rank, second_rank, count in measurements:
        if not Path("runs", tag, f"s{step:02}.npz").exists():
            raise FileNotFoundError(f"Missing tensor for {tag} at step {step}. Run the trajectory first.")
        if tag.startswith("g2"):
            from g2helix import run

            run(tag, [step], rank, second_rank, count, 0.32, 5e-10)
        else:
            from measure import measure

            measure(tag, step, rank, count, kq=second_rank)


def read_fan(tag, points, mode, rank, second_rank, count):
    from cross import coarse

    if mode == "geometry":
        from shapes import run

        run(tag, points, k=rank, kq=second_rank)
        return
    if mode == "delayed":
        from delayed import execute

        execute(tag, points, k=rank, kq=second_rank, spin=6, reference=(tag == "proj40"))
        return

    for step in points:
        if mode == "seam":
            from orbifold import read

            data = read(coarse(tag, step), count=count)
        elif mode == "tilted":
            from helix import read

            data = read(coarse(tag, step), count=count, k=rank, kq=second_rank, twist=True)
        else:
            from helix_ops import compute
            from orbifold import input_at

            tensor, directions = input_at(tag, step, True)
            data = compute(tensor, directions, k=rank, kq=second_rank, twist=True, off=7)
        output = Path("results", f"{tag}_{mode}_{step:02}.npz")
        np.savez(output, **data)
        print(output, {key: data[key][:5].round(7) for key in ("E", "O", "T", "G") if key in data})


def verify(engine):
    if engine == "pf5":
        from model import check
        from orbifold import verify as check_transfer

        check()
        check_transfer()
    else:
        from angles_test import verify as check_transfer
        from model import W0
        from g2helix import verify as check_gauging

        check_transfer(W0)
        check_gauging()


def main():
    inputs = json.loads((ROOT / "inputs.json").read_text(encoding="utf-8"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True, help="directory for generated results and tensors")
    commands = parser.add_subparsers(dest="action", required=True)

    run = commands.add_parser("run", help="evolve a trajectory from a saved microscopic input")
    run.add_argument("tag", choices=inputs)
    run.add_argument("--steps", type=int, help="limit the run to its first steps")

    measure = commands.add_parser("measure", help="read six-state spectra on the stored measurement schedule")
    measure.add_argument("tag", choices=[tag for tag, recipe in inputs.items() if "measurements" in recipe])
    steps = measure.add_mutually_exclusive_group()
    steps.add_argument("--through", type=int, help="use measurements through this step only")
    steps.add_argument("--step", type=int, help="use measurements at this step only")

    fan = commands.add_parser("fan", help="read five-state spectra, seams, or responses")
    fan.add_argument("tag", choices=[tag for tag, recipe in inputs.items() if recipe["engine"] == "pf5"])
    fan.add_argument("mode", choices=("delayed", "geometry", "seam", "tilted", "response"))
    fan.add_argument("steps", nargs="+", type=int)
    fan.add_argument("--rank", type=int, default=174)
    fan.add_argument("--second-rank", type=int, default=252)
    fan.add_argument("--count", type=int, default=29)

    check = commands.add_parser("check", help="compare transfer operators to explicit small-matrix references")
    check.add_argument("engine", choices=("pf5", "pf6"))

    summary = commands.add_parser("summary", help="derive the scalar estimates from completed runs")
    summary.add_argument("theory", choices=("C117", "C148", "X", "T"))

    args = parser.parse_args()
    recipe = inputs[args.tag] if hasattr(args, "tag") else None
    if recipe:
        engine = recipe["engine"]
    elif args.action == "summary":
        engine = "pf5" if args.theory == "C117" else "pf6"
    else:
        engine = args.engine
    open_engine(engine, args.work.resolve())
    if args.action == "run":
        evolve(args.tag, recipe, args.steps)
    elif args.action == "measure":
        selected = recipe["measurements"]
        if args.through is not None:
            selected = [read for read in selected if read[0] <= args.through]
        if args.step is not None:
            selected = [read for read in selected if read[0] == args.step]
        if not selected:
            parser.error("no measurements in the requested step range")
        measure_six_state(args.tag, selected)
    elif args.action == "fan":
        read_fan(args.tag, args.steps, args.mode, args.rank, args.second_rank, args.count)
    elif args.action == "summary":
        import summaries

        summaries.run(args.theory)
    else:
        verify(args.engine)


if __name__ == "__main__":
    main()
