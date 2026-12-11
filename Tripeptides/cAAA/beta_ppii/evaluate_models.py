#!/usr/bin/env python3
"""
Evaluate the beta_ppii training(s) with Asparagus' own Tester (the same code
that produces the test metrics after training).

Models:    aaa   (model directory in this folder, trained on
                  aaa_region1_2_PPII_beta.npz, best checkpoint)
Test set:  aaa_region3_alpha_R.npz  (alpha_R region, not used in training)

Run from anywhere:
    python evaluate_models.py
    python evaluate_models.py --device cuda

How it works
------------
1. Each test set is loaded into its own Asparagus database (in
   <outdir>/data/) with ALL structures in the 'test' split.
2. Each model is loaded from a copy of its config (originals stay untouched)
   and evaluated with Asparagus' Tester on that split. Charges come from the
   database, exactly as in training.
3. Energy shift: Asparagus subtracts a per-element energy shift from the
   reference energies and the model learns the shifted energy. The shift is
   computed from each database, so the test database and the model's training
   database have different shifts. Absolute energies are compared:
       error = (prediction + model shift) - (reference + test-db shift)
   Forces and dipoles have no shift and are compared directly.

Units: energy eV (total and per atom), forces eV/Ang, dipole e*Ang
(also written in kcal/mol, kcal/mol/Ang and Debye in summary.csv).

Output (in --outdir, default results/)
--------------------------------------
summary.txt / summary.csv        MAE and RMSE for every model and test set
<model>/<test>/                  Asparagus test plots and npz per property
configs/, data/                  config copies and test databases used
"""

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MODELS = ["aaa"]      # model directories inside this folder
TESTS = ["aaa_region3_alpha_R.npz"]
PROPERTIES = ["energy", "forces", "dipole"]
UNITS = {"energy": "eV", "forces": "eV/Ang", "dipole": "e*Ang"}
# Conversion to the units used in unseen_val.py
EV_TO_KCAL = 23.060548
EANG_TO_DEBYE = 4.8032047
ALT_UNITS = {"energy": ("kcal/mol", EV_TO_KCAL),
             "energy_per_atom": ("kcal/mol/atom", EV_TO_KCAL),
             "forces": ("kcal/mol/Ang", EV_TO_KCAL),
             "dipole": ("Debye", EANG_TO_DEBYE)}


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--models", nargs="+", default=MODELS)
    ap.add_argument("--tests", nargs="+", default=TESTS)
    ap.add_argument("--checkpoint", default="best",
                    help="'best', 'last' or a checkpoint number (default: best)")
    ap.add_argument("--device", default="cpu", help="cpu or cuda (default: cpu)")
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument("--outdir", default=str(HERE / "results"))
    return ap.parse_args()


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def shift_vector(db_file):
    """Per-element energy shift stored in an Asparagus npz database."""
    db = np.load(db_file, allow_pickle=True)
    prefix = "metadata:data_atomic_energies_scaling:"
    shifts = {int(k[len(prefix):]): float(db[k][0])
              for k in db.files if k.startswith(prefix) and k[len(prefix):].isdigit()}
    if not shifts:
        return None
    vec = np.zeros(max(shifts) + 1)
    for z, s in shifts.items():
        vec[z] = s
    return vec


def system_shift(vec, numbers):
    if vec is None:
        return np.zeros(len(numbers))
    return np.array([vec[z].sum() for z in numbers])


def metrics(err):
    err = np.asarray(err, float).ravel()
    return float(np.abs(err).mean()), float(np.sqrt((err ** 2).mean()))


def model_config_copy(run, outdir):
    """
    Copy of the model's config with absolute paths and no data source.

    Asparagus writes settings back into the config file, so it gets a copy.
    The data source is removed so nothing is ever appended to the database.
    """
    # The training folder is HERE; each model directory sits inside it
    run_dir = HERE
    cfg = json.load(open(run_dir / run / "config.json"))
    cfg["model_directory"] = str(run_dir / run)
    data_file = cfg.get("data_file", "aaa-all.npz")
    if isinstance(data_file, str):
        cfg["data_file"] = str(run_dir / data_file)
    else:
        cfg["data_file"] = [str(run_dir / data_file[0])] + list(data_file[1:])
    cfg.pop("data_source", None)
    cfg.pop("model_checkpoint", None)
    dst = outdir / "configs" / f"model_{run}.json"
    cfg["config_file"] = str(dst)
    json.dump(cfg, open(dst, "w"), indent=2)
    return dst, Path(cfg["data_file"] if isinstance(cfg["data_file"], str)
                     else cfg["data_file"][0])


def build_test_container(test_path, outdir, device):
    """Asparagus database + DataContainer with every structure in 'test'."""
    from asparagus.data import DataContainer

    name = test_path.stem
    src = np.load(test_path)
    n = len(src["E"])
    # Clean source file with only the standard keys
    source = outdir / "data" / f"{name}_source.npz"
    np.savez(source, **{k: src[k] for k in ["N", "Z", "R", "Q", "E", "F", "D"]})
    db_file = outdir / "data" / f"{name}_db.npz"
    cfg_file = outdir / "configs" / f"test_{name}.json"
    if cfg_file.exists():
        cfg_file.unlink()

    container = DataContainer(
        config=str(cfg_file),
        data_file=str(db_file),
        data_source=[str(source)],
        data_properties=PROPERTIES,
        data_unit_properties={"positions": "Ang", "charge": "e", **UNITS},
        data_num_train=1,
        data_num_valid=1,
        data_seed=1,
        data_overwrite=True,
        device=device)

    # Put every structure, in file order, into the test split. Asparagus
    # cannot build empty train/valid loaders, so they hold one dummy entry
    # (never evaluated).
    from asparagus.data import DataSubSet
    container.train_dataset = DataSubSet(container.data_file, "train", [0])
    container.valid_dataset = DataSubSet(container.data_file, "valid", [0])
    container.test_dataset = DataSubSet(container.data_file, "test",
                                        list(range(n)))
    container.all_datasets.update({
        "train": container.train_dataset, "training": container.train_dataset,
        "valid": container.valid_dataset, "validation": container.valid_dataset,
        "test": container.test_dataset, "testing": container.test_dataset})
    if len(container.test_dataset) != n:
        sys.exit(f"{name}: test split has {len(container.test_dataset)} "
                 f"structures, expected {n}")
    # The split table Asparagus prints above is from before this override
    print(f"{name}: actual split used for evaluation -> test: "
          f"{len(container.test_dataset)} structures (all of {n}); "
          f"train/valid: 1 dummy entry each, not evaluated", flush=True)
    numbers = [src["Z"][i][:src["N"][i]].astype(int) for i in range(n)]
    return cfg_file, container, shift_vector(db_file), numbers


# --------------------------------------------------------------------------
def main():
    args = parse_args()
    outdir = Path(args.outdir).resolve()
    (outdir / "configs").mkdir(parents=True, exist_ok=True)
    (outdir / "data").mkdir(parents=True, exist_ok=True)

    import torch
    from asparagus import Asparagus
    from asparagus.training import Tester

    # The model was trained on a GPU; load its checkpoints onto the chosen
    # device so it also works on a CPU-only machine.
    _torch_load = torch.load
    def _load_on_device(*a, **kw):
        kw.setdefault("map_location", torch.device(args.device))
        return _torch_load(*a, **kw)
    torch.load = _load_on_device

    ckpt = int(args.checkpoint) if args.checkpoint.isdigit() else args.checkpoint

    # Test databases (built once, shared by all models)
    tests, tests_src = {}, {}
    for t in args.tests:
        path = Path(t) if os.path.isabs(t) else HERE / t
        print(f"\n=== Test set {path.name}", flush=True)
        tests[path.stem] = build_test_container(path, outdir, args.device)
        tests_src[path.stem] = path

    rows = []
    for run in args.models:
        print(f"\n=== Model {run}", flush=True)
        cfg_path, model_db = model_config_copy(run, outdir)
        model = Asparagus(config=str(cfg_path), device=args.device)
        calc = model.get_model_calculator(model_checkpoint=ckpt)
        model_shift = shift_vector(model_db)

        for test_name, (test_cfg, container, test_shift, numbers) in tests.items():
            print(f"\n  --- {run} on {test_name} ({len(numbers)} structures)",
                  flush=True)
            mdir = outdir / run / test_name
            mdir.mkdir(parents=True, exist_ok=True)
            tester = Tester(config=str(test_cfg), data_container=container,
                            test_datasets="test", test_properties=PROPERTIES,
                            test_batch_size=args.batch_size,
                            test_directory=str(mdir), device=args.device)
            tester.test(calc, test_properties=PROPERTIES,
                        test_directory=str(mdir),
                        test_save_npz=True, test_save_csv=False,
                        test_plot_correlation=not args.no_plots,
                        test_plot_histogram=False, test_plot_residual=False,
                        verbose=True)

            n_atoms = np.array([len(z) for z in numbers])
            for prop in PROPERTIES:
                f = mdir / f"test_{prop}_results.npz"
                if not f.is_file():
                    print(f"  WARNING: {f.name} not written; {prop} skipped")
                    continue
                d = np.load(f)
                # Flatten: depending on the Asparagus version the arrays are
                # saved as (n,) or (n, 1) for energy and (3n,) or (n, 3) for
                # forces
                pred = d["prediction"].astype(float).reshape(-1)
                ref = d["reference"].astype(float).reshape(-1)
                if prop == "energy":
                    if len(pred) != len(numbers):
                        sys.exit("energy array length differs from the test set")
                    # back to absolute energies, each with its own database
                    # shift. The Tester saves the test-db shift per structure.
                    pred_abs = pred + system_shift(model_shift, numbers)
                    ref_abs = ref + (d["shift"].astype(float).reshape(-1)
                                     if "shift" in d.files
                                     else system_shift(test_shift, numbers))
                    true_E = np.load(tests_src[test_name])["E"]
                    if not np.allclose(ref_abs, true_E, atol=1e-4):
                        sys.exit(f"{test_name}: reference energies do not match "
                                 "the test file - shift handling is wrong")
                    err = pred_abs - ref_abs
                    np.savez(mdir / "energy_absolute.npz",
                             prediction=pred_abs, reference=ref_abs, N=n_atoms)
                    rows.append((run, test_name, len(numbers), "energy",
                                 *metrics(err), "eV"))
                    rows.append((run, test_name, len(numbers), "energy_per_atom",
                                 *metrics(err / n_atoms), "eV/atom"))
                else:
                    if prop == "forces" and len(pred) != 3 * n_atoms.sum():
                        sys.exit("forces array length differs from the test set")
                    rows.append((run, test_name, len(numbers), prop,
                                 *metrics(pred - ref), UNITS[prop]))

    # ------------------------------------------------------------- summary
    header = (f"{'model':<11}{'test_set':<24}{'n':>6}  {'property':<17}"
              f"{'MAE':>12}{'RMSE':>12}  unit")
    lines = [header, "-" * len(header)]
    for run, test, n, prop, mae, rmse, unit in rows:
        lines.append(f"{run:<11}{test:<24}{n:>6}  {prop:<17}"
                     f"{mae:>12.4e}{rmse:>12.4e}  {unit}")
    text = "\n".join(lines)
    print("\n" + text)
    (outdir / "summary.txt").write_text(text + "\n")
    with open(outdir / "summary.csv", "w") as fh:
        fh.write("model,test_set,n_structures,property,MAE,RMSE,unit,"
                 "MAE_alt,RMSE_alt,unit_alt\n")
        for run, test, n, prop, mae, rmse, unit in rows:
            alt_unit, fac = ALT_UNITS[prop]
            fh.write(f"{run},{test},{n},{prop},{mae:.6e},{rmse:.6e},{unit},"
                     f"{mae * fac:.6e},{rmse * fac:.6e},{alt_unit}\n")
    print(f"\nResults written to {outdir}")


if __name__ == "__main__":
    main()
