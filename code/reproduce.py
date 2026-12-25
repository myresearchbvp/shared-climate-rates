"""Reproduce the analysis in a new directory without changing the source files."""

import argparse, csv, hashlib, os, sys, subprocess, tempfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from shutil import copytree

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import safeguards


def checked(name, *args):
    t = time.monotonic()
    work = subprocess.run(
        [sys.executable, "-B", str(ROOT / name), *map(str, args)],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if work.returncode:
        raise RuntimeError(name + "\n" + work.stdout)
    print(f"{name}   {time.monotonic() - t:.1f} s", flush=True)


def match(source, target):
    if source.suffix != ".csv":
        assert source.read_bytes() == target.read_bytes(), source
        return
    with (
        source.open(newline="", encoding="utf-8-sig") as f,
        target.open(newline="", encoding="utf-8-sig") as g,
    ):
        a, b = csv.reader(f), csv.reader(g)
        assert next(a) == next(b) and sorted(a) == sorted(b), source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, required=True, help="New folder for results"
    )
    parser.add_argument("--workers", type=int, help="Number of CPU workers")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--quick",
        action="store_true",
        help="Check the distributed estimates, certificates and offers",
    )
    mode.add_argument(
        "--full",
        action="store_true",
        help="Also run the independent envelope searches and sensitivity analyses",
    )
    args = parser.parse_args()
    t = time.monotonic()
    available = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    w = args.workers if args.workers is not None else (4 if args.quick else min(4, available))
    branch_workers = w if args.quick else max(1, w // 2)
    if w < 1:
        parser.error("Use at least one worker")
    for line in (ROOT / "docs/checksums.sha256").read_text().splitlines():
        digest, file = line.split("  ", 1)
        with (ROOT / file).open("rb") as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == digest, file
    o = args.output.resolve()
    o.mkdir(parents=True, exist_ok=False)
    x = o / "experiments"
    x.mkdir()
    d = ROOT / "data"
    p = o / "safeguards"
    schedule = d / "fixed_groups/fixed_group_policies.csv"
    archive = d / "experiments"
    with tempfile.TemporaryDirectory() as temp:
        db = safeguards.extract(Path(temp).resolve())

        def sensitivity():
            for name in ("envelope", "bands", "rebase", "prices"):
                checked("check/" + name + ".py", db, schedule, x, "--workers", w)
            checked("check/variants.py", db, schedule, p / "reference.csv", x, w)

        def certificates():
            for name in ("continuous", "rate_count"):
                if not args.quick:
                    checked("check/" + name + ".py", db, schedule, x)
                checked("check/verify_" + name + ".py", db, schedule, x)
            checked("tests/test_certificates.py", db, schedule, x)
            checked("check/domain.py", db, schedule, x, branch_workers)

        def contracts():
            if not args.quick:
                checked("code/land.py", "--database", db, "--root", ROOT, "--output", x)
                checked(
                    "code/sites.py", "--database", db, "--results", p, "--output", x
                )
                checked("code/national.py", db, p, x / "national.csv")
                checked("code/italy.py", db, p / "policies.csv", x)
                checked(
                    "code/sites.py",
                    "--database",
                    db,
                    "--results",
                    p,
                    "--output",
                    x,
                    "--national",
                    x / "national.csv",
                )
                checked("check/limits.py", db, schedule, x / "critical.csv")
            checked("check/portfolios.py", db, schedule, p / "policies.csv", x, branch_workers)
            for name in ("responses", "mechanism"):
                checked("check/" + name + ".py", db, schedule, p / "policies.csv", x)

        if args.quick:
            copytree(d / "safeguards", p)
            for stem in (
                "continuous_leaves",
                "continuous_summary",
                "rate_count",
                "rate_count_leaves",
                "national",
            ):
                (x / (stem + ".csv")).write_bytes(
                    (archive / (stem + ".csv")).read_bytes()
                )
        else:
            checked("tests/test_safeguards.py")
            checked("check/test_envelope.py")
            checked("code/safeguards.py", "--workers", w, "--output", p)
        for ref in (d / "safeguards").glob("*.csv"):
            match(ref, p / ref.name)
        def starting_policy():
            checked("check/starting_policy.py", db, o / "fixed_groups")
            for ref in schedule.parent.iterdir():
                match(ref, o / "fixed_groups" / ref.name)

        if args.quick:
            with ThreadPoolExecutor(max_workers=3 if w >= 3 else 1) as pool:
                tasks = [pool.submit(job) for job in (certificates, contracts)]
                starting_policy()
                for result in tasks:
                    result.result()
        else:
            # Keep the independent branches within the CPU worker budget.
            with ThreadPoolExecutor(max_workers=min(2, w)) as pool:
                tasks = [pool.submit(job) for job in (certificates, contracts, starting_policy)]
                for result in tasks:
                    result.result()
            if args.full:
                sensitivity()
    # List archived inputs explicitly. Full must regenerate every experiment.
    supplied = []
    if not args.full:
        for f in archive.glob("*.csv"):
            if not (x / f.name).exists() and f.name != "financing.csv":
                (x / f.name).write_bytes(f.read_bytes())
                supplied.append(f.name)
    if args.quick:
        supplied.extend(
            [
                "continuous_leaves.csv",
                "continuous_summary.csv",
                "rate_count.csv",
                "rate_count_leaves.csv",
                "national.csv",
                "safeguards/*",
            ]
        )
    checked("code/finance.py", p, x)
    assert {f.name for f in archive.glob("*.csv")} == {f.name for f in x.glob("*.csv")}
    for output in x.glob("*.csv"):
        match(archive / output.name, output)
    checked("code/plots.py", x, o / "figures", "--policies", p)
    label = "Quick" if args.quick else ("Full" if args.full else "Core")
    (o / "run.txt").write_text(
        label
        + "\nTables supplied from the archive\n"
        + "\n".join(sorted(supplied) or ["None"])
        + "\n"
    )
    print(f"{label} completed in {(time.monotonic() - t) / 60:.2f} min. Results in {o}")


if __name__ == "__main__":
    main()
