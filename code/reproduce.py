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


# These are the only experiment tables that may come from the distribution.
CORE_SUPPLIED = tuple(name + ".csv" for name in (
    "bands_country", "bands_reference", "bands_summary", "bands_total",
    "envelope_country", "envelope_reference", "envelope_share", "envelope_total",
    "fixed_targets", "prices_country", "prices_margin", "prices_pairs",
    "rebase_country", "rebase_total", "reoptimized", "scale_national", "scale_total",
))
QUICK_INITIAL = tuple(name + ".csv" for name in (
    "continuous_leaves", "continuous_summary", "rate_count", "rate_count_leaves",
    "national", "four_claimants",
))
QUICK_SUPPLIED = CORE_SUPPLIED + tuple(name + ".csv" for name in (
    "changes", "continuous_witnesses", "critical", "five_sites", "incidence",
    "italy_accounts", "italy_transitions", "sites",
))
REQUIRED_NEW = {"four_claimants.csv", "loss_cohorts.csv", "financing_summary.csv",
                "rebase_assignment.csv"}


def supply(archive, output, names):
    for name in names:
        dest = output / name
        assert not dest.exists(), name
        dest.write_bytes((archive / name).read_bytes())
    return list(names)


def check_experiments(archive, output):
    actual = {f.name for f in output.glob("*.csv")}
    expected = {f.name for f in archive.glob("*.csv")}
    assert REQUIRED_NEW <= actual, REQUIRED_NEW - actual
    assert actual == expected, (expected - actual, actual - expected)
    for name in sorted(expected):
        match(archive / name, output / name)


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
    supplied = []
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
            checked("check/domain.py", db, schedule, x, branch_workers,
                    *([] if args.quick else ["--four-claimants"]))
            # Core rebuilds the exact certificate and checks its closed partition
            # against the independently checked reference. Quick and Full also
            # recalculate every residual from all thirteen original actions.
            checked("check/verify_strips.py", db, schedule, x / "four_claimants.csv",
                    "--workers", branch_workers,
                    *(["--geometry-only"] if not args.quick and not args.full else []))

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
            supplied.extend(supply(archive, x, QUICK_INITIAL))
            supplied.append("safeguards/*")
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
    if args.quick:
        supplied.extend(supply(archive, x, QUICK_SUPPLIED))
    elif not args.full:
        supplied.extend(supply(archive, x, CORE_SUPPLIED))
    checked("code/finance.py", p, x)
    checked("check/summary.py", schedule, x)
    check_experiments(archive, x)
    checked("tests/test_results.py", x)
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
