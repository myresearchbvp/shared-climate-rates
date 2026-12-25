"""Confirm that malformed partitions and inconsistent summaries fail closed."""

from pathlib import Path
import csv, subprocess, sys, tempfile

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
db, schedule, good = map(Path, sys.argv[1:4])
check = Path(__file__).resolve().parents[1] / "check"
with tempfile.TemporaryDirectory() as d:
    scratch = Path(d)
    for test, stem, field in [
        ("continuous", "continuous_leaves", "residual_exact"),
        ("continuous", "continuous_leaves", None),
        ("continuous", "continuous_summary", "lower_bound"),
        ("rate_count", "rate_count_leaves", None),
    ]:
        for i in (
            "continuous_leaves",
            "continuous_summary",
            "rate_count_leaves",
            "rate_count",
        ):
            (scratch / (i + ".csv")).write_bytes((good / (i + ".csv")).read_bytes())
        dest = scratch / (stem + ".csv")
        with dest.open(newline="") as h:
            rows = list(csv.reader(h))
        if field:
            rows[1][rows[0].index(field)] = "0"
        else:
            del rows[1]
        with dest.open("w", newline="") as h:
            csv.writer(h).writerows(rows)
        for flag in ([], ["-O"]):
            task = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    *flag,
                    check / ("verify_" + test + ".py"),
                    db,
                    schedule,
                    scratch,
                ],
                capture_output=True,
                text=True,
            )
            reason = "assertions enabled" if flag else "AssertionError"
            assert task.returncode and reason in task.stderr, (stem, field, task.stderr)
print("All eight invalid-certificate checks passed.")
