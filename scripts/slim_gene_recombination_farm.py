#!/usr/bin/env python3
"""Farm job-array entry points; use alongside the 200-gene runner and SLiM model."""
import argparse
import csv
import json
from pathlib import Path
import tempfile

import run_slim_gene_recombination_200 as experiment


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "smoke", "run", "collect"])
    parser.add_argument("--out", type=Path, default=Path("results"))
    parser.add_argument("--task", type=int)
    args = parser.parse_args()
    out = args.out.resolve()
    if args.stage == "prepare":
        out.mkdir(parents=True, exist_ok=False)
        experiment.setup(out, 5000, 50000, 10)
        print("Prepared 200 genes and matched maps for 20 production runs.")
    elif args.stage == "smoke":
        out = Path(tempfile.mkdtemp(prefix="finemap-slim-farm-smoke-"))
        config = experiment.setup(out, 5000, 200, 1)
        config["N"] = 10
        config["sample_diploids"] = 10
        rows = []
        for scenario in ["broad", "hotspots"]:
            result = experiment.run_one((out, scenario, 1, config))
            assert len(result) == 1000
            assert sum(r[5] + r[7] for r in result) == 1_000_000
            rows.extend(result)
        experiment.plot(out, rows)
        print("Smoke check passed; these are NOT production results:", out)
    elif args.stage == "run":
        if args.task is None or not 0 <= args.task < 20:
            parser.error("run requires --task in 0..19")
        config = json.loads((out / "parameters.json").read_text())
        scenario = ["broad", "hotspots"][args.task // 10]
        experiment.run_one((out, scenario, args.task % 10 + 1, config))
    else:
        rows = []
        header = None
        for scenario in ["broad", "hotspots"]:
            for replicate in range(1, 11):
                path = out / scenario / f"replicate_{replicate:02d}.tsv"
                with path.open() as f:
                    reader = csv.reader(f, delimiter="\t")
                    columns = next(reader)
                    if header is None:
                        header = columns
                    assert columns == header
                    data = list(reader)
                assert len(data) == 1000, path
                for r in data:
                    assert r[0] == scenario and int(r[1]) == replicate
                    rows.append((r[0], int(r[1]), int(r[2]), int(r[3]),
                                 *map(float, r[4:])))
        experiment.write_rows(out / "all_windows.tsv", rows, header)
        experiment.plot(out, rows)
        print("Combined all 20 replicates and saved PNG/PDF plots:", out)


if __name__ == "__main__":
    main()
