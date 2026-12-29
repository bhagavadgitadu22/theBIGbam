"""Validate library targets and configure the Rust rarefaction exporter."""

import math
import os
import sys

METRICS = ("Read_count", "Aligned_bases", "Coverage_mean", "Aligned_fraction_percentage", "Expected_aligned_fraction", "Detection_probability")
UNITS = ("reads", "bases", "pairs")


def add_rarefaction_args(parser):
    group = parser.add_argument_group("Rarefaction", "Supported metrics: " + ", ".join(METRICS))
    targets = group.add_mutually_exclusive_group()
    targets.add_argument("--rarefy-reads", type=int, metavar="N", help="Sample N individual library reads without replacement.")
    targets.add_argument("--rarefy-bases", type=int, metavar="N", help="Approximate N bases using the library mean read length.")
    targets.add_argument("--rarefy-pairs", type=int, metavar="N", help="Approximate N pairs by sampling individual reads independently of mate identity.")
    group.add_argument("--replicates", type=int, metavar="N",
                       help="Average N independent draws including zeros for failed detections (default 1).")
    group.add_argument("--seed", type=int, help="Random seed for rarefaction (default 42).")
    group.add_argument("--min_aligned_fraction", type=float, help="Rarefied breadth threshold in percent (defaults to the database minimum).")
    group.add_argument("--min_coverage_depth", type=float, help="Rarefied depth threshold (defaults to the database minimum).")


def _minimum(args, metadata, name, upper=math.inf):
    key = name.capitalize()
    if key not in metadata:
        raise ValueError(f"Missing database threshold {key}. Cannot verify rarefaction thresholds.")
    floor = float(metadata[key])
    requested = getattr(args, name, None)
    value = floor if requested is None else requested
    if not math.isfinite(floor) or not 0 <= floor <= upper:
        raise ValueError(f"Invalid database threshold {key} ({floor})")
    if not math.isfinite(value) or value > upper:
        raise ValueError(f"Invalid --{name} ({value})")
    if value < floor:
        raise ValueError(f"--{name} ({value:g}) cannot be lower than the database threshold ({floor:g}). "
                         "Rebuild the database with a lower threshold to recover excluded references.")
    return value


def _samples(conn, unit, target):
    columns = {row[0].lower() for row in conn.execute("DESCRIBE Sample").fetchall()}
    bases = "Number_of_bases" if "number_of_bases" in columns else "NULL"
    pairs = "Number_of_pairs" if "number_of_pairs" in columns else "NULL"
    rows = conn.execute(
        f"SELECT Sample_id, Sample_name, Number_of_reads, {bases}, {pairs} FROM Sample ORDER BY Sample_name"
    ).fetchall()
    selected, skipped, uncertain = [], [], []
    for sample_id, name, reads, bp, mates in rows:
        total = {"reads": reads, "bases": bp, "pairs": mates}[unit]
        if total is None or reads is None:
            missing = "reads" if reads is None else unit
            raise ValueError(f"Missing Number_of_{missing} for '{name}'. Supply library totals with "
                             "add-sample-metadata --force before rarefying.")
        if reads < 0 or total < 0 or (unit == "pairs" and 2 * mates > reads):
            raise ValueError(f"Inconsistent library totals for '{name}'")
        if total < target:
            skipped.append(name)
            continue
        if unit == "reads" and bp is None:
            uncertain.append(name)
        # Integer arithmetic avoids loss of precision for very large base totals.
        draws = (target * reads + total // 2) // total
        selected.append((sample_id, name, reads, draws))
    if skipped:
        print(f"Warning: excluding {len(skipped)} sample(s) below {target} {unit}: "
              + ", ".join(skipped[:10]), file=sys.stderr)
    if not selected:
        raise ValueError("No samples meet the rarefaction target")
    if uncertain:
        print(f"Warning: Number_of_reads may be BAM-derived for {len(uncertain)} sample(s) without "
              "FASTQ base totals. Verify original library sizes before interpreting results.", file=sys.stderr)
    if unit != "reads":
        print(f"Warning: --rarefy-{unit} uses an equivalent read count. "
              "Individual read lengths and mate associations are unavailable.", file=sys.stderr)
    return selected


def export_rarefied(conn, args, unit, target):
    if args.metric not in METRICS:
        raise ValueError(f"Rarefaction supports only {', '.join(METRICS)}")
    if target <= 0:
        raise ValueError(f"--rarefy-{unit} must be positive")
    replicates = getattr(args, "replicates", None)
    replicates = 1 if replicates is None else replicates
    if not 1 <= replicates < 2**32:
        raise ValueError("--replicates must be a positive 32-bit integer")
    seed = 42 if getattr(args, "seed", None) is None else args.seed
    if not 0 <= seed < 2**64:
        raise ValueError("--seed must be an unsigned 64-bit integer")
    metadata = dict(conn.execute("SELECT Key, Value FROM Database_metadata").fetchall())
    min_af = _minimum(args, metadata, "min_aligned_fraction", 100)
    min_depth = _minimum(args, metadata, "min_coverage_depth")
    mag = args.view == "mag"
    if mag and metadata.get("View_mode") != "mag":
        raise ValueError("--view mag requires a MAG-mode database")
    samples = _samples(conn, unit, target)
    scales = dict(conn.execute("SELECT Column_name, Scale FROM Column_scales WHERE Feature_name='Coverage'").fetchall())
    factors = (scales["Coverage_mean"], scales["Aligned_fraction_percentage"])
    if min(factors) <= 0:
        raise ValueError("Invalid database coverage scales")

    from thebigbam_rs import rarefy_export

    label = "MAG" if mag else "Contig"
    entities = rarefy_export(os.fspath(args.db), os.fspath(args.output), samples, mag, args.metric,
                             min_af, min_depth, seed, factors, replicates, getattr(args, "diagnose", False))
    print(f"Exported rarefied '{args.metric}' ({entities} {label.lower()}s x {len(samples)} samples, "
          f"{target} {unit}, seed {seed}, replicates {replicates}) to {args.output}", flush=True)
    return 0
