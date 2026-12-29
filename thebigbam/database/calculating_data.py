import argparse
import os
import sys
from multiprocessing import cpu_count
from pathlib import Path

# Import Rust bindings (required)
try:
    import thebigbam_rs as _rust
    HAS_RUST = True
except ImportError:
    HAS_RUST = False
    _rust = None


def calculating_all_features_parallel(list_modules, bam_files, output_db, min_aligned_fraction, min_coverage_depth, coverage_percentage, n_sample_cores=None, sequencing_type=None, genbank_path=None, assembly_path=None, extend_db=None, min_occurrences=2, enable_timing=False, view="contig", mag_manifest=None, variation_percentage=0.0, blast="none", command_line="", drop_empty_references=False, drop_empty_samples=False):
    """Process all BAM files in parallel using Rust bindings."""
    if not HAS_RUST:
        sys.exit("ERROR: Rust bindings (thebigbam_rs) are required but not available. Please install them first.")

    if n_sample_cores is None:
        n_sample_cores = max(1, cpu_count() - 1)

    print(f"Using Rust bindings to process {len(bam_files)} samples with rayon ({n_sample_cores} threads)...", flush=True)

    if view == "mag":
        print(f"View mode: MAG ({len(mag_manifest or [])} MAGs in manifest)", flush=True)

    try:
        result = _rust.process_all_samples(
            genbank_path=genbank_path if genbank_path else "",
            bam_files=bam_files,
            output_db=output_db,
            modules=list_modules,
            threads=n_sample_cores,
            sequencing_type=sequencing_type,
            min_aligned_fraction=float(min_aligned_fraction),
            min_coverage_depth=float(min_coverage_depth),
            bar_ratio=float(coverage_percentage),
            create_indexes=True,
            assembly_path=assembly_path if assembly_path else "",
            extend_db=extend_db if extend_db else "",
            min_occurrences=int(min_occurrences),
            enable_timing=enable_timing,
            view=view,
            mag_manifest=list(mag_manifest or []),
            variation_percentage=float(variation_percentage),
            blast=blast,
            command_line=command_line,
            drop_empty_references=drop_empty_references,
            drop_empty_samples=drop_empty_samples,
        )
    except Exception as e:
        print(f"ERROR: Rust processing failed: {e}", flush=True)
        import traceback
        traceback.print_exc()
        sys.exit(1)

    samples_failed = result.get("samples_failed", 0)
    if samples_failed > 0:
        print(f"Warning: {samples_failed} samples failed to process", flush=True)

def add_calculate_args(parser):
    parser.formatter_class = argparse.RawDescriptionHelpFormatter
    parser.description = (
        "Calculate features from annotations and BAM alignments.\n\n"
        "Default modules for fresh calculations with BAM files:\n"
        "  --view contig (default):\n"
        "    coverage, misalignment\n"
        "  --view mag:\n"
        "    coverage, misalignment\n\n"
        "rna, longreads, pairedreads and phagetermini are opt-in in both views.\n"
        "--modules replaces these defaults; only the listed modules are selected.\n"
        "To include phagetermini alongside the defaults, for example in MAG view, use:\n"
        "  --view mag -m coverage,misalignment,phagetermini\n\n"
        "Without BAM files, mapping-derived modules are skipped.\n"
        "With --extend, modules are inherited from the existing database;\n"
        "--modules and the fresh-calculation defaults do not apply."
    )
    parser.add_argument('-t', '--threads', type=int, default=4, help='Number of threads available (default: 4)')
    parser.add_argument("-g", "--genbank", help="Path to annotation FILE or DIRECTORY: GenBank (.gbk, .gbff, .gb) or GFF3 (.gff, .gff3). With --view mag, a directory means one file per MAG (MAG name = filename stem). Required if no BAM files provided.")
    parser.add_argument("-b", "--bam_files", help="Path to bam file or directory containing mapping files (BAM format). Optional if genbank is provided.")
    parser.add_argument("-o", "--output", required=True, help="Output database file path (.db)")
    parser.add_argument("-m", "--modules", required=False, default=None, help="Comma-separated modules to compute, replacing the defaults listed above for each view. Choices: coverage,misalignment,rna,longreads,pairedreads,phagetermini. Default in both views: coverage,misalignment. All other modules must be explicitly included. Ignored with --extend.")
    parser.add_argument("-a", "--assembly", help="Path to assembly FASTA FILE or DIRECTORY (.fa, .fasta, .fna). Needed for repeat detection when annotations lack sequence data. With --view mag, a directory means one file per MAG (MAG name = filename stem).")
    parser.add_argument("--view", choices=["contig", "mag"], default="contig", help="Aggregation level: 'contig' (default) processes each contig independently; 'mag' groups contigs by MAG. With a directory of per-MAG files, each file defines one MAG (MAG name = filename stem). With a single file, all its contigs form one MAG.")
    parser.add_argument('-s', '--sequencing_type', choices=['long', 'paired-short', 'single-short'], help='Sequencing type (long or short allowed)')
    parser.add_argument("--min_aligned_fraction", type=int, default=50, help="Minimum alignment-length coverage proportion for inclusion (default: 50%%). In --view mag, the threshold is applied to the MAG aggregate (length-weighted across member contigs); failing MAGs drop all member contigs together.")
    parser.add_argument("--min_coverage_depth", type=int, default=0, help="Minimum mean coverage depth for inclusion (disabled by default, e.g. 5 to filter low-depth contigs). In --view mag, the threshold is applied to the MAG aggregate (length-weighted across member contigs); failing MAGs drop all member contigs together.")
    parser.add_argument('--coverage_percentage', type=float, default=10, help='Compressing ratio for features depending on coverage: only values above this %% of the local coverage are kept (default: 10%%)')
    parser.add_argument('--min_occurrences', type=int, default=2, help='Minimum absolute event count for sparse features (default: 2). Position kept only if value >= coverage × coverage_percentage AND value >= min_occurrences.')
    parser.add_argument('--variation_percentage', type=float, default=0, help='Adaptive smoothing for dense features (coverage, MAPQ, etc.): consecutive positions within this %% of each other are collapsed. 0 = disabled (exact base resolution). Good for reducing database size; OK for visualization; slightly lossy for precise analysis. Recommended: 5-10%%.')
    parser.add_argument('--extend', action='store_true', help='Extend an existing database with new samples (and optionally new contigs)')
    parser.add_argument('--blast', choices=['none', 'termini', 'contig', 'mag', 'all'], default='none', help='BLAST scope: none (default; no new searches), termini (Phagetermini candidate end searches), contig (full self-BLAST within each contig in either view; no comparisons between contigs), mag (requires --view mag; repeats and similarities only within each MAG, never between MAGs), all (global all-versus-all across all reference contigs in either view, including different MAGs in MAG view). BLAST is not recommended for large datasets. If BLAST is needed for a large MAG dataset, prefer mag over all to explicitly restrict the scope. Compatible stored evidence is reused; contig/mag/all do not launch candidate terminal searches. --extend defaults to none.')
    parser.add_argument("--drop-empty-references", action="store_true",
                        help="Remove contigs (or whole MAGs in MAG view) with no retained coverage across all samples, including existing samples on --extend.")
    parser.add_argument("--drop-empty-samples", action="store_true",
                        help="Remove samples with no retained coverage after filtering, including existing samples on --extend.")
    parser.add_argument(
        '--diagnose',
        action='store_true',
        default=False,
        help='Write calculation timing diagnostics (.timings.log) and size report (.size.tsv) alongside the database',
    )

def _retryable_sample_names(conn):
    """Only explicitly incomplete states permit replacing a sample's payload."""
    if not conn.execute("SELECT 1 FROM information_schema.tables WHERE table_name='Sample_processing'").fetchone():
        return set()
    return {row[0] for row in conn.execute(
        "SELECT Sample_name FROM Sample JOIN Sample_processing USING(Sample_id) WHERE State <> 'complete'"
    ).fetchall()}


GENBANK_EXTS = ('.gbk', '.gbff', '.gb', '.genbank', '.gff', '.gff3')
FASTA_EXTS = ('.fa', '.fasta', '.fna')


def _scan_contig_names(path):
    """Cheap header-only scan: return contig names from a GenBank/GFF/FASTA file."""
    lower = path.lower()
    names = []
    if lower.endswith(('.gbk', '.gbff', '.gb', '.genbank')):
        with open(path) as f:
            for line in f:
                if line.startswith('LOCUS'):
                    parts = line.split()
                    if len(parts) >= 2:
                        names.append(parts[1])
                elif line.startswith('VERSION'):
                    parts = line.split()
                    if len(parts) >= 2 and parts[1] not in names:
                        names.append(parts[1])
    elif lower.endswith(('.gff', '.gff3')):
        seq_region_seen = False
        feature_seqids = []
        seen_set = set()
        with open(path) as f:
            for line in f:
                if line.startswith('##sequence-region'):
                    seq_region_seen = True
                    parts = line.split()
                    if len(parts) >= 2:
                        names.append(parts[1])
                elif line.startswith('#'):
                    continue
                elif line.strip():
                    seqid = line.split('\t', 1)[0]
                    if seqid and seqid not in seen_set:
                        seen_set.add(seqid)
                        feature_seqids.append(seqid)
        if not seq_region_seen:
            names = feature_seqids
    elif lower.endswith(FASTA_EXTS):
        with open(path) as f:
            for line in f:
                if line.startswith('>'):
                    rest = line[1:].strip()
                    if rest:
                        names.append(rest.split()[0])
    return names


def resolve_mag_inputs(genbank_path, assembly_path, view):
    """Resolve -g/-a inputs and build the MAG manifest.

    Returns (genbank_files, assembly_files, mag_manifest).
    mag_manifest is a list of (mag_name, gb_path_or_empty, asm_path_or_empty); empty when view=='contig'.
    """
    def _classify(p):
        if not p:
            return None
        if os.path.isdir(p):
            return "dir"
        if os.path.isfile(p):
            return "file"
        return "missing"

    def _list_dir(directory, exts):
        return sorted(
            os.path.join(directory, f) for f in os.listdir(directory)
            if f.lower().endswith(exts)
        )

    gb_kind = _classify(genbank_path)
    asm_kind = _classify(assembly_path)

    if gb_kind == "missing":
        sys.exit(f"ERROR: Annotation path not found: {genbank_path}")
    if asm_kind == "missing":
        sys.exit(f"ERROR: Assembly path not found: {assembly_path}")

    if gb_kind == "file" and not genbank_path.lower().endswith(GENBANK_EXTS):
        sys.exit(f"ERROR: Unsupported annotation file format. Supported extensions: {', '.join(GENBANK_EXTS)}")
    if asm_kind == "file" and not assembly_path.lower().endswith(FASTA_EXTS):
        sys.exit(f"ERROR: Unsupported assembly file format. Supported extensions: {', '.join(FASTA_EXTS)}")

    is_dir_mode = (gb_kind == "dir") or (asm_kind == "dir")

    if view == "contig" and is_dir_mode:
        print(
            "WARNING: directory provided for -g/-a but --view is 'contig'; all contigs across the directory will be treated as a single pool. "
            "Re-run with --view mag to enable MAG-level aggregation.",
            file=sys.stderr, flush=True,
        )

    genbank_files = []
    if gb_kind == "dir":
        genbank_files = _list_dir(genbank_path, GENBANK_EXTS)
        if not genbank_files:
            sys.exit(f"ERROR: No annotation files (extensions {GENBANK_EXTS}) found in directory '{genbank_path}'.")
    elif gb_kind == "file":
        genbank_files = [genbank_path]

    assembly_files = []
    if asm_kind == "dir":
        assembly_files = _list_dir(assembly_path, FASTA_EXTS)
        if not assembly_files:
            sys.exit(f"ERROR: No FASTA files (extensions {FASTA_EXTS}) found in directory '{assembly_path}'.")
    elif asm_kind == "file":
        assembly_files = [assembly_path]

    mag_manifest = []
    if view == "mag":
        if is_dir_mode:
            gb_by_stem = {Path(p).stem: p for p in genbank_files} if gb_kind == "dir" else {}
            asm_by_stem = {Path(p).stem: p for p in assembly_files} if asm_kind == "dir" else {}

            if gb_kind == "dir" and asm_kind == "dir":
                stems = sorted(set(gb_by_stem) | set(asm_by_stem))
            elif gb_kind == "dir":
                stems = sorted(gb_by_stem)
            else:
                stems = sorted(asm_by_stem)

            for stem in stems:
                gb = gb_by_stem.get(stem, "") if gb_kind == "dir" else ""
                asm = asm_by_stem.get(stem, "") if asm_kind == "dir" else ""
                mag_manifest.append((stem, gb, asm))
        elif gb_kind is not None or asm_kind is not None:
            gb_stem = Path(genbank_path).stem if gb_kind == "file" else None
            asm_stem = Path(assembly_path).stem if asm_kind == "file" else None
            stem = gb_stem or asm_stem
            mag_manifest.append((stem, genbank_path if gb_kind == "file" else "", assembly_path if asm_kind == "file" else ""))

    return genbank_files, assembly_files, mag_manifest


def validate_unique_contig_names(genbank_files, assembly_files, existing_contig_names=None):
    """Hard-error if a contig name appears in more than one genbank file or more than one assembly file,
    or collides with an existing-DB contig name (extend mode). Same name in one genbank and one
    assembly file is allowed (matched annotation/sequence pair).
    """
    existing_contig_names = existing_contig_names or set()
    issues = {}

    for group_label, paths in (("genbank", genbank_files), ("assembly", assembly_files)):
        per_path = []
        for path in paths:
            per_path.append((path, _scan_contig_names(path)))

        occurrences = {}
        for path, names in per_path:
            for n in names:
                occurrences.setdefault(n, []).append(path)
        for name, files in occurrences.items():
            if len(files) > 1:
                for fp in files:
                    issues.setdefault(name, []).append((group_label, fp))
            if name in existing_contig_names:
                issues.setdefault(name, []).append((group_label, files[0]))
                issues.setdefault(name, []).append(("existing-db", "<existing database>"))

    if issues:
        lines = [
            "ERROR: contig names must be globally unique across all input files.",
            "The following contig names appear in multiple sources:",
        ]
        for name in sorted(issues):
            seen = []
            for entry in issues[name]:
                if entry not in seen:
                    seen.append(entry)
            lines.append(f"  '{name}':")
            for label, path in seen:
                lines.append(f"    - {label}: {path}")
        lines.append("")
        lines.append("Rename the conflicting contigs in your input files and re-run.")
        sys.exit("\n".join(lines))


# CLI names → internal module names (stored in DB/Rust)
MODULE_ALIASES = {
    "coverage": "Coverage",
    "misalignment": "Misalignment",
    "rna": "RNA",
    "longreads": "Long-reads",
    "pairedreads": "Paired-reads",
    "phagetermini": "Phage termini",
}
VALID_MODULES = list(MODULE_ALIASES.keys())


def default_modules(view):
    """Both views default to coverage and misalignment only."""
    return [MODULE_ALIASES["coverage"], MODULE_ALIASES["misalignment"]]


def run_calculate_args(args):
    print(f"Running command: {' '.join(sys.argv)}", flush=True)

    genbank_path = getattr(args, 'genbank', None)
    assembly_path = getattr(args, 'assembly', None)
    is_extending = getattr(args, 'extend', False)
    view = getattr(args, 'view', 'contig')
    if getattr(args, 'blast', 'none') == 'mag' and view != 'mag':
        sys.exit("ERROR: --blast mag requires --view mag")

    # Handle optional bam_files
    bam_files = []
    if args.bam_files:
        if os.path.isdir(args.bam_files):
            bam_files = [os.path.join(args.bam_files, f) for f in os.listdir(args.bam_files) if f.endswith(".bam")]
            if not bam_files:
                print(f"WARNING: No .bam files found in directory '{args.bam_files}'", flush=True)
        elif os.path.isfile(args.bam_files):
            bam_files = [args.bam_files]
        else:
            sys.exit(f"ERROR: BAM path not found: {args.bam_files}")

    # Validate: need at least genbank OR bam_files
    if not bam_files and not genbank_path:
        sys.exit("ERROR: You must provide either --bam_files or --genbank (or both).")

    if not bam_files:
        print("No BAM files provided. Will only populate contig-level data from GenBank.", flush=True)

    # Resolve -g/-a as files or directories, build the MAG manifest, validate view-mode constraints.
    genbank_files, assembly_files, mag_manifest = resolve_mag_inputs(genbank_path, assembly_path, view)

    output_db = args.output
    existing_contig_names = set()

    # --- Extend mode validation ---
    if is_extending:
        if not os.path.exists(output_db):
            sys.exit(f"ERROR: Database '{output_db}' not found. --extend requires an existing database.")

        if not bam_files:
            sys.exit("ERROR: --extend requires BAM files to add new samples.")

        import duckdb
        conn = duckdb.connect(output_db, read_only=True)

        # Get existing sample names
        existing_samples = set()
        if conn.execute("SELECT 1 FROM information_schema.tables WHERE table_name = 'Sample'").fetchone():
            existing_samples = {r[0] for r in conn.execute("SELECT Sample_name FROM Sample").fetchall()}

        # Get existing contig names (used for cross-DB uniqueness check below)
        existing_contig_names = set()
        if conn.execute("SELECT 1 FROM information_schema.tables WHERE table_name = 'Contig'").fetchone():
            existing_contig_names = {r[0] for r in conn.execute("SELECT Contig_name FROM Contig").fetchall()}

        # Legacy fallback: interrupted databases can still list every variable.
        existing_modules = sorted({
            r[0] for r in conn.execute("SELECT DISTINCT Module FROM Variable").fetchall()
        } & set(MODULE_ALIASES.values()))

        # Read compression parameters from DB metadata (if present)
        db_metadata = {}
        if conn.execute("SELECT 1 FROM information_schema.tables WHERE table_name = 'Database_metadata'").fetchone():
            for row in conn.execute("SELECT Key, Value FROM Database_metadata").fetchall():
                db_metadata[row[0]] = row[1]

        conn.close()

        # Recorded modules describe what was requested, even before finalization
        # removes unused Variable entries after an interrupted calculation.
        if "Modules" in db_metadata:
            existing_modules = []
            for module in db_metadata["Modules"].split(","):
                module = module.strip()
                if not module:
                    continue
                canonical = module if module in MODULE_ALIASES.values() else MODULE_ALIASES.get(module.lower())
                if canonical is None:
                    sys.exit(f"ERROR: Unknown module in database metadata: {module}")
                if canonical not in existing_modules:
                    existing_modules.append(canonical)

        # Incomplete samples can be retried: Rust clears their partial payload
        # while keeping the existing Sample_id. Legacy untracked rows stay complete.
        recovery = duckdb.connect(output_db, read_only=True)
        try:
            if recovery.execute("SELECT 1 FROM information_schema.tables WHERE table_name='Sample_processing'").fetchone():
                retryable = _retryable_sample_names(recovery)
                existing_samples -= retryable
        finally:
            recovery.close()

        # Check for sample name collisions
        new_sample_names = [Path(bam).stem.replace("_with_MD", "") for bam in bam_files]
        for name in new_sample_names:
            if name in existing_samples:
                sys.exit(
                    f"ERROR: Sample '{name}' already exists in database.\n"
                    f"  If this is a different sample, rename your BAM file.\n"
                    f"  If it is the same sample with updated mappings, first run:\n"
                    f"    thebigbam remove-sample --db {output_db} --name {name}\n"
                    f"  Then re-run calculate --extend."
                )

        # Override modules with existing DB modules
        if args.modules is not None:
            print(f"WARNING: --modules is ignored in extend mode. Using modules from existing database: {', '.join(existing_modules)}", flush=True)
        requested_modules = existing_modules

        # Search mode is selected per invocation; extension defaults to no new searches.
        # Legacy Blast_enabled metadata describes prior work, not permission to search.
        blast_enabled = getattr(args, 'blast', 'none')

        # Compression parameters: use DB values if present, otherwise accept CLI values.
        # When DB has stored params (not purged), the user's CLI values are disregarded.
        has_db_params = "Coverage_percentage" in db_metadata
        if has_db_params:
            db_min_af = float(db_metadata.get("Min_aligned_fraction", args.min_aligned_fraction))
            db_min_cd = float(db_metadata.get("Min_coverage_depth", args.min_coverage_depth))
            db_cov_pct = float(db_metadata.get("Coverage_percentage", args.coverage_percentage))
            db_var_pct = float(db_metadata.get("Variation_percentage", args.variation_percentage))
            db_min_occ = int(float(db_metadata.get("Min_occurrences", args.min_occurrences)))
            overridden = []
            if args.min_aligned_fraction != db_min_af:
                overridden.append(f"--min_aligned_fraction ({args.min_aligned_fraction} -> {db_min_af:.0f})")
            if args.min_coverage_depth != db_min_cd:
                overridden.append(f"--min_coverage_depth ({args.min_coverage_depth} -> {db_min_cd:.0f})")
            if args.coverage_percentage != db_cov_pct:
                overridden.append(f"--coverage_percentage ({args.coverage_percentage} -> {db_cov_pct})")
            if args.variation_percentage != db_var_pct:
                overridden.append(f"--variation_percentage ({args.variation_percentage} -> {db_var_pct})")
            if args.min_occurrences != db_min_occ:
                overridden.append(f"--min_occurrences ({args.min_occurrences} -> {db_min_occ})")
            if overridden:
                print(f"WARNING: Using compression parameters from existing database. "
                      f"Your values will be disregarded: {', '.join(overridden)}", flush=True)
            args.min_aligned_fraction = db_min_af
            args.min_coverage_depth = db_min_cd
            args.coverage_percentage = db_cov_pct
            args.variation_percentage = db_var_pct
            args.min_occurrences = db_min_occ

        # Print warning
        print(
            "\nWARNING: Extending an existing database. Please ensure:\n"
            "  - Contig names are consistent between your former and new BAM mappings\n"
            "  - If you added custom variables or metadata for existing samples/contigs,\n"
            "    you will need to add them for the new data as well\n"
            "  - If new contigs are added, existing samples will NOT have mapping data\n"
            "    for those contigs. To add that data, remove those samples with\n"
            "    `thebigbam remove-sample` and re-add them with updated BAM mappings\n"
            "    that include the new contigs.\n",
            flush=True,
        )
    else:
        # Normal mode
        if os.path.exists(output_db):
            sys.exit(f"ERROR: Output file '{output_db}' already exists. Please provide a new path to avoid overwriting.")

        # Handle modules - if no BAM files, modules are ignored
        if args.modules is None:
            requested_modules = default_modules(view) if bam_files else []
        else:
            requested_modules = [m.strip().lower() for m in args.modules.split(",")]
            for module in requested_modules:
                if module not in MODULE_ALIASES:
                    sys.exit(f"ERROR: Unknown module '{module}'. Valid modules are: {', '.join(VALID_MODULES)}")
            requested_modules = [MODULE_ALIASES[m] for m in requested_modules]
            if not bam_files and requested_modules:
                print(f"WARNING: Modules {requested_modules} require BAM files - they will be skipped.", flush=True)
                requested_modules = []

    min_aligned_fraction = args.min_aligned_fraction
    min_coverage_depth = args.min_coverage_depth
    coverage_percentage = args.coverage_percentage
    n_cores = int(args.threads)

    # Enforce global uniqueness of contig names across all input files (and against the existing
    # DB in extend mode). Runs in both contig and MAG modes.
    validate_unique_contig_names(genbank_files, assembly_files, existing_contig_names)

    _enable_timing = getattr(args, 'diagnose', False)
    calculating_all_features_parallel(
        requested_modules, bam_files, output_db, min_aligned_fraction, min_coverage_depth, coverage_percentage,
        n_sample_cores=n_cores,
        sequencing_type=args.sequencing_type, genbank_path=genbank_path,
        assembly_path=assembly_path,
        extend_db=output_db if is_extending else None,
        min_occurrences=args.min_occurrences,
        enable_timing=_enable_timing,
        view=view,
        mag_manifest=mag_manifest,
        variation_percentage=args.variation_percentage,
        blast=blast_enabled if is_extending else getattr(args, 'blast', 'none'),
        command_line=' '.join(sys.argv),
        drop_empty_references=getattr(args, 'drop_empty_references', False),
        drop_empty_samples=getattr(args, 'drop_empty_samples', False),
    )


def main():
    print("Parsing arguments...", flush=True)
    parser = argparse.ArgumentParser(description="Parse input files.")
    add_calculate_args(parser)
    args = parser.parse_args()
    run_calculate_args(args)


if __name__ == "__main__":
    main()
