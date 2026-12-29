import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import warnings
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path
from typing import Optional

import pysam
from Bio import SeqIO

from thebigbam.utils.convert_circular_bam import convert_circular_bam

FASTA_EXTS = ('.fa', '.fasta', '.fna')

MAPPER_CHOICES = [
    'minimap2-sr', 'bwa-mem2',
    'minimap2-ont', 'minimap2-pb', 'minimap2-hifi',
    'minimap2-no-preset', 'minimap2-sr-secondary',
]

def _resolve_assembly(raw_path: str):
    """Resolve an assembly path that may be a file or a directory.

    Returns (assembly_path: Path, temp_file: Optional[Path]).
    When a directory is given the FASTA files inside are concatenated into a
    temporary file; the caller must delete it when done.
    """
    p = Path(raw_path)
    if not p.exists():
        sys.exit(f"ERROR: Assembly path not found: {raw_path}")

    if p.is_file():
        if not p.name.lower().endswith(FASTA_EXTS):
            sys.exit(f"ERROR: Unsupported assembly file format. Supported extensions: {', '.join(FASTA_EXTS)}")
        return p, None

    fasta_files = sorted(f for f in p.iterdir() if f.is_file() and f.name.lower().endswith(FASTA_EXTS))
    if not fasta_files:
        sys.exit(f"ERROR: No FASTA files (extensions {FASTA_EXTS}) found in directory '{raw_path}'.")

    print(f"Assembly directory: concatenating {len(fasta_files)} FASTA file(s) into a single reference.", flush=True)
    tmp = Path(tempfile.mkstemp(prefix="assembly_concat_", suffix=".fasta")[1])
    with tmp.open("wb") as out:
        for fa in fasta_files:
            with fa.open("rb") as inp:
                shutil.copyfileobj(inp, out)
    return tmp, tmp


def _double_fasta(in_path: Path, out_path: Path) -> None:
    records = list(SeqIO.parse(str(in_path), "fasta"))
    with out_path.open("w") as fh:
        for rec in records:
            rec.seq = rec.seq + rec.seq
            SeqIO.write(rec, fh, "fasta")

def _validate_read_inputs(args):
    """Validate read-input constraints that argparse cannot express."""
    if getattr(args, 'read2', None) and not getattr(args, 'read1', None):
        raise ValueError("-r2/--read2 requires -r1/--read1")

def _validate_extra_params(args):
    """Warn if mapper-specific extra params don't match the chosen mapper."""
    mapper = args.mapper
    if getattr(args, 'bwa_params', None) and mapper.startswith('minimap2'):
        warnings.warn(f"--bwa-params ignored: mapper is '{mapper}' (not bwa-mem2)")
    if getattr(args, 'minimap2_params', None) and mapper == 'bwa-mem2':
        warnings.warn(f"--minimap2-params ignored: mapper is '{mapper}' (not minimap2)")

def add_mapping_per_sample_args(parser):
    parser.add_argument('-t', '--threads', type=int, default=4, help='Threads to pass to mapper and samtools (default: 4)')
    reads_group = parser.add_mutually_exclusive_group(required=True)
    reads_group.add_argument('-r1', '--read1', help='Read1 (fastq/fastq.gz)')
    reads_group.add_argument('--interleaved', help='Interleaved paired-end reads (fastq/fastq.gz; alternative to -r1/-r2)')
    parser.add_argument('-r2', '--read2', help='Read2 for paired-end reads (fastq/fastq.gz)')
    parser.add_argument('-a', '--assembly', required=True, help='Path to assembly FASTA FILE or DIRECTORY (.fa, .fasta, .fna).')
    parser.add_argument('-o', '--output', required=True, help='Output BAM path (will be written)')
    parser.add_argument('--mapper', choices=MAPPER_CHOICES, default='minimap2-sr-secondary', help='Mapper and preset to use. Default: short-read preset minimap2-sr-secondary that uses the same options as -ax sr but keeping secondary reads')
    parser.add_argument('--circular', action='store_true', help='Concatenate each contig to itself during the mapping to circularize it')
    parser.add_argument('--keep-unmapped', action='store_true', help='Keep unmapped reads in the output BAM (default: discard them)')
    parser.add_argument('--minimap2-params', dest='minimap2_params', default=None, help='Extra parameters for minimap2 (e.g., --minimap2-params "--secondary=no -N5")')
    parser.add_argument('--bwa-params', dest='bwa_params', default=None, help='Extra parameters for bwa-mem2 (e.g., --bwa-params "-M -B6")')
    parser.add_argument('--min-read-percent-identity', type=float, default=0.0, dest='min_read_percent_identity',
        help='Exclude reads by overall percent identity e.g. 95 for 95%%. [default: 0 (disabled)]')
    parser.add_argument('--min-read-aligned-percent', type=float, default=0.0, dest='min_read_aligned_percent',
        help='Exclude reads by percent aligned bases e.g. 95 means 95%% of the read\'s bases must be aligned. [default: 0 (disabled)]')

def run_mapping_per_sample(args):
    _validate_read_inputs(args)
    _validate_extra_params(args)

    assembly_path, assembly_tmp = _resolve_assembly(args.assembly)

    read1 = Path(args.read1) if getattr(args, 'read1', None) else None
    read2 = Path(args.read2) if getattr(args, 'read2', None) else None
    interleaved = Path(args.interleaved) if getattr(args, 'interleaved', None) else None
    minimap2_params = getattr(args, 'minimap2_params', None)
    bwa_params = getattr(args, 'bwa_params', None)

    try:
        return map_with_mapper(
            args.threads,
            assembly_path,
            args.mapper,
            read1,
            read2,
            Path(args.output),
            circular=bool(getattr(args, 'circular', False)),
            keep_unmapped=bool(getattr(args, 'keep_unmapped', False)),
            interleaved=interleaved,
            minimap2_params=minimap2_params,
            bwa_params=bwa_params,
            min_read_percent_identity=getattr(args, 'min_read_percent_identity', 0.0),
            min_read_aligned_percent=getattr(args, 'min_read_aligned_percent', 0.0),
        ) or 0
    finally:
        if assembly_tmp:
            try:
                assembly_tmp.unlink()
            except OSError:
                pass

def _get_version() -> str:
    """Get theBIGbam version from pyproject.toml or fallback."""
    try:
        from importlib.metadata import PackageNotFoundError, version
        return version("thebigbam")
    except PackageNotFoundError:
        return "unknown"


def _count_input(path, output=None):
    reads = bases = 0
    try:
        with pysam.FastxFile(str(path), persist=False) as records:
            for record in records:
                reads += 1
                bases += len(record.sequence)
                if output is not None:
                    output.write(str(record).encode() + b"\n")
    finally:
        if output is not None:
            output.close()
    return reads, bases


def _input_totals(counts, interleaved):
    reads = sum(n for n, _ in counts)
    bases = sum(n for _, n in counts)
    if len(counts) == 2 and counts[0][0] != counts[1][0]:
        raise ValueError("R1 and R2 have different read counts")
    if interleaved and reads % 2:
        raise ValueError("Interleaved input has an odd number of reads")
    return reads, bases, reads // 2 if interleaved or len(counts) == 2 else 0


def _map_and_count(mapper_cmd, paths, view_cmd, sort_cmd, stream):
    # Minimap2 may reopen its inputs for each part of a split reference index.
    # In that case keep the original paths seekable and count separately.
    with ExitStack() as stack:
        readers, outputs = [], []
        if stream and Path("/dev/fd").is_dir():
            for _ in paths:
                r, w = os.pipe()
                readers.append(stack.enter_context(os.fdopen(r, "rb")))
                outputs.append(stack.enter_context(os.fdopen(w, "wb", buffering=262144)))
            mapper_cmd = mapper_cmd[:-len(paths)] + [f"/dev/fd/{f.fileno()}" for f in readers]
        else:
            outputs = [None] * len(paths)

        with ThreadPoolExecutor(max_workers=len(paths)) as pool:
            with subprocess.Popen(mapper_cmd, stdout=subprocess.PIPE,
                                  pass_fds=[f.fileno() for f in readers]) as mapper:
                for reader in readers:
                    reader.close()
                jobs = [pool.submit(_count_input, path, out) for path, out in zip(paths, outputs)]
                with subprocess.Popen(view_cmd, stdin=mapper.stdout, stdout=subprocess.PIPE) as view:
                    mapper.stdout.close()
                    try:
                        subprocess.run(sort_cmd, stdin=view.stdout, check=True)
                    finally:
                        view.stdout.close()
            for proc in (mapper, view):
                if proc.returncode:
                    raise subprocess.CalledProcessError(proc.returncode, proc.args)
            return [job.result() for job in jobs]


def _inject_bam_headers(bam_path: Path, circular: bool, threads: int, command_line: str,
                        totals: Optional[tuple[int, int, int]] = None) -> None:
    """Inject @PG and @CO headers into a BAM file using samtools reheader."""
    version = _get_version()

    # Read existing header
    result = subprocess.run(
        ["samtools", "view", "-H", str(bam_path)],
        capture_output=True, text=True, check=True,
    )
    header_lines = result.stdout.rstrip("\n").split("\n")

    # Reformatting an existing BAM must preserve the original library totals
    # and circularity. Use a unique program ID across repeated formatting.
    ids = {field[3:] for line in header_lines if line.startswith("@PG\t")
           for field in line.split("\t") if field.startswith("ID:")}
    program = "theBIGbam"
    suffix = 0
    while program in ids:
        suffix += 1
        program = f"theBIGbam.{suffix}"
    header_lines.append(f"@PG\tID:{program}\tPN:theBIGbam\tVN:{version}\tCL:{command_line}")
    if not any(line.startswith("@CO\ttheBIGbam:circular=") for line in header_lines):
        header_lines.append(f"@CO\ttheBIGbam:circular={str(circular).lower()}")
    if totals is not None:
        header_lines = [line for line in header_lines if not line.startswith("@CO\ttheBIGbam:fastq=")]
        reads, bases, pairs = totals
        header_lines.append(f"@CO\ttheBIGbam:fastq={reads},{bases},{pairs}")
    new_header = "\n".join(header_lines) + "\n"

    # Keep the replacement on the output filesystem to avoid a second BAM copy.
    with tempfile.TemporaryDirectory(dir=bam_path.parent, prefix=".thebigbam-header-") as tmp:
        header_file = Path(tmp) / "header.sam"
        header_file.write_text(new_header)
        reheadered_bam = Path(tmp) / "reheader.bam"
        with reheadered_bam.open("wb") as out:
            subprocess.run(["samtools", "reheader", str(header_file), str(bam_path)], stdout=out, check=True)
        reheadered_bam.replace(bam_path)


def map_with_mapper(threads: int, assembly_file: Path, mapper: str, read1: Optional[Path],
                      read2: Optional[Path], output_file: Path, circular: bool = False,
                      keep_unmapped: bool = False, interleaved: Optional[Path] = None,
                      minimap2_params: Optional[str] = None, bwa_params: Optional[str] = None,
                      min_read_percent_identity: float = 0.0,
                      min_read_aligned_percent: float = 0.0) -> None:
    """Run mapper + samtools pipeline and produce final indexed BAM at `output_file`."""

    # Executable check based on mapper
    if mapper.startswith('minimap2'):
        for exe in ("minimap2", "samtools"):
            if shutil.which(exe) is None:
                raise FileNotFoundError(f"Required executable not found on PATH: {exe}")
    elif mapper == 'bwa-mem2':
        for exe in ("bwa-mem2", "samtools"):
            if shutil.which(exe) is None:
                raise FileNotFoundError(f"Required executable not found on PATH: {exe}")

    assembly = Path(assembly_file)
    if not assembly.exists():
        raise FileNotFoundError(f"Assembly file not found: {assembly}")

    work_assembly = assembly
    temp_files = []
    bwa_index_sidecars = []
    split_prefix = None
    try:
        if circular:
            doubled = Path(tempfile.mkstemp(prefix=assembly.stem + "_doubled_", suffix=".fasta")[1])
            _double_fasta(assembly, doubled)
            work_assembly = doubled
            temp_files.append(doubled)

        # bwa-mem2 indexing
        if mapper == 'bwa-mem2':
            bwa_index_cmd = ["bwa-mem2", "index", str(work_assembly)]
            print("COMMAND_INDEX:", " ".join(bwa_index_cmd), flush=True)
            subprocess.run(bwa_index_cmd, check=True)
            # Track sidecar files for cleanup in circular mode
            if circular:
                for ext in ('.amb', '.ann', '.bwt', '.pac', '.sa', '.0123', '.bwt.2bit.64'):
                    sidecar = Path(str(work_assembly) + ext)
                    if sidecar.exists():
                        bwa_index_sidecars.append(sidecar)

        # Build mapper command
        reads_args = []
        if interleaved:
            reads_args = [str(interleaved)]
        elif read1 and read2:
            reads_args = [str(read1), str(read2)]
        elif read1:
            reads_args = [str(read1)]

        extra_params = []
        if mapper.startswith('minimap2') and minimap2_params:
            extra_params = shlex.split(minimap2_params)
        elif mapper == 'bwa-mem2' and bwa_params:
            extra_params = shlex.split(bwa_params)

        # With --split-prefix, minimap2 rereads FASTQs even for a single index part.
        split_possible = mapper.startswith("minimap2") and (
            work_assembly.stat().st_size >= 4_000_000_000
            or any(arg.startswith("-I") for arg in extra_params)
        )
        if split_possible:
            split_prefix = str(Path(tempfile.mkdtemp(prefix="mm2_split_")) / "part")
        split_args = ["--split-prefix", split_prefix] if split_possible else []

        if mapper == 'minimap2-sr':
            mapper_cmd = ["minimap2", "-ax", "sr", "-t", str(threads)] + split_args + extra_params + [str(work_assembly)] + reads_args
        elif mapper == 'minimap2-sr-secondary':
            mapper_cmd = [
                "minimap2", "-a", "-k21", "-w11", "--sr", "--frag=yes", "-A2", "-B8",
                "-O12,32", "-E2,1", "-r100", "-p.5", "-N20", "-f1000,5000", "-n2",
                "-m25", "-s40", "-g100", "-2K50m", "--heap-sort=yes", "--secondary=yes",
                "-t", str(threads),
            ] + split_args + extra_params + [str(work_assembly)] + reads_args
        elif mapper == 'minimap2-ont':
            mapper_cmd = ["minimap2", "-ax", "map-ont", "-t", str(threads)] + split_args + extra_params + [str(work_assembly)] + reads_args
        elif mapper == 'minimap2-pb':
            mapper_cmd = ["minimap2", "-ax", "map-pb", "-t", str(threads)] + split_args + extra_params + [str(work_assembly)] + reads_args
        elif mapper == 'minimap2-hifi':
            mapper_cmd = ["minimap2", "-ax", "map-hifi", "-t", str(threads)] + split_args + extra_params + [str(work_assembly)] + reads_args
        elif mapper == 'minimap2-no-preset':
            mapper_cmd = ["minimap2", "-a", "-t", str(threads)] + split_args + extra_params + [str(work_assembly)] + reads_args
        elif mapper == 'bwa-mem2':
            mapper_cmd = ["bwa-mem2", "mem", "-t", str(threads)]
            if interleaved:
                mapper_cmd.append("-p")
            mapper_cmd += extra_params + [str(work_assembly)] + reads_args
        else:
            raise ValueError(f"Unknown mapper: {mapper}")

        sorted_bam = Path(tempfile.mkstemp(prefix=output_file.stem + "_sorted_", suffix=".bam")[1])

        temp_files.append(sorted_bam)

        # Build optional per-read quality filter expressions for samtools view -e
        _identity_expr = ""
        _aligned_expr = ""
        if min_read_percent_identity > 0.0:
            _identity_expr = f"(qlen-[NM])*100/qlen>={min_read_percent_identity}"
        if min_read_aligned_percent > 0.0:
            _aligned_expr = f"(qlen-sclen)*100/qlen>={min_read_aligned_percent}"
        _combined_expr = " && ".join(e for e in [_identity_expr, _aligned_expr] if e)

        # Pipe: mapper | samtools view -bS -F 4 | samtools sort -o sorted_bam
        # Filtering is applied as a separate step so we can report how many reads
        # were excluded by each criterion.
        view_cmd = ["samtools", "view", "-@", str(threads), "-bS", "-"]
        if not keep_unmapped:
            view_cmd[-1:-1] = ["-F", "4"]
        sort_cmd = ["samtools", "sort", "-@", str(threads), "-o", str(sorted_bam), "-"]
        print("COMMAND_MAP:", " ".join(mapper_cmd), flush=True)
        print("COMMAND_VIEW:", " ".join(view_cmd), flush=True)
        print("COMMAND_SORT:", " ".join(sort_cmd), flush=True)

        counts = _map_and_count(mapper_cmd, reads_args, view_cmd, sort_cmd, not split_possible)
        totals = _input_totals(counts, interleaved is not None)

        # Apply per-read quality filters (if any) and report filtering stats
        if _combined_expr:
            # Count total reads before filtering
            total_before = int(subprocess.run(
                ["samtools", "view", "-@", str(threads), "-c", str(sorted_bam)],
                capture_output=True, text=True, check=True,
            ).stdout.strip())

            # Apply combined filter
            filtered_bam = Path(tempfile.mkstemp(prefix=output_file.stem + "_filtered_", suffix=".bam")[1])
            filter_cmd = ["samtools", "view", "-@", str(threads), "-b", "-e", _combined_expr, "-o", str(filtered_bam), str(sorted_bam)]
            print("COMMAND_FILTER:", " ".join(filter_cmd), flush=True)
            subprocess.run(filter_cmd, check=True)

            total_after = int(subprocess.run(
                ["samtools", "view", "-@", str(threads), "-c", str(filtered_bam)],
                capture_output=True, text=True, check=True,
            ).stdout.strip())
            excluded_total = total_before - total_after
            filters_used = []
            if _identity_expr:
                filters_used.append(f"--min-read-percent-identity {min_read_percent_identity}%")
            if _aligned_expr:
                filters_used.append(f"--min-read-aligned-percent {min_read_aligned_percent}%")
            print(f"Read filtering ({' + '.join(filters_used)}): {excluded_total}/{total_before} reads excluded ({total_after} remaining)", flush=True)

            # Replace sorted_bam with filtered result
            shutil.move(str(filtered_bam), str(sorted_bam))

        # Add MD tags and write final BAM (suppress warnings about secondary/supplementary alignments)
        with output_file.open("wb") as outfh:
            subprocess.run(
                ["samtools", "calmd", "-@", str(threads), "-b", str(sorted_bam), str(work_assembly)],
                stdout=outfh,
                stderr=subprocess.DEVNULL,
                check=True
            )

        # Inject @PG and @CO metadata headers
        cmd_parts = [mapper, str(assembly)]
        if read1:
            cmd_parts.extend(["-r1", str(read1)])
        if read2:
            cmd_parts.extend(["-r2", str(read2)])
        if interleaved:
            cmd_parts.extend(["--interleaved", str(interleaved)])
        if circular:
            cmd_parts.append("--circular")
        command_line = "thebigbam mapping-per-sample " + " ".join(cmd_parts)
        _inject_bam_headers(output_file, circular, threads, command_line, totals)

        # Circular conversion already indexes the final coordinate-sorted BAM.
        if circular:
            convert_circular_bam(output_file, output_file, threads=threads)
        else:
            subprocess.run(["samtools", "index", "-@", str(threads), str(output_file)], check=True)

    finally:
        # cleanup temporary files
        for f in temp_files:
            try:
                Path(f).unlink()
            except OSError:
                pass
        if split_prefix:
            shutil.rmtree(Path(split_prefix).parent, ignore_errors=True)
        for f in bwa_index_sidecars:
            try:
                f.unlink()
            except OSError:
                pass

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Map reads and produce MD-tagged indexed BAM")
    add_mapping_per_sample_args(parser)
    args = parser.parse_args()
    run_mapping_per_sample(args)
