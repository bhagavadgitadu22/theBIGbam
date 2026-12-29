"""Optional command timings. Never mix diagnostics with streamed TSV output."""
import sys
from contextlib import contextmanager
from time import perf_counter


def add_diagnose(parser):
    parser.add_argument("--diagnose", action="store_true", help="Report operation timings on stderr.")


@contextmanager
def stage(enabled, label, *, stream=None):
    if not enabled:
        yield
        return
    print(f"[diagnose] {label} ...", file=stream or sys.stderr, flush=True)
    start = perf_counter()
    try:
        yield
    except BaseException:
        status = "failed after"
        raise
    else:
        status = "completed in"
    finally:
        print(f"[diagnose] {label} {status} {perf_counter() - start:.3f} s", file=stream or sys.stderr, flush=True)
