from thebigbam.utils.metadata_helpers import add_metadata_args, run_metadata


def add_add_sample_metadata_args(parser):
    add_metadata_args(parser, "Sample")


def run_add_sample_metadata(args):
    return run_metadata(args, "Sample")
