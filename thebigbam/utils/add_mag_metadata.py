from thebigbam.utils.metadata_helpers import add_metadata_args, run_metadata


def add_add_mag_metadata_args(parser):
    add_metadata_args(parser, "MAG")


def run_add_mag_metadata(args):
    return run_metadata(args, "MAG")
