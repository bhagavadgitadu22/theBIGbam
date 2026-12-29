from thebigbam.utils.metadata_helpers import add_metadata_args, run_metadata


def add_add_contig_metadata_args(parser):
    add_metadata_args(parser, "Contig")


def run_add_contig_metadata(args):
    return run_metadata(args, "Contig")
