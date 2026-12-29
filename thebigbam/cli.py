import argparse
import sys
from importlib.metadata import PackageNotFoundError, version

from thebigbam.analysis import (
    annotations_per_CDS_per_contig,
    mapping_patterns_per_CDS_per_contig_per_sample,
)
from thebigbam.database import add_variable, calculating_data, database_getters, export_data, inspect_blob, purge_data
from thebigbam.database.diagnostics import add_diagnose, stage
from thebigbam.plotting import start_bokeh_server
from thebigbam.plotting.benchmark.replay import add_replay_args, run_replay
from thebigbam.plotting.settings.scenario import ScenarioFormatError, describe_scenario_file

# Import command modules so we can share arg definitions and run functions
from thebigbam.utils import (
    add_contig_annotations,
    add_contig_metadata,
    add_mag_metadata,
    add_sample_metadata,
    format_mapping,
    read_mapping,
)

ANALYSIS_SCRIPTS = {
    'cds-mapping-patterns': (
        'Export per-CDS mapping signals (coverage, mismatches, indels, clippings)',
        mapping_patterns_per_CDS_per_contig_per_sample,
    ),
    'cds-annotations': (
        'Export all annotation info per CDS (qualifiers, GC, coordinates)',
        annotations_per_CDS_per_contig,
    ),
}

SCRIPTS = {
    'mapping-per-sample': 'Map reads for a single sample',
    'format-mapping': 'Reformat an existing mapping file (sort, filter, index)',
    'calculate': "Run feature calculations over alignment files",
    'serve': "Start interactive Bokeh server",
    'replay-scenario': "(for developers) Replay a recorded plotting scenario and measure every step",
    'describe-scenario': "(for developers) Describe each numbered step in a scenario or benchmark result",

    'export': 'Export a metric as contig x sample matrix (TSV)',

    'add-sample-metadata': "Add sample metadata from CSV as new columns in Sample table",
    'add-contig-metadata': "Add contig metadata from CSV as new columns in Contig table",
    'add-mag-metadata': "Add MAG metadata from CSV as new columns in MAG table",
    'add-contig-annotations': 'Add qualifiers to annotation files from a CSV spreadsheet',
    'add-variable': "Add an external variable from CSV to DB",

    'remove-sample': 'Remove a sample and all its data from DB',
    'remove-contig': 'Remove a contig and all its data from DB',
    'remove-mag': 'Remove a MAG and all its data from DB',
    'remove-sample-metadata': 'Remove a user-added metadata column from Sample table',
    'remove-contig-metadata': 'Remove a user-added metadata column from Contig table',
    'remove-mag-metadata': 'Remove a user-added metadata column from MAG table',
    'remove-variable': "Remove a Custom variable from DB",

    'list-samples': 'List samples from DB',
    'list-contigs': 'List contigs from DB',
    'list-mags': 'List MAGs from DB',
    'list-sample-metadata': 'List user-added metadata columns on Sample table',
    'list-contig-metadata': 'List user-added metadata columns on Contig table',
    'list-mag-metadata': 'List user-added metadata columns on MAG table',
    'list-variables': 'List variables and metadata from DB',

    'inspect': 'List values taken by a feature in a given contig-sample pair (decode and display BLOB contents)',

    'purge-mapping-data': 'Strip mapping-derived data from DB, keeping genome/annotation data for reprocessing with --extend',
}


def _get_version():
    try:
        return version("thebigbam")
    except PackageNotFoundError:
        return "unknown"

def build_argparser():
    p = argparse.ArgumentParser(prog="thebigbam", description="theBIGbam command-line front-end")
    p.add_argument('--version', action='version', version=f'%(prog)s {_get_version()}')
    sub = p.add_subparsers(dest="cmd", required=True, metavar="COMMAND")

    # main commands
    sp = sub.add_parser('mapping-per-sample', help=SCRIPTS['mapping-per-sample'])
    read_mapping.add_mapping_per_sample_args(sp)

    sp = sub.add_parser('format-mapping', help=SCRIPTS['format-mapping'])
    format_mapping.add_format_mapping_args(sp)

    sp = sub.add_parser('calculate', help=SCRIPTS['calculate'])
    calculating_data.add_calculate_args(sp)

    sp = sub.add_parser('serve', help=SCRIPTS['serve'])
    start_bokeh_server.add_serve_args(sp)

    # export command
    sp = sub.add_parser('export', help=SCRIPTS['export'])
    export_data.add_export_args(sp)

    # adding data to the db
    sp = sub.add_parser('add-sample-metadata', help=SCRIPTS['add-sample-metadata'])
    add_sample_metadata.add_add_sample_metadata_args(sp)

    sp = sub.add_parser('add-contig-metadata', help=SCRIPTS['add-contig-metadata'])
    add_contig_metadata.add_add_contig_metadata_args(sp)

    sp = sub.add_parser('add-mag-metadata', help=SCRIPTS['add-mag-metadata'])
    add_mag_metadata.add_add_mag_metadata_args(sp)

    sp = sub.add_parser('add-contig-annotations', help=SCRIPTS['add-contig-annotations'])
    add_contig_annotations.add_add_contig_annotations_args(sp)

    sp = sub.add_parser('add-variable', help=SCRIPTS['add-variable'])
    add_diagnose(sp)
    add_variable.add_add_variable_args(sp)

    # removing data from the db
    sp = sub.add_parser('remove-sample', help=SCRIPTS['remove-sample'])
    add_diagnose(sp)
    sp.add_argument('-d', '--db', required=True)
    sp.add_argument('--name', required=True, help='Name of the sample to remove')

    sp = sub.add_parser('remove-contig', help=SCRIPTS['remove-contig'])
    add_diagnose(sp)
    sp.add_argument('-d', '--db', required=True)
    sp.add_argument('--name', required=True, help='Name of the contig to remove')

    sp = sub.add_parser('remove-mag', help=SCRIPTS['remove-mag'])
    add_diagnose(sp)
    sp.add_argument('-d', '--db', required=True)
    sp.add_argument('--name', required=True, help='Name of the MAG to remove')

    sp = sub.add_parser('remove-sample-metadata', help=SCRIPTS['remove-sample-metadata'])
    sp.add_argument('-d', '--db', required=True)
    sp.add_argument('--colname', required=True, help='Name of the column to remove')

    sp = sub.add_parser('remove-contig-metadata', help=SCRIPTS['remove-contig-metadata'])
    sp.add_argument('-d', '--db', required=True)
    sp.add_argument('--colname', required=True, help='Name of the column to remove')

    sp = sub.add_parser('remove-mag-metadata', help=SCRIPTS['remove-mag-metadata'])
    sp.add_argument('-d', '--db', required=True)
    sp.add_argument('--colname', required=True, help='Name of the column to remove')

    sp = sub.add_parser('remove-variable', help=SCRIPTS['remove-variable'])
    add_variable.add_remove_variable_args(sp)

    # database inspection
    sp = sub.add_parser('list-samples', help=SCRIPTS['list-samples'])
    add_diagnose(sp)
    sp.add_argument('-d', '--db', required=True)

    sp = sub.add_parser('list-contigs', help=SCRIPTS['list-contigs'])
    add_diagnose(sp)
    sp.add_argument('-d', '--db', required=True)

    sp = sub.add_parser('list-mags', help=SCRIPTS['list-mags'])
    add_diagnose(sp)
    sp.add_argument('-d', '--db', required=True)

    sp = sub.add_parser('list-sample-metadata', help=SCRIPTS['list-sample-metadata'])
    sp.add_argument('-d', '--db', required=True)

    sp = sub.add_parser('list-contig-metadata', help=SCRIPTS['list-contig-metadata'])
    sp.add_argument('-d', '--db', required=True)

    sp = sub.add_parser('list-mag-metadata', help=SCRIPTS['list-mag-metadata'])
    sp.add_argument('-d', '--db', required=True)

    sp = sub.add_parser('list-variables', help=SCRIPTS['list-variables'])
    sp.add_argument('-d', '--db', required=True)
    sp.add_argument('--detailed', action='store_true', help='Enable detailed output')

    # inspect command
    sp = sub.add_parser('inspect', help=SCRIPTS['inspect'])
    add_diagnose(sp)
    inspect_blob.add_inspect_args(sp)

    # purge command
    sp = sub.add_parser('purge-mapping-data', help=SCRIPTS['purge-mapping-data'])
    purge_data.add_purge_args(sp)

    # analysis subcommand group
    analysis_parser = sub.add_parser('analysis', help='Run analysis scripts on a theBIGbam database')
    analysis_sub = analysis_parser.add_subparsers(dest="analysis_cmd", required=True)
    for name, (desc, module) in ANALYSIS_SCRIPTS.items():
        asp = analysis_sub.add_parser(name, help=desc,
                                      description=getattr(module, 'DESCRIPTION', desc),
                                      formatter_class=argparse.RawDescriptionHelpFormatter)
        add_diagnose(asp)
        module.add_args(asp)

    # Developer utilities intentionally appear last in top-level help.
    sp = sub.add_parser('replay-scenario', help=SCRIPTS['replay-scenario'])
    add_replay_args(sp)

    sp = sub.add_parser('describe-scenario', help=SCRIPTS['describe-scenario'])
    sp.add_argument('scenario', metavar='FILE', help='Scenario or augmented benchmark-result JSON file')

    return p

def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    parser = build_argparser()
    args = parser.parse_args(argv)

    with stage(getattr(args, "diagnose", False) and args.cmd != "purge-mapping-data", "Total"):
        return _dispatch(args)


def _dispatch(args):
    # Dispatch to module run functions (shared-args approach)
    if args.cmd == 'mapping-per-sample':
        try:
            return read_mapping.run_mapping_per_sample(args)
        except Exception as e:
            print(f"Error running mapping-per-sample: {e}", flush=True)
            return 2

    if args.cmd == 'format-mapping':
        try:
            return format_mapping.run_format_mapping(args)
        except Exception as e:
            print(f"Error running format-mapping: {e}", flush=True)
            return 2

    if args.cmd == 'calculate':
        return calculating_data.run_calculate_args(args)

    if args.cmd == 'serve':
        return start_bokeh_server.run_serve(args)

    if args.cmd == 'replay-scenario':
        return run_replay(args)

    if args.cmd == 'describe-scenario':
        try:
            for line in describe_scenario_file(args.scenario):
                print(line)
            return 0
        except ScenarioFormatError as error:
            print(f"Error describing scenario: {error}", file=sys.stderr, flush=True)
            return 2

    if args.cmd == 'export':
        return export_data.run_export(args)
    
    # adding data to the db (call into package functions)
    if args.cmd == 'add-sample-metadata':
        return add_sample_metadata.run_add_sample_metadata(args)

    if args.cmd == 'add-contig-metadata':
        return add_contig_metadata.run_add_contig_metadata(args)

    if args.cmd == 'add-mag-metadata':
        return add_mag_metadata.run_add_mag_metadata(args)

    if args.cmd == 'add-contig-annotations':
        return add_contig_annotations.run_add_contig_annotations(args)

    if args.cmd == 'add-variable':
        return add_variable.run_add_variable(args)

    # removing data from the db (call into package functions)
    if args.cmd == 'remove-sample-metadata':
            try:

                database_getters.remove_sample_metadata(args.db, args.colname)
                return 0
            except Exception as e:
                print(f"Error removing sample metadata: {e}", flush=True)
                return 2

    if args.cmd == 'remove-contig-metadata':
        try:

            database_getters.remove_contig_metadata(args.db, args.colname)
            return 0
        except Exception as e:
            print(f"Error removing contig metadata: {e}", flush=True)
            return 2

    if args.cmd == 'remove-mag-metadata':
        try:

            database_getters.remove_mag_metadata(args.db, args.colname)
            return 0
        except Exception as e:
            print(f"Error removing MAG metadata: {e}", flush=True)
            return 2

    if args.cmd == 'remove-sample':
        try:

            database_getters.remove_sample(args.db, args.name, args.diagnose)
            return 0
        except Exception as e:
            print(f"Error removing sample: {e}", flush=True)
            return 2

    if args.cmd == 'remove-contig':
        try:

            database_getters.remove_contig(args.db, args.name, args.diagnose)
            return 0
        except Exception as e:
            print(f"Error removing contig: {e}", flush=True)
            return 2

    if args.cmd == 'remove-mag':
        try:

            database_getters.remove_mag(args.db, args.name, args.diagnose)
            return 0
        except Exception as e:
            print(f"Error removing MAG: {e}", flush=True)
            return 2
        
    if args.cmd == 'remove-variable':
        return add_variable.run_remove_variable(args)

    # DB inspection commands (call into package functions)
    if args.cmd == 'list-samples':
        try:

            database_getters.list_samples(args.db)
            return 0
        except Exception as e:
            print(f"Error listing samples: {e}", flush=True)
            return 2

    if args.cmd == 'list-contigs':
        try:

            database_getters.list_contigs(args.db)
            return 0
        except Exception as e:
            print(f"Error listing contigs: {e}", flush=True)
            return 2

    if args.cmd == 'list-mags':
        try:

            database_getters.list_mags_cli(args.db)
            return 0
        except Exception as e:
            print(f"Error listing MAGs: {e}", flush=True)
            return 2

    if args.cmd == 'list-sample-metadata':
        try:

            database_getters.list_sample_metadata(args.db)
            return 0
        except Exception as e:
            print(f"Error listing sample metadata: {e}", flush=True)
            return 2

    if args.cmd == 'list-contig-metadata':
        try:

            database_getters.list_contig_metadata(args.db)
            return 0
        except Exception as e:
            print(f"Error listing contig metadata: {e}", flush=True)
            return 2

    if args.cmd == 'list-mag-metadata':
        try:

            database_getters.list_mag_metadata(args.db)
            return 0
        except Exception as e:
            print(f"Error listing MAG metadata: {e}", flush=True)
            return 2

    if args.cmd == 'purge-mapping-data':
        return purge_data.run_purge(args)

    if args.cmd == 'inspect':
        return inspect_blob.run_inspect(args)

    if args.cmd == 'analysis':
        _, module = ANALYSIS_SCRIPTS[args.analysis_cmd]
        return module.run(args)

    if args.cmd == 'list-variables':
            try:

                database_getters.list_variables(args.db, args.detailed)
                return 0
            except Exception as e:
                print(f"Error listing variables: {e}", flush=True)
                return 2

    # fallback
    print("Unknown command", args.cmd, flush=True)
    return 2

if __name__ == '__main__':
    raise SystemExit(main())
