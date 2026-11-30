from globsim.LazyLoader import LazyLoader
# Lazy load the modules to avoid circular imports
globsim_convert = LazyLoader("globsim.convert")

export_styles = {"geotop": "globsim_to_geotop",
                 "classicmet": "globsim_to_classic_met",
                 "svs2" : "globsim_to_svs2",
                 "classic": "globsim_to_classic",
                 "freethaw": "globsim_to_freethaw"}

import argparse


def add_convert_arguments(parser: argparse.ArgumentParser):
    """Arguments for 'globsim convert' (shared by the main CLI and this module)."""
    parser.add_argument('-f', "--file", dest='file', default=None, required=True, type=str,
                        help="Path to scaled Globsim *.nc file")
    parser.add_argument('-F', "--format", dest='format', default=None, required=True, type=str, choices=export_styles.keys(),
                        help=f"What kind of output to generate. Chosen from {list(export_styles.keys())}")
    parser.add_argument('-o', "--output", dest='output', default=None, required=True, type=str,
                        help="Output directory to write new files")
    parser.add_argument('-s', "--site", dest='site', default=None, nargs="*", type=str,
                        help="(optional) The name of the site you want to export. If not provided, all sites will be exported")
    parser.add_argument('-p', "--profile", dest='profile', default=None, type=str,
                        help="Path to a complete 'export profile' TOML file. If not given, the packaged default is used, "
                             "with sections overridden by ~/.globsim/<format>_userprofile.toml if it exists")
    parser.add_argument('-S', "--start", dest='start', default=None, type=str,
                        help="First date to include in export (YYYY-MM-DD). If not provided, the first date in the file will be used.")
    parser.add_argument('-E', "--end", dest='end', default=None, type=str,
                        help="Last date to include in export (YYYY-MM-DD). If not provided, the last date in the file will be used.")

    strictness = parser.add_mutually_exclusive_group()
    strictness.add_argument("--strict", dest='strict', action='store_const', const=True, default=None,
                            help="Stop with an error if a range check in the export profile fails (default)")
    strictness.add_argument("--force", dest='strict', action='store_const', const=False,
                            help="Write files even if range checks fail; problems are logged as errors. "
                                 "For geotop, variables missing from the scaled file are also left out instead of stopping.")


def main(args):
    export_function = getattr(globsim_convert, export_styles[args.format])
    strict = getattr(args, "strict", None)

    export_function(ncd=args.file,
                    out_dir=args.output,
                    site=args.site,
                    export_profile=args.profile,
                    start=args.start,
                    end=args.end,
                    strict=True if strict is None else strict)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Export globsim data to desired format",
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    add_convert_arguments(parser)

    args = parser.parse_args()

    main(args)
