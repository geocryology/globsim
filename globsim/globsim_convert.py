from globsim.LazyLoader import LazyLoader
# Lazy load the modules to avoid circular imports
globsim_convert = LazyLoader("globsim.convert")
#from globsim.convert.exporttools import (globsim_to_geotop, globsim_to_classic_met, 
#globsim_to_freethaw)

export_styles = {"geotop": "globsim_to_geotop",
                 "classicmet": "globsim_to_classic_met",
                 "svs2" : "globsim_to_svs2",
                 "classic": "globsim_to_classic",
                 "freethaw": "globsim_to_freethaw"}

import argparse

def main(args):
    source_file = args.file
    dest_directory = args.output
    export_type = args.format
    site = args.site
    export_profile = args.profile
    start = args.start
    end = args.end

    if export_type == "geotop":
        globsim_convert.globsim_to_geotop(ncd=source_file,
                          out_dir=dest_directory,
                          export_profile=export_profile,
                          site=site,
                          start=start,
                          end=end   )

    elif export_type == "classicmet":
        globsim_convert.globsim_to_classic_met(ncd=source_file,
                               out_dir=dest_directory,
                               site=site,
                               export_profile=export_profile,
                               start=start,
                               end=end)
        
    elif export_type == "svs2":
        globsim_convert.globsim_to_svs2(ncd=source_file,
                               out_dir=dest_directory,
                               site=site,
                               start=start,
                               end=end)
        
    elif export_type == "classic":
        globsim_convert.globsim_to_classic(ncd=source_file,
                           out_dir=dest_directory,
                           export_profile=export_profile,
                           site=site,
                           start=start,
                           end=end)

    elif export_type == "freethaw":
        globsim_convert.globsim_to_freethaw(ncd=source_file,
                            out_dir=dest_directory,
                            site=site,
                            start=start,
                            end=end)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Export globsim data to desired format",
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('-f', "--file", dest='file', default=None, required=True, type=str, help="Path to scaled Globsim file")
    parser.add_argument('-F', "--format", dest='format', default=None, required=True, type=str, choices=export_styles.keys(), help=f"What kind of output to generate. Chosen from {export_styles.keys()}")
    parser.add_argument('-o', "--output", dest='output', default=None, type=str, help="Output directory to write new files")
    parser.add_argument('-p', "--profile", dest='profile', default=None, type=str, help="Path to a complete 'export profile' TOML file. If not given, the packaged default is used, with sections overridden by ~/.globsim/<format>_userprofile.toml if it exists")
    parser.add_argument('-s', "--site", dest='site', default=None, nargs="*", type=str, help="(optional)")

    args = parser.parse_args()

    main(args)
