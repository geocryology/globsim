"""
Export functions to convert globsim output to other file types

Every exporter follows the same pattern:

1. ``ExportSource.open`` opens the scaled file and handles time slicing and
   site names / selection.
2. ``read_export_variables`` (or ``read_export_variable``) turns each
   export-profile entry into a (time, station) array:
   read -> convert units -> check bounds.
3. The exporter only formats and writes its own file type.

Export-profile entries understand these keys:

    input          : name of the scaled variable, or a list of names to be summed
    output_units   : target units (cfunits). Takes priority over scale_factor/offset
    scale_factor   : multiplier used when output_units is not given (default 1)
    offset         : added after scaling when output_units is not given (default 0)
    valid_min, valid_max, clip, mean_min, mean_max : see ``check_bounds``
"""
from dataclasses import dataclass
from os import path, makedirs
from pathlib import Path

import bisect
import datetime
import logging
import shutil
from typing import Iterator, Optional, Union

import netCDF4 as nc
import numpy as np
import pandas as pd
import pkg_resources
import tomlkit
from cfunits import Units

from globsim.common_utils import variables_skip, get_scaled_site_names

logger = logging.getLogger(__name__)

# Legacy profile shorthand: input names that expand to a sum of variables
INPUT_ALIASES = {"SW_topo": ["SW_topo_diffuse", "SW_topo_direct"]}


def globsimScaled2Pandas(ncdf_in, station_nr):
    """
    Read a scaled (or interpolated) globsim netCDF file and return all values
    for one station as a Pandas data frame.

    ncdf_in: full path to a globsim netCDF (by station)

    station_nr: station_number, as given in the stations .csv file to identify
                the station.

    """
    # open file
    ncf = nc.Dataset(ncdf_in, 'r')

    # station mask
    sm = ncf.variables['station'][:] == int(station_nr)
    # list variables
    varlist = [x.encode('UTF8') for x in ncf.variables.keys()]

    # get and convert time
    time = ncf.variables['time'][:]
    t_unit = ncf.variables['time'].units
    t_cal = ncf.variables['time'].calendar
    time = nc.num2date(time, units=t_unit, calendar=t_cal)

    # make data frame with time
    df = pd.DataFrame(data=time, columns=['time'])
    # add variables
    for var in varlist:
        if variables_skip(var):
            continue
        data = ncf.variables[var][:,sm]
        df = pd.concat([df, pd.DataFrame(data=data, columns=[var])], axis=1)

    return df


# ---------------------------------------------------------------------------
# Shared reading / conversion / checking
# ---------------------------------------------------------------------------

@dataclass
class ExportSource:
    """An opened scaled globsim file plus what every exporter needs from it."""
    ncd: nc.Dataset
    tslice: slice
    time: np.ndarray        # datetimes, already restricted to tslice
    names: list
    ids: list               # station ids (the 'station' variable) as strings

    @classmethod
    def open(cls, ncd, start=None, end=None) -> "ExportSource":
        if isinstance(ncd, (str, Path)):
            ncd = nc.Dataset(ncd)
        logger.debug(f"Read file '{ncd.filepath()}'")

        time = nc.num2date(ncd['time'][:],
                           units=ncd['time'].units,
                           calendar=ncd['time'].calendar)
        time = np.atleast_1d(time)
        tslice = time_slice_index(time, start=start, end=end)

        names = [str(x) for x in get_scaled_site_names(ncd)]
        ids = [str(x) for x in ncd['station'][:].astype('str')]

        return cls(ncd=ncd, tslice=tslice, time=time[tslice], names=names, ids=ids)

    @property
    def nstn(self) -> int:
        return len(self.names)

    def sites(self, site=None, by_index=False) -> Iterator["tuple[int, str, str]"]:
        """Yield ``(index, station_id, name)`` for each selected site.

        site : None (all sites), or a single value / list of values matched
            exactly against site names and station ids (or, if ``by_index``,
            zero-based positions instead of station ids).
        """
        if site is None:
            wanted = None
        elif isinstance(site, (str, int, np.integer)):
            wanted = {str(site)}
        else:
            wanted = {str(s) for s in site}

        for i, (sid, name) in enumerate(zip(self.ids, self.names)):
            key = str(i) if by_index else sid
            if wanted is None or name in wanted or key in wanted:
                yield i, sid, name


def _report(msg, strict, exc=ValueError):
    if strict:
        raise exc(msg)
    logger.error(msg)


def convert_units(data, source_units: Optional[str], cfg, name: str):
    """Convert ``data`` as described by a profile entry.

    If ``output_units`` is given, the data are converted from ``source_units``
    with cfunits and ``scale_factor`` / ``offset`` are ignored. Otherwise
    ``data * scale_factor + offset`` is returned.
    """
    target = cfg.get("output_units")

    if not target:
        return data * cfg.get("scale_factor", 1) + cfg.get("offset", 0)

    if not source_units:
        raise ValueError(f"{name}: output_units = '{target}' requested, but the "
                         "source variable has no 'units' attribute")

    su, tu = Units(str(source_units)), Units(str(target))
    for u, label in ((su, source_units), (tu, target)):
        if not u.isvalid:
            raise ValueError(f"{name}: '{label}' is not a valid unit")
    if not su.equivalent(tu):
        raise ValueError(f"{name}: cannot convert from '{source_units}' to '{target}'")

    if ("scale_factor" in cfg or "offset" in cfg):
        logger.debug(f"{name}: output_units given; ignoring scale_factor / offset")

    if su.equals(tu):
        return data

    return Units.conform(data, su, tu)


def read_export_variable(src: ExportSource, name: str, cfg, strict=True, check=True):
    """Read -> convert -> check one export-profile entry.

    Returns a (time, station) array, or ``None`` if an input variable is missing
    and ``strict`` is False.
    """
    inputs = cfg.get("input")
    if inputs is None:
        _report(f"Export profile entry '{name}' has no 'input'", strict, KeyError)
        return None
    inputs = INPUT_ALIASES.get(str(inputs), inputs)
    inputs = [str(inputs)] if isinstance(inputs, str) else [str(v) for v in inputs]

    missing = [v for v in inputs if v not in src.ncd.variables]
    if missing:
        _report(f"Scaled netCDF file has no variable(s) {missing} (needed for '{name}')",
                strict, KeyError)
        return None

    nc_vars = [src.ncd[v] for v in inputs]
    units = {getattr(v, "units", None) for v in nc_vars}
    if cfg.get("output_units") and len(units) > 1:
        _report(f"{name}: inputs {inputs} have different units {units}", strict)
        return None

    arr = nc_vars[0][src.tslice]
    for v in nc_vars[1:]:
        arr = arr + v[src.tslice]

    try:
        arr = convert_units(arr, units.pop(), cfg, name)
    except ValueError as e:
        _report(str(e), strict)
        return None

    if check:
        arr = check_bounds(arr, cfg, name, strict=strict)

    return arr


def read_export_variables(src: ExportSource, profile, keys=None, strict=True, check=True) -> dict:
    """Run ``read_export_variable`` for every profile entry (or only ``keys``, in that order).

    Entries that cannot be read are left out when ``strict`` is False.
    """
    keys = list(profile.keys()) if keys is None else list(keys)
    out = {}
    for key in keys:
        if key not in profile:
            _report(f"No profile information found for variable '{key}' in export profile",
                    strict, KeyError)
            continue
        arr = read_export_variable(src, key, profile[key], strict=strict, check=check)
        if arr is not None:
            out[key] = arr
    return out


# ---------------------------------------------------------------------------
# Exporters
# ---------------------------------------------------------------------------

def globsim_to_classic_met(ncd, out_dir, site: int|str|list[str|int]|None=None, export_profile=None, start=None, end=None,
                           file_vars=["sw", "lw", "precip", "airt", "sh", "wspd", "press"],
                           fmt=None, model="classic_met"):
    """
    @args
    ncd : str
        path to output globsim dataset
    out_dir : str
        where files should be saved
    site : int or str
        site name or station id if only one site is desired.
        For all sites, leave as None
    export_profile : str or None
        path to a TOML export-profile file.  When *None* a default profile
        is created / used at ``~/.globsim/classic_met_profile.toml``.

    Returns
    list : paths of output files
    """
    if fmt is None:
        fmt = [" %02u", "%02u", " %03u",
                " %2u", "%8.2f", "%8.2f",
                "%13.4E", "%8.2f", "%11.3E",
                "%7.2f", "%11.2f"]

    src = ExportSource.open(ncd, start=start, end=end)
    profile = get_export_profile(model, export_profile=export_profile)

    # columns are positional, so every variable must be present
    data = read_export_variables(src, profile, keys=file_vars, strict=True)
    data = np.stack(list(data.values()))

    tt = [x.timetuple() for x in src.time]
    TIME = np.stack(([x.tm_hour for x in tt],
                     [x.tm_min for x in tt],
                     [x.tm_yday for x in tt],
                     [x.tm_year for x in tt]))

    # write output files
    files = []
    for i, st_id, name in src.sites(site):
        print(f"Processing site {i} ({st_id} - {name})")
        out_array = np.transpose(np.concatenate((TIME, data[:, :, i]), 0))

        st_name = f"{st_id}_{name}"
        savepath = path.join(out_dir, f"{st_name}.MET")
        files.append(savepath)
        np.savetxt(savepath, out_array,
                   newline='\n',  # windows line endings breaks the converter
                   fmt=fmt)
        logger.info(f"Created classic MET file '{savepath}' for site '{st_name}'")
    return files


def globsim_to_svs2(ncd, out_dir, site=None, export_profile=None, start=None, end=None):
    """
    Export a scaled globsim file to SVS2-style text files

    Parameters
    ----------
    ncd : str or Dataset
        netcdf dataset or path to dataset
    site : str or int
        site name or station id
    export_profile : str or None
        path to a TOML export-profile file.  When *None* a default profile
        is created / used at ``~/.globsim/svs2_profile.toml``.

    Returns
    -------
    list : list of file paths to created files
    """
    return globsim_to_classic_met(ncd=ncd, out_dir=out_dir, site=site, export_profile=export_profile,
                                  start=start, end=end, model="svs2",
                                  file_vars=["FSIN", "FLIN", "PRE", "TA", "QA", "UV", "PRES", "PRERN", "PRESNO"],
                                  fmt=[" %02u", "%02u", " %03u",
                                       " %2u", "%8.2f", "%8.2f",
                                       "%13.4E", "%8.2f", "%11.3E",
                                       "%7.2f", "%11.2f",
                                       "%13.4E","%13.4E"
                                       ])


def globsim_to_geotop(ncd, out_dir, site=None, export_profile=None, start=None, end=None, strict=True) -> "list[str]":
    """
    Export a scaled globsim file to a GEOtop-style text file

    Parameters
    ----------
    ncd : str or Dataset
        netcdf dataset or path to dataset
    site : str or int
        site name or station id
    export_profile : str, optional
        path to TOML file that provides configuration information. If not provided, a default configuration is created in your home
        directory in a .globsim folder (i.e. '~/.globsim/geotop_profile.toml'). For example configuration files see the globsim/data/ folder
        in the package.
    strict : bool
        If True, missing variables or failed checks raise an error. Otherwise they are logged
        and missing variables are left out of the file.

    Returns
    -------
    list : list of file paths to created files
    """
    profile = get_export_profile("geotop", export_profile=export_profile)
    src = ExportSource.open(ncd, start=start, end=end)

    output_dict = read_export_variables(src, profile, strict=strict)
    data = np.stack(list(output_dict.values()))
    time = pd.DataFrame({"Date": [x.strftime('%d/%m/%Y %H:%M') for x in src.time]})

    # write output files
    files = []
    for i, _, st_name in src.sites(site):
        out_df = pd.DataFrame(np.transpose(data[:, :, i]))
        out_df = pd.concat([time, out_df], axis=1)
        out_df.columns = ["Date"] + list(output_dict.keys())

        savepath = path.join(out_dir, f"{i}-{st_name}_Forcing_0001.txt")
        files.append(savepath)

        logger.info(f"writing file '{savepath}'")
        out_df.to_csv(savepath, index=False, float_format="%10.5f", na_rep="-9999")

    return files


def globsim_to_freethaw(ncd, out_dir, site=None, export_profile=None, start=None, end=None) -> "list[str]":
    """
    Export a scaled globsim file to a Freethaw-style (OMS3) text file

    Parameters
    ----------
    ncd : str or Dataset
        netcdf dataset or path to dataset
    site : str or int
        site name or station id
    export_profile : str, optional
        path to TOML file with a single entry describing the temperature variable.
        If not provided, a default configuration is created in your home directory
        in a .globsim folder (i.e. '~/.globsim/freethaw_profile.toml').

    Returns
    -------
    list : list of file paths to created files
    """
    profile = get_export_profile("freethaw", export_profile=export_profile)
    src = ExportSource.open(ncd, start=start, end=end)

    key = list(profile.keys())[0]
    data = read_export_variable(src, key, profile[key], strict=True)
    time = pd.DataFrame([x.strftime('%Y-%m-%d %H:%M') for x in src.time])

    # write headers lines
    headers = [f"@Table,table,\n",
               f"Created,{datetime.datetime.now().isoformat()[:19]},\n",
               "Author,Globsim,\n",
               "ID,,0\n",
               "Type,Date,double\n",
               "@Header,timestamp,temperature\n",
               "Format,yyyy-MM-dd HH:mm,,\n"]

    # write output files
    files = []
    for i, st_id, st_name in src.sites(site):
        out_df = pd.DataFrame(data[:, i])
        out_df = pd.concat([time, out_df], axis=1)
        out_df.insert(loc=0, column="Format", value="")

        savepath = path.join(out_dir, f"{st_id}-{st_name}_Temperature.csv")
        files.append(savepath)

        logger.info(f"writing file '{savepath}'")
        with open(savepath, 'w') as file:
            file.writelines(headers)
            file.write(out_df.to_csv(header=False, index=False))

    return files


# ---------------------------------------------------------------------------
# Profiles, time, checks
# ---------------------------------------------------------------------------

def get_export_profile_file(model, export_profile:Union[None, Path, str]=None) -> Union[None, Path, str]:
    if export_profile is None:

        export_profile = Path(f"~/.globsim/{model}_profile.toml").expanduser()

        if not Path(export_profile).is_file():
            default = pkg_resources.resource_filename("globsim", f"data/{model}_profile_default.toml")

            if not Path(default).is_file():
                logger.critical(f"Default export profile for model '{model}' not found in package resources. This is likely a bug. Expected path: {default}")
                raise FileNotFoundError(f"Default export profile for model '{model}' not found in package resources. This is likely a bug. Expected path: {default}")

            if not export_profile.parent.is_dir():
                makedirs(export_profile.parent)

            shutil.copy(default, export_profile)
            logger.warning(f"Created default {model} export profile: {export_profile}")

    return export_profile


def get_export_profile(model, export_profile=None) -> "tomlkit.TOMLDocument":

    export_profile_file = get_export_profile_file(model, export_profile=export_profile)

    with open(export_profile_file) as p:
        profile = tomlkit.loads(p.read())
        logger.info(f"Loaded {model} export profile from {export_profile_file}")

    return profile


def time_slice_index(times_as_dates, start=None, end=None) -> slice:
    """
    Return a slice object that can be used to index a time series between two dates

    Parameters
    ----------
    times_as_dates : list of datetime
        list of datetime objects, MUST BE SORTED
    start : str, optional
        start date in YYYY-MM-DD format. If not provided, the first date in the list is used.
    end : str, optional
        end date in YYYY-MM-DD format. If not provided, the last date in the list is used.

    Returns
    -------
    slice : slice object that can be used to index the time series
    """

    if start is None:
        start_index = 0
    else:
        start = pd.to_datetime(start)
        # bisect_left finds the first index where t >= start
        start_index = bisect.bisect_left(times_as_dates, start)

    if end is None:
        end_index = len(times_as_dates)
    else:
        end = pd.to_datetime(end)
        # bisect_right finds the first index where t > end
        end_index = bisect.bisect_right(times_as_dates, end)

    return slice(start_index, end_index)


def check_bounds(arr, cfg, name, strict=True):
    """
    Validate a (time, station) array against bounds in its export-profile entry.

    Profile keys (all optional):
        valid_min, valid_max : hard limits on individual values
        clip                 : if true, clip out-of-range values (with a warning) instead of failing
        mean_min, mean_max   : plausible range of each station's mean (catches unit-conversion errors)

    Raises ValueError on failure if strict, otherwise logs an error. Returns the (possibly clipped) array.
    """
    vmin = cfg.get("valid_min")
    vmax = cfg.get("valid_max")
    vmin = None if vmin is None else float(vmin)
    vmax = None if vmax is None else float(vmax)
    clip = bool(cfg.get("clip", False))
    problems = []

    for bound, op, label in ((vmin, np.less, "<"), (vmax, np.greater, ">")):
        if bound is None:
            continue
        n = int(np.ma.sum(op(arr, bound)))
        if n:
            if clip:
                logger.warning(f"{name}: clipped {n} values {label} {bound}")
            else:
                problems.append(f"{n} values {label} {bound} "
                                f"(data range {arr.min():.4g} to {arr.max():.4g})")

    if clip and (vmin is not None or vmax is not None):
        arr = np.ma.clip(arr, vmin, vmax)

    means = np.ma.atleast_1d(np.ma.mean(arr, axis=0))   # one mean per station
    for key, op, label in (("mean_min", np.less, "<"), ("mean_max", np.greater, ">")):
        bound = cfg.get(key)
        if bound is None:
            continue
        bad = np.where(np.ma.filled(op(means, float(bound)), False))[0]
        if bad.size:
            problems.append(f"mean {label} {bound} at station index {bad.tolist()} "
                            f"(means: {[round(float(means[j]), 4) for j in bad]})")

    if problems:
        msg = f"Export check failed for '{name}': " + "; ".join(problems)
        if strict:
            raise ValueError(msg)
        logger.error(msg)

    return arr
