import os
import time
import struct
import warnings
import numpy as np
import pandas as pd
from glob import glob
from pathlib import Path
from obspy.core.trace import Stats
from obspy import Stream, Trace, UTCDateTime
from .onesecunit import OneSecUnit
from .utils import _safe_merge

def read_win(starttime, endtime, utc_offset, file_directory, file_pattern, file_interval, fill_value, channel_table_path, verbose=True, location_code="00",
             select_by_station=None, select_by_channel=None):
    """
    Read WIN format data from a directory or archive, and trim

    :param starttime (:class:`~obspy.core.utcdatetime.UTCDateTime`): Start time of desired data
    :param endtime (:class:`~obspy.core.utcdatetime.UTCDateTime`): End time of desired data
    :param utc_offset (float): Deviation of WIN-file times from UTC, in hours (e.g., for JST, it is +9 from UTC)
    :param file_directory (str): Path to directory containing WIN data
    :param file_pattern (str): WIN data file pattern (must be a valid strftime input for UTCDateTime)
    :param file_interval (str): WIN data file interval ("minute", "hour", or "day")
    :param fill_value (float): Value passed to stream.merge() when combining data from separate WIN files
    :param channel_table_path (str): Path to channel table file
    :param verbose (bool): If `False`, all print statements will be blocked. Default is `True`.
    :param location_code (str): Location code for all traces (default "00").
    :param select_by_station (str or list): A station or a list of stations to be selected from a WIN32 file
    :param select_by_channel (str or list): A channel or a list of channels to be selected from a WIN32 file
    :return: :class:`~obspy.core.stream.Stream`
    """

    # Check if file interval is a valid input:
    if file_interval not in ["minute", "hour", "day"]:
        raise ValueError("Invalid value for file_interval -- please use 'minute' or 'hour' or 'day'")

    # If UTC offset is defined, adjust starttime and endtime correspondingly
    if utc_offset != 0:
        starttime_tz = starttime + (utc_offset * 3600)
        endtime_tz = endtime + (utc_offset * 3600)
    else:
        starttime_tz = starttime
        endtime_tz = endtime

    # Get comprehensive list of WIN file times to be read
    if file_interval == "minute":
        file_interval_time = 60
        first_file_time = UTCDateTime(starttime_tz.year, starttime_tz.month, starttime_tz.day, starttime_tz.hour, starttime_tz.minute)
        end_file_time = UTCDateTime(endtime_tz.year, endtime_tz.month, endtime_tz.day, endtime_tz.hour, endtime_tz.minute)
    elif file_interval == "hour":
        file_interval_time = 3600
        first_file_time = UTCDateTime(starttime_tz.year, starttime_tz.month, starttime_tz.day, starttime_tz.hour)
        end_file_time = UTCDateTime(endtime_tz.year, endtime_tz.month, endtime_tz.day, endtime_tz.hour)
    else:
        file_interval_time = 86400
        first_file_time = UTCDateTime(starttime_tz.year, starttime_tz.month, starttime_tz.day)
        end_file_time = UTCDateTime(endtime_tz.year, endtime_tz.month, endtime_tz.day)
    if end_file_time == endtime_tz:
        file_times = np.arange(first_file_time, end_file_time, file_interval_time)
    else:
        file_times = np.arange(first_file_time, end_file_time + file_interval_time, file_interval_time)

    # Get list of WIN file paths
    file_paths = []
    for file_time in file_times:
        pattern = os.path.join(file_directory, file_time.strftime(file_pattern))
        matching_files = glob(pattern)
        file_paths.extend(matching_files)

    # Read WIN and trim according to UTC conventions
    stream = read_win_paths(file_paths, channel_table_path, utc_offset=utc_offset, fill_value=fill_value, verbose=verbose,
                            location_code=location_code, select_by_station=select_by_station, select_by_channel=select_by_channel)
    stream = stream.trim(starttime, endtime)

    return stream


def read_win_paths(file_paths, channel_table_path, utc_offset=0, fill_value=None, verbose=True, location_code="00",
                   select_by_station=None, select_by_channel=None):
    """
    Read WIN filepaths(s) into an ObsPy Stream.

    :param file_paths (str or list): Path or list of paths to WIN file(s)
    :param channel_table_path (str): Path to channel table file
    :param utc_offset (float): Deviation of WIN-file times from UTC, in hours (e.g., for JST, it is +9 from UTC)
    :param fill_value (float, optional): Fill value used in stream.merge() to handle gaps
    :param verbose (bool): If `False`, all print statements will be blocked. Default is `True`.
    :param location_code (str): Location code for all traces (default "00").
    :param select_by_station (str or list): A station or a list of stations to be selected from a WIN32 file.
    :param select_by_channel (str or list): A channel or a list of channels (first column of a channel table) to be selected from a WIN32 file.
    :return: :class:`~obspy.core.stream.Stream`
    """

    # Use print for logging if verbose; otherwise use a no-op function
    log = print if verbose else lambda *args, **kwargs: None
    run_clock = time.time()

    # Load channel table
    log(f'Loading channel table...')
    channel_table = read_channel_table(channel_table_path)

    # Convert the selection to a set of channel IDs (None = read everything)
    if select_by_station is None and select_by_channel is None:
        channel_list = None
    else:
        channel_list = set()
        if select_by_station is not None:
            station_list = [select_by_station] if isinstance(select_by_station, str) else list(select_by_station)
            names = channel_table["station"]
            # accept both versions of stations naming, with or without a network name
            # for example, "N.SKRH" and "SKRH"
            mask = names.isin(station_list) | names.str.rpartition(".")[2].isin(station_list)
            channel_list |= set(channel_table.loc[mask, "channel_id"])
        if select_by_channel is not None:
            id_list = [select_by_channel] if isinstance(select_by_channel, str) else list(select_by_channel)
            channel_list |= {c.lower() for c in id_list}
        if not channel_list:
            raise ValueError("No channels in the channel table match the selection")


    # Ensure file paths is a list
    if isinstance(file_paths, str):
        file_paths = [file_paths]
    # Check emptiness
    if len(file_paths) == 0:
        raise FileNotFoundError('Input list of files is empty.')
    log(f'Reading {len(file_paths)} file(s) to Stream...')

    # Initialize Stream to load data into
    stream = Stream()

    # Load each file in the list one by one
    for file_path in file_paths:
        assembled_data = _read_single_win_file(file_path, fill_value, channel_list, verbose)
        for sensor_id, sensor_data in assembled_data.items():
            # Find the sensor in the channel table
            matches = channel_table[channel_table["channel_id"] == sensor_id.lower()]
            if matches.empty:
                raise KeyError(f"Channel {sensor_id} not found in channel table {channel_table_path}")
            row = matches.iloc[0]
            # not all stations contain the network in the name
            network, _, station = row["station"].rpartition(".")
            # Location code: numbered if several sensors share this station and channel, otherwise the chosen code
            location = f"{row['sensor_number']:02d}" if row["shares_channel"] else location_code
            # Name of a nearby place, if the channel table has one (Hi-net style tables)
            place = row["place"] if "place" in row.index and isinstance(row["place"], str) else ""
            for segment in sensor_data["segments"]:
                stats = Stats({
                    "network": network,
                    "station": station,
                    "channel": row["channel"],
                    "location": location,
                    "sampling_rate": sensor_data["sampling_rate"],
                    "starttime": segment["starttime"],
                    "npts": len(segment["data"]),
                })
                trace = Trace(data=segment["data"] * row["amplitude_correction"], header=stats)
                if place:
                    trace.stats.place = place
                stream.append(trace)
    log('-----All files successfully read.')

    # Merge traces if fill_value is defined
    if fill_value is not None:
        log(f"-----Merging traces (fill_value={fill_value})")
        _safe_merge(stream, fill_value)
        log(f"-----Traces merged.")

    # If UTC offset is defined, adjust stream starttimes
    if utc_offset != 0:
        _sign = "+" if utc_offset >= 0 else "-"
        _hours = int(abs(utc_offset))
        _minutes = int(round((abs(utc_offset) % 1) * 60))
        log('-----UTC offset is defined as UTC%s%02d:%02d. Converting traces from UTC%s%02d:%02d to UTC.' % (
        _sign, _hours, _minutes, _sign, _hours, _minutes))
        for trace in stream:
            trace.stats.starttime -= (utc_offset * 3600)
        log('-----Traces converted.')
    else:
        log('-----UTC time zone is assumed. Change utc_offset parameter if this is not desired.')

    log('Returning Stream object. Time elapsed: %.2f seconds.\n' % (time.time() - run_clock))

    return stream


def read_channel_table(channel_table_path):
    """
    Read a channel table file into a pandas DataFrame.
    Works for the classic WIN channel table (18 columns) and for Hi-net style
    tables, which may contain comment lines starting with "#" and a 19th
    column with the name of a nearby place (which may contain spaces).

    :param channel_table_path (str): Path to channel table file
    :return: :class:`pandas.DataFrame`
    """

    # Read channel table into a pandas DataFrame
    if not Path(channel_table_path).exists():
        raise FileNotFoundError("Channel table path does not exist.")

    COLUMNS = columns = ["channel_id", "flag", "delay_time", "station", "channel",
                         "amplitude_reduction", "digitizing_bits", "sensitivity",
                         "unit", "natural_period", "damping_constant", "amplification_factor",
                         "digitization_magnitude", "latitude", "longitude", "altitude",
                         "correction_P", "correction_S", "place"]
    channel_table = pd.read_csv(channel_table_path, sep=r"\s+", header=None, dtype={0: str}, comment='#')
    channel_table.columns = columns[:channel_table.shape[1]]
    channel_table["channel_id"] = channel_table["channel_id"].str.lower()

    # Sometimes there are several sensors in the same location. 
    # Sensors sharing the same station and channel (e.g. elements of an array) need different location codes:
    # number them 0, 1, 2, ... in the order of the table. Otherwise they can be merged together later by mistake.
    groups = channel_table.groupby(["station", "channel"])
    channel_table["sensor_number"] = groups.cumcount()
    channel_table["shares_channel"] = groups["channel_id"].transform("size") > 1

    # Calculate amplitude correction factor
    channel_table["amplitude_correction"] = (channel_table["digitization_magnitude"] *
                                             (10 ** (channel_table["amplification_factor"] / 20)) /
                                             channel_table["sensitivity"])

    return channel_table


def _read_single_win_file(file_path, fill_value=None, channel_list=None, verbose=True):
    """
    Read a single WIN file into an ObsPy Stream object (not merged or trimmed)

    :param file_path (str): Path to WIN file
    :param fill_value (float, optional): If None (default), traces with data gaps are returned as separate segments in the Stream.
        If a float is provided, gaps are filled with that value and each channel is returned as a single contiguous trace.
    :channel_list (list, optional): If None (default), the entire file will be read and returned. 
        If a list is provided, only demanded channels will be read.
    :param verbose (bool): If `False`, all print statements will be blocked. Default is `True`.
    :return: :class:`~obspy.core.stream.Stream`
    """

    # Use print for logging if verbose; otherwise use a no-op function
    log = print if verbose else lambda *args, **kwargs: None

    # Print statement to let user know something is happening!
    log(f"....................... Reading WIN file {file_path} ...")

    # checking the file type (WIN or WIN32)
    with open(file_path, "rb") as f:
        first_bytes = f.read(12)

    file_size = os.path.getsize(file_path)

    # unlike WIN files, WIN32 files have a common header
    if first_bytes[:4] == b"\x00\x00\x00\x00" and first_bytes[4] in (0x19, 0x20):
        file_format = "WIN32"
    elif 10 <= struct.unpack(">I", first_bytes[:4])[0] <= file_size:
        file_format = "WIN"
    else:
        raise ValueError(f"{file_path} is neither a WIN nor a WIN32 file")

    # Read all bytes from winfile into a variable
    with open(file_path, "rb") as f:
        all_bytes = memoryview(f.read())

    # Check that overall size of WIN/WIN32 file matches the cumulative size of each one second unit
    if file_format == "WIN":
        total_size = 0
        while total_size < len(all_bytes):
            total_size += struct.unpack(">I", all_bytes[total_size:total_size + 4])[0]  # First 4 bytes = total unit size in bytes
    elif file_format == "WIN32":
        # starting from a 4-byte header common for the WIN32 file
        total_size = 4
        while total_size + 16 <= len(all_bytes):
            data_size = struct.unpack(">I", all_bytes[total_size + 12:total_size + 16])[0]  # data size, excluding the 16-byte block header
            total_size += 16 + data_size
    else:
        raise ValueError(f"{file_path} is neither a WIN nor a WIN32 file")

    if total_size != len(all_bytes):
        warnings.warn(f"Total size of WIN file ({len(all_bytes)} bytes) does not match the sum of the sizes of each OneSecUnit ({total_size} bytes).")

    # Initialize dictionary to accumulate data across all 1 s units
    all_data = {}

    # Position of cursor as reading through all 1 s units
    read_position = 4 if file_format == "WIN32" else 0

    # Keep reading 1 s units until the end of the file
    while read_position < len(all_bytes):
        unit = OneSecUnit(all_bytes[read_position:], file_format, channel_list)

        for sensor_id, sensor_info in unit.data.items():
            if sensor_id not in all_data:
                all_data[sensor_id] = {"blocks": []}

            all_data[sensor_id]["blocks"].extend(sensor_info["blocks"])

        read_position += unit.size_bytes

    # Initialize assembled data for WIN file
    assembled_data = {}

    for sensor_id, sensor_dict in all_data.items():
        blocks = sensor_dict["blocks"]

        # Sort blocks by starttime
        blocks = sorted(blocks, key=lambda b: b["starttime"])

        # Determine expected sampling rate (mode)
        sampling_rates = [b["sampling_rate"] for b in blocks]
        expected_sampling_rate = max(set(sampling_rates), key=sampling_rates.count)

        # Determine master start and end times
        master_starttime = blocks[0]["starttime"]
        master_endtime = max(b["starttime"] + len(b["data"]) / expected_sampling_rate for b in blocks)

        # Allocate master array
        total_samples = int(round((master_endtime - master_starttime) * expected_sampling_rate))
        master_data = np.full(total_samples, np.nan, dtype=float)

        # Fill data
        for b in blocks:

            # Check sampling rate
            if b["sampling_rate"] != expected_sampling_rate:
                warnings.warn(f"Skipping block for sensor {sensor_id} at {b['starttime']} "f"due to sampling rate mismatch ({b['sampling_rate']} != {expected_sampling_rate})")
                continue

            # Check number of samples
            if len(b["data"]) != expected_sampling_rate:
                warnings.warn(f"Skipping block for sensor {sensor_id} at {b['starttime']} "f"due to unexpected sample count ({len(b['data'])} != {expected_sampling_rate})")
                continue

            # Determine indices and check for overlap
            start_index = int(round((b["starttime"] - master_starttime) * expected_sampling_rate))
            end_index = start_index + expected_sampling_rate
            existing = master_data[start_index:end_index]
            if np.any(~np.isnan(existing)):
                warnings.warn(f"Overlap detected for sensor {sensor_id} at {b['starttime']} — existing data will be overwritten")

            # Write data
            master_data[start_index:end_index] = b["data"]

        # If fill_value is defined, fill gaps. Otherwise, construct split data segments
        if fill_value is not None:
            master_data = np.where(np.isnan(master_data), fill_value, master_data)
            segments = [{"starttime": master_starttime, "data": master_data}]
        else:
            padded = np.concatenate(([False], ~np.isnan(master_data), [False]))
            diff = np.diff(padded.astype(int))
            starts = np.where(diff == 1)[0]
            ends = np.where(diff == -1)[0]
            segments = [{"starttime": master_starttime + start / expected_sampling_rate,
                         "data": master_data[start:end]} for start, end in zip(starts, ends)]
        assembled_data[sensor_id] = {"sampling_rate": expected_sampling_rate, "segments": segments}

    return assembled_data
