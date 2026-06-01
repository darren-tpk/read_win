# Import dependencies
import glob
from obspy import UTCDateTime
from read_win import read_win, read_win_paths

# Read WIN data from directory
starttime = UTCDateTime(2026, 3, 5, 5)  # UTC
endtime = UTCDateTime(2026, 3, 5, 8)  # UTC
utc_offset = 0  # Deviation of WIN file time convention from UTC (e.g., for JST, it is +9 from UTC)
file_directory = "./read_win/sample_data/win_data"  # for glob
file_pattern = "%y%m%d%H"  # UTCDateTime strftime input
file_interval = "hour"  # "minute", "hour", or "day"
fill_value = None  # for stream.merge
channel_table_path = "./read_win/sample_data/channels.tbl"
verbose = True

stream = read_win(starttime,
                  endtime,
                  utc_offset,
                  file_directory,
                  file_pattern,
                  file_interval,
                  fill_value,
                  channel_table_path,
                  verbose)

# Read WIN data from a list of files
list_paths = glob.glob("./read_win/sample_data/win_data/260305*") # list all files matching a given pattern

stream_paths = read_win_paths(list_paths,
                              channel_table_path,
                              fill_value=0)

# Read WIN data from a corrupted file (truncated) to test warning messages
starttime = UTCDateTime(2026, 4, 2, 2)  # UTC
endtime = UTCDateTime(2026, 4, 2, 3)  # UTC

stream_bad = read_win(starttime,
                      endtime,
                      utc_offset,
                      file_directory,
                      file_pattern,
                      file_interval,
                      fill_value,
                      channel_table_path,
                      verbose)
