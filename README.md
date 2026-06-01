# read_win
A Python-based reader for WIN-format seismic and infrasound data.

## Overview
`read_win` provides a Python-native approach for reading WIN-format data, designed for users who cannot rely on system-level WIN libraries.

The standard ObsPy `read` function does not reliably support WIN data. Known limitations (reported by S. Nakagawa and A. Kato, see references) include:

1. Incorrect handling of 0.5- and 3-byte encoded data
2. Inability to properly handle missing data and variable sampling rates
3. Performance limitations

Nakagawa and Kato provide an alternative solution using `libwinsystem.so`, which is effective but requires installation of the WIN system. This repository offers a lightweight, Pythonic alternative that avoids that dependency.

Please pay particular attention to the timezone. WIN files are often recorded in JST (i.e. UTC+09:00) but the `Stream` returned by `read_win` will be in UTC.

## Installation
It is recommended to install `read_win` within a conda environment.

Create a new environment:
```
conda create -n my_env -c conda-forge python=3 obspy pandas ipython
```

Activate the environment and install:
```
conda activate my_env
git clone -b optimize https://github.com/darren-tpk/read_win
cd read_win
pip install -e .
```

The package is installed in editable mode, allowing updates via `git pull`.


## Python / Python IDE Usage
The package's two main functions are `read_win` and `read_win_paths`:

- `read_win` reads WIN data between a user-defined start and end times, in a given directory.
- `read_win_paths` reads WIN data from a list of filepaths.

Please refer to `~/read_win/scripts/read_win_example.py`.


## Merging WIN files
A simple script `merge_win.py` is provided to quickly merge WIN files into a single one, using the command line.

Once in the correct environment, run:

```
python merge_win.py file1 file2 file3 /path/to/output/file (-v)
```

Note that wildcard is supported for input files (e.g. `path/to/files/*`).


## Conversion to miniSEED
The `convert_win2mseed.py` script is provided as a convenient utility to convert WIN files into miniSEED format. It will work for hourly or daily WIN files, but is not currently set up for minute files.

Disclaimer: Please note that this script was written for a specific field campaign. While we took extra care to include various options and possibilities, it has not been extensively tested.

To run the script, first ensure that you have activated the correct environment:

```
conda activate my_env
```

or

```
source my_env/bin/activate
```

Then, you can run the script from the command line as:

```
python convert_win2mseed.py /path/to/WIN_folder/ /path/to/mseed_folder/ /path/to/channel_table --utc-offset 9 --fill-value 0 -v
```

SEED network, station, channel and location codes will be obtained from the channel table.

Note that the script will try to convert every file inside the input folder, regardless of format.

The output miniSEED files will be named as: `{net}.{sta}.{loc}.{cha}.yyyy.ddd.hh`

Note that the output miniSEED files will have physical units (e.g. Pa for infrasound), using the channel table for conversion.


## References
Nakagawa, S. and Kato, A. — Report on ObsPy WIN-format issues:  
https://www.eri.u-tokyo.ac.jp/GIHOU/archive/26_031-036.pdf  
https://www.eri.u-tokyo.ac.jp/people/nakagawa/win/

Maeda, Y. — WIN format documentation:  
https://www.seis.nagoya-u.ac.jp/~maeda/ymaeda_opentools_doc/include/win/data_format.html  
https://www.seis.nagoya-u.ac.jp/~maeda/ymaeda_opentools_doc/win_data/index.html  
https://www.seis.nagoya-u.ac.jp/~maeda/ymaeda_opentools_doc/win_data/wintosac.html

Ikeda, W. and Ozaki, T. — Earlier Python conversion efforts (shared via Ichihara, M.)

## Authors and Contributors
Darren Tan — *current implementation*  
Gilles Seropian — *current implementation*  
Mie Ichihara — *supervision & discussions*  
Ayuta Tsuge — *discussions & testing*  
Wataru Ikeda — *earlier Python efforts*  
Tomonori Ozaki — *earlier Python efforts*
