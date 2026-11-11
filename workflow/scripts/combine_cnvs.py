from io import TextIOWrapper

import pandas as pd
import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from snakemake.iocontainers import snakemake

def read_window_line(file: TextIOWrapper):
    line = file.readline()
    if not line:
        return pd.NA, pd.NA, pd.NA
    location = line.strip().split('\t')[1]
    chrom, pos = location.split(':', 1)
    start, end = pos.split('-', 2)
    return chrom, int(start), int(end)


def get_next_window(last_windows, input_files, chrom):
    next_idx = last_windows.loc[last_windows['chrom'] == chrom, 'start'].idxmin()
    if pd.isna(next_idx):
        raise Exception(f"No more windows for chromosome {chrom}")
    next_window = last_windows.loc[next_idx]
    last_windows.loc[next_idx] = read_window_line(input_files[next_idx])
    return next_window

def process_windows(curr_windows, output, chrom):
    begin = min(window['start'] for window in curr_windows)
    end = max(window['end'] for window in curr_windows)
    distribution = np.zeros(end - begin + 1, dtype=int)
    for window in curr_windows:
        distribution[window['start'] - begin:window['end'] - begin + 1] += 1

    is_peak = False
    since_peak = 0
    peak_start = None
    peaks = []

    is_low = False
    low_start = None
    lows = []

    for i in range(1, len(distribution)-1):
        if distribution[i] > distribution[i-1]:
            is_peak = True
            if since_peak == 0:
                peak_start = i
            since_peak = 0
        elif distribution[i] < distribution[i-1] and is_peak:
            since_peak += 1
        elif is_peak and since_peak > 0:
            since_peak += 1

        if since_peak > 10:
            peaks.append((peak_start, i - since_peak))
            since_peak = 0
            is_peak = False

        if distribution[i] < distribution[i-1]:
            is_low = True
            low_start = i
        elif distribution[i] > distribution[i-1] and is_low:
            lows.append((low_start + i - 1) // 2)
            is_low = False

    if is_peak:
        peaks.append((peak_start, i - since_peak))
    lows.append(len(distribution) - 1)

    last_low = 0
    for i in range(len(peaks)):
        output.write(f"{chrom}:{last_low + begin}-{lows[i] + begin}\n")
        output.write(f"{chrom}:{peaks[i][0] + begin}-{peaks[i][1] + begin}\n")
        last_low = lows[i] + 1

def main(input_files, output_file, chromosomes):
    input_files = {input_file.split('/')[-1].split('.')[0]: open(input_file, 'r') for input_file in input_files}
    last_windows = pd.DataFrame({ind: read_window_line(f) for ind, f in input_files.items()}, index=['chrom', 'start', 'end']).T

    curr_windows = []
    last_window_pos = None

    with open(output_file, 'w') as out:
        for chrom in chromosomes:
            curr_windows = []
            last_window_pos = None
            while (last_windows['chrom'] == chrom).any():
                next_window = get_next_window(last_windows, input_files, chrom)

                if last_window_pos is None:
                    last_window_pos = next_window['end']

                if next_window['start'] > last_window_pos:
                    process_windows(curr_windows, out, chrom)
                    out.flush()
                    curr_windows = []
                    last_window_pos = next_window['end']

                curr_windows.append(next_window)
                last_window_pos = max(last_window_pos, next_window['end'])

            if curr_windows:
                process_windows(curr_windows, out, chrom)



main(snakemake.input, snakemake.output[0], snakemake.params.chromosomes)