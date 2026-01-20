#!/usr/bin/env python3
"""
Extract HF Doppler data from HAMSCI PSWS Grape receiver data.

This script reads Digital RF data, extracts Doppler frequency shifts using either:
  - ACF (autocorrelation function) method: single peak, fast
  - CWT (continuous wavelet transform) method: multiple peaks, more detailed

Outputs both a plot and a CSV file with the extracted values.

Usage:
    python extract_doppler.py <channel> <freq_index> <start_hour> <duration_minutes> [--method acf|cwt]

Examples:
    python extract_doppler.py ch0_G4HZX 0 8 60
    python extract_doppler.py ch1_W2NAF 0 14 30 --method cwt

Arguments:
    channel          : Channel name (e.g., ch0_G4HZX, ch1_W2NAF, ch2_N8GA)
    freq_index       : Index into frequency list from metadata (use --list-frequencies to see options)
    start_hour       : Start time in decimal hours UTC (e.g., 14.5 for 14:30 UTC)
    duration_minutes : Duration to analyze in minutes

Options:
    --method acf|cwt : Extraction method (default: acf)
                       acf = autocorrelation, single peak
                       cwt = wavelet transform, multiple peaks
    --list-frequencies : List available frequencies for the channel and exit
    --no-plot        : Skip displaying the plot (still saves to file)
    --output-dir     : Custom output directory (default: ./output)

Author: Developed by Claude (Anthropic Claude Opus 4.5, model: claude-opus-4-5-20251101)
        on 2026-01-20, based on grape_acf_doppler_spread.py and
        grape_fft_CWT_tracking_prophet.py by Gwyn Griffiths G3ZIL
"""

import argparse
import csv
import os
import sys
from datetime import datetime

import digital_rf as drf
import numpy as np
import pytz
from scipy import signal
from scipy.fft import fft, fftfreq, fftshift

# Import local metadata loader
import load_metadata


def parse_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description='Extract HF Doppler data from HAMSCI PSWS Grape receiver data.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )

    parser.add_argument('channel', nargs='?', help='Channel name (e.g., ch0_G4HZX)')
    parser.add_argument('freq_index', nargs='?', type=int, help='Frequency index from metadata')
    parser.add_argument('start_hour', nargs='?', type=float, help='Start time in decimal hours UTC')
    parser.add_argument('duration_minutes', nargs='?', type=int, help='Duration in minutes')

    parser.add_argument('--method', choices=['acf', 'cwt'], default='acf',
                        help='Extraction method: acf (single peak) or cwt (multiple peaks)')
    parser.add_argument('--list-frequencies', action='store_true',
                        help='List available frequencies for the channel and exit')
    parser.add_argument('--list-channels', action='store_true',
                        help='List available channels and exit')
    parser.add_argument('--no-plot', action='store_true',
                        help='Skip displaying the plot (still saves to file)')
    parser.add_argument('--output-dir', default='./output',
                        help='Output directory for CSV and plots')
    parser.add_argument('--data-dir', default='./data/psws_grapeDRF',
                        help='Input data directory')

    return parser.parse_args()


def list_channels(data_dir):
    """List available channels in the data directory."""
    try:
        do = drf.DigitalRFReader(data_dir)
        channels = do.get_channels()
        print(f"\nAvailable channels in {data_dir}:")
        for ch in channels:
            print(f"  {ch}")
        return channels
    except Exception as e:
        print(f"Error reading data directory: {e}")
        print(f"Make sure {data_dir} contains valid Digital RF data.")
        sys.exit(1)


def list_frequencies(data_dir, channel):
    """List available frequencies for a channel."""
    try:
        date, freq_list, s1, s0, fs, callsign, grid, lat, lon = \
            load_metadata.load_grape_drf_metadata(data_dir, channel)

        print(f"\nAvailable frequencies for {channel} ({callsign}):")
        for i, freq in enumerate(freq_list):
            print(f"  Index {i}: {freq} MHz")
        print(f"\nData date: {date}")
        print(f"Data duration: {(s1-s0)/10/3600:.2f} hours")
        return freq_list
    except Exception as e:
        print(f"Error reading metadata: {e}")
        sys.exit(1)


def extract_doppler_acf(data, fs, time_window=60):
    """
    Extract Doppler shift using autocorrelation function method.

    This method estimates a single Doppler frequency per time window
    using the phase of the complex autocorrelation at lag 1.

    Args:
        data: Complex IQ data array
        fs: Sample rate in Hz
        time_window: Analysis window in seconds (default 60)

    Returns:
        time: Array of times in hours
        doppler: Array of Doppler frequencies in Hz
        spread: Array of frequency spread in mHz
        level: Array of signal levels in dB
    """
    m_samples = int(fs * time_window)
    n_windows = len(data) // m_samples

    time = np.empty(n_windows)
    doppler = np.empty(n_windows)
    spread = np.empty(n_windows)
    level = np.empty(n_windows)

    for j in range(n_windows):
        k = j * m_samples
        window_data = data[k:k + m_samples]

        # Autocorrelation at lag 0 and lag 1
        R_T0 = np.sum(window_data * np.conjugate(window_data))
        R_Ts = np.sum(window_data[:-1] * np.conjugate(window_data[1:]))

        # Doppler from phase of ACF at lag 1
        # The factor 0.1 comes from the sample period (10 samples/sec for Grape)
        # For general case: doppler = -(fs/(2*pi)) * angle(R_Ts)
        sample_period = 1.0 / fs
        doppler[j] = -(1 / (2 * np.pi * sample_period)) * np.angle(R_Ts)

        # Signal level
        real_part = np.real(window_data)
        sig_level = np.std(real_part) + np.mean(real_part)
        level[j] = 20 * np.log10(max(sig_level, 1e-10))

        # Frequency spread in mHz
        ratio = R_T0 / np.abs(R_Ts)
        if ratio > 1:
            spread[j] = (1.414 / (2 * np.pi * sample_period)) * np.sqrt(np.log(ratio)) * 1000
        else:
            spread[j] = 0

        # Time in hours from start
        time[j] = j * time_window / 3600

    return time, doppler, spread, level


def find_local_peak(index, radius, level):
    """Find true local peak within radius of CWT-identified peak."""
    if index < radius or index >= len(level) - radius:
        return index

    cwf_peak = level[index]
    for i in range(index - radius, index + radius + 1):
        if level[i] > cwf_peak:
            index = i
            cwf_peak = level[i]
    return index


def freq_interpolate(index, radius, freq_axis, level):
    """Interpolate frequency using amplitude-weighted average around peak."""
    if index < radius or index >= len(level) - radius:
        return freq_axis[index]

    weights = 0
    weighted_sum = 0
    for i in range(index - radius, index + radius + 1):
        linear_level = 10 ** (level[i] / 20)
        weighted_sum += freq_axis[i] * linear_level
        weights += linear_level

    return weighted_sum / weights if weights > 0 else freq_axis[index]


def extract_doppler_cwt(data, fs, time_window=60, level_threshold=-80):
    """
    Extract Doppler shifts using Continuous Wavelet Transform peak finding.

    This method can identify multiple propagation modes (peaks) per time window.

    Args:
        data: Complex IQ data array
        fs: Sample rate in Hz
        time_window: Analysis window in seconds (default 60)
        level_threshold: Minimum level in dB to accept a peak

    Returns:
        time: Array of times in hours
        doppler_1st: Array of primary (strongest) Doppler frequencies in Hz
        level_1st: Array of primary peak levels in dB
        doppler_2nd: Array of secondary Doppler frequencies in Hz (NaN if below threshold)
        level_2nd: Array of secondary peak levels in dB
    """
    m_samples = int(fs * time_window)
    n_windows = len(data) // m_samples

    # Hann window energy correction factor
    hann_factor = 1.63

    time = np.empty(n_windows)
    doppler_1st = np.empty(n_windows)
    doppler_2nd = np.empty(n_windows)
    level_1st = np.empty(n_windows)
    level_2nd = np.empty(n_windows)

    # Frequency axis for FFT
    freq_axis = fftshift(fftfreq(m_samples, 1/fs))

    # Hann window
    window = signal.windows.hann(m_samples)

    for j in range(n_windows):
        k = j * m_samples
        window_data = data[k:k + m_samples]

        # Apply window and compute FFT
        windowed = window_data * window
        yf = fftshift(fft(windowed, norm="forward")) * hann_factor
        yf_db = 20 * np.log10(np.abs(yf) + 1e-10)

        # Find peaks using CWT
        try:
            peakind = signal.find_peaks_cwt(yf_db, widths=np.arange(2, 4))

            if len(peakind) == 0:
                # No peaks found, use maximum
                idx_1st = np.argmax(yf_db)
                doppler_1st[j] = freq_axis[idx_1st]
                level_1st[j] = yf_db[idx_1st]
                doppler_2nd[j] = np.nan
                level_2nd[j] = -999
            else:
                # Find strongest peak
                peak_levels = yf_db[peakind]
                idx_max = np.argmax(peak_levels)
                idx_1st = peakind[idx_max]

                # Refine peak position
                idx_1st = find_local_peak(idx_1st, 1, yf_db)
                doppler_1st[j] = freq_interpolate(idx_1st, 2, freq_axis, yf_db)
                level_1st[j] = yf_db[idx_1st]

                # Find second strongest peak
                if len(peakind) > 1:
                    # Remove strongest peak and find next
                    mask = np.ones(len(peakind), dtype=bool)
                    mask[idx_max] = False
                    remaining = peakind[mask]
                    remaining_levels = yf_db[remaining]
                    idx_2nd = remaining[np.argmax(remaining_levels)]

                    idx_2nd = find_local_peak(idx_2nd, 2, yf_db)
                    doppler_2nd[j] = freq_interpolate(idx_2nd, 2, freq_axis, yf_db)
                    level_2nd[j] = yf_db[idx_2nd]
                else:
                    doppler_2nd[j] = np.nan
                    level_2nd[j] = -999

        except Exception:
            # Fallback to simple maximum
            idx_1st = np.argmax(yf_db)
            doppler_1st[j] = freq_axis[idx_1st]
            level_1st[j] = yf_db[idx_1st]
            doppler_2nd[j] = np.nan
            level_2nd[j] = -999

        time[j] = j * time_window / 3600

    # Apply threshold to second peak
    doppler_2nd[level_2nd < level_threshold] = np.nan

    return time, doppler_1st, level_1st, doppler_2nd, level_2nd


def save_csv_acf(filename, metadata, time, doppler, spread, level, start_hour):
    """Save ACF results to CSV file."""
    date, callsign, grid, frequency, lat, lon = metadata

    os.makedirs(os.path.dirname(filename), exist_ok=True)

    with open(filename, 'w', newline='', encoding='UTF-8') as f:
        writer = csv.writer(f)
        writer.writerow(["Date", "Callsign", "Grid", "Freq (MHz)", "Lat", "Lon"])
        writer.writerow([date, callsign, grid, str(frequency), lat, lon])
        writer.writerow(["Hour (UTC)", "Doppler (Hz)", "Spread (mHz)", "Level (dB)"])

        for i in range(len(time)):
            writer.writerow([
                round(time[i] + start_hour, 5),
                round(doppler[i], 5),
                round(spread[i], 0),
                round(level[i], 2)
            ])

    print(f"CSV saved to: {filename}")


def save_csv_cwt(filename, metadata, time, doppler_1st, level_1st, doppler_2nd, level_2nd, start_hour):
    """Save CWT results to CSV file."""
    date, callsign, grid, frequency, lat, lon = metadata

    os.makedirs(os.path.dirname(filename), exist_ok=True)

    with open(filename, 'w', newline='', encoding='UTF-8') as f:
        writer = csv.writer(f)
        writer.writerow(["Date", "Callsign", "Grid", "Freq (MHz)", "Lat", "Lon"])
        writer.writerow([date, callsign, grid, str(frequency), lat, lon])
        writer.writerow(["Hour (UTC)", "Doppler_1st (Hz)", "Level_1st (dB)", "Doppler_2nd (Hz)", "Level_2nd (dB)"])

        for i in range(len(time)):
            d2 = "" if np.isnan(doppler_2nd[i]) else round(doppler_2nd[i], 3)
            l2 = "" if level_2nd[i] < -900 else round(level_2nd[i], 2)
            writer.writerow([
                round(time[i] + start_hour, 5),
                round(doppler_1st[i], 3),
                round(level_1st[i], 2),
                d2,
                l2
            ])

    print(f"CSV saved to: {filename}")


def plot_doppler_acf(time, doppler, spread, level, metadata, start_hour, output_dir, show_plot=True):
    """Plot ACF Doppler results."""
    # Import matplotlib here to allow running without display
    import matplotlib.pyplot as plt

    date, callsign, grid, frequency, lat, lon = metadata

    # Adjust time to absolute UTC hours
    time_utc = time + start_hour

    plot_dir = os.path.join(output_dir, 'plots', callsign)
    os.makedirs(plot_dir, exist_ok=True)

    xaxis_title = f"Time on {date} (hours UTC)"

    # Create figure with 3 subplots
    fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
    fig.suptitle(f"Doppler Analysis: {callsign} at {frequency} MHz", fontsize=14)

    # Doppler plot
    axes[0].plot(time_utc, doppler, '.', color='black', markersize=2)
    axes[0].set_ylabel("Doppler shift (Hz)")
    axes[0].grid(True, alpha=0.3)

    # Spread plot
    axes[1].plot(time_utc, spread, '.', color='blue', markersize=2)
    axes[1].set_ylabel("Spread (mHz)")
    axes[1].set_ylim(0, max(3000, np.nanmax(spread) * 1.1))
    axes[1].grid(True, alpha=0.3)

    # Level plot
    axes[2].plot(time_utc, level, '.', color='green', markersize=2)
    axes[2].set_ylabel("S+N Level (dB)")
    axes[2].set_xlabel(xaxis_title)
    axes[2].grid(True, alpha=0.3)

    plt.tight_layout()

    plot_file = os.path.join(plot_dir, f"ACF_Doppler_{frequency}MHz_{date}.png")
    plt.savefig(plot_file, dpi=300)
    print(f"Plot saved to: {plot_file}")

    if show_plot:
        plt.show()
    else:
        plt.close()


def plot_doppler_cwt(time, doppler_1st, level_1st, doppler_2nd, level_2nd,
                     metadata, start_hour, output_dir, show_plot=True):
    """Plot CWT Doppler results with two modes."""
    import matplotlib.pyplot as plt

    date, callsign, grid, frequency, lat, lon = metadata

    # Adjust time to absolute UTC hours
    time_utc = time + start_hour

    plot_dir = os.path.join(output_dir, 'plots', callsign)
    os.makedirs(plot_dir, exist_ok=True)

    xaxis_title = f"Time on {date} (hours UTC)"

    # Scale dot size by level
    level_threshold = -80
    dot_size_1st = np.maximum((level_1st - level_threshold) / 2, 1) ** 2
    dot_size_2nd = np.maximum((level_2nd - level_threshold) / 1.3, 1) ** 2

    fig, ax = plt.subplots(figsize=(10, 4))
    fig.suptitle(f"CWT Doppler Modes: {callsign} at {frequency} MHz", fontsize=14)

    # Plot primary mode (circles)
    ax.scatter(time_utc, doppler_1st, facecolors='none', edgecolors='black',
               s=dot_size_1st, label='Mode A (strongest)')

    # Plot secondary mode (dots) - only valid values
    valid_2nd = ~np.isnan(doppler_2nd)
    ax.scatter(time_utc[valid_2nd], doppler_2nd[valid_2nd], marker='.',
               s=dot_size_2nd[valid_2nd], color='blue', label='Mode B (secondary)')

    ax.set_xlabel(xaxis_title)
    ax.set_ylabel("Doppler shift (Hz)")
    ax.legend(loc='upper right')
    ax.grid(True, alpha=0.3)

    plt.tight_layout()

    plot_file = os.path.join(plot_dir, f"CWT_Doppler_{frequency}MHz_{date}.png")
    plt.savefig(plot_file, dpi=300)
    print(f"Plot saved to: {plot_file}")

    if show_plot:
        plt.show()
    else:
        plt.close()


def main():
    args = parse_args()

    # Handle list commands first
    if args.list_channels:
        list_channels(args.data_dir)
        return

    if args.list_frequencies:
        if not args.channel:
            print("Error: --list-frequencies requires a channel name")
            print("Use --list-channels to see available channels")
            sys.exit(1)
        list_frequencies(args.data_dir, args.channel)
        return

    # Validate required arguments for extraction
    if not all([args.channel, args.freq_index is not None,
                args.start_hour is not None, args.duration_minutes]):
        print("Error: Missing required arguments")
        print("Usage: python extract_doppler.py <channel> <freq_index> <start_hour> <duration_minutes>")
        print("\nUse --help for more information")
        print("Use --list-channels to see available channels")
        print("Use --list-frequencies <channel> to see available frequencies")
        sys.exit(1)

    # Validate start hour
    if args.start_hour < 0 or args.start_hour > 24:
        print("Error: Start hour must be between 0 and 24")
        sys.exit(1)

    print(f"\n{'='*60}")
    print(f"Extracting Doppler data using {args.method.upper()} method")
    print(f"{'='*60}\n")

    # Load metadata
    try:
        date, freq_list, s1, s0, fs, callsign, grid, lat, lon = \
            load_metadata.load_grape_drf_metadata(args.data_dir, args.channel)
    except Exception as e:
        print(f"Error loading metadata: {e}")
        sys.exit(1)

    # Validate frequency index
    if args.freq_index >= len(freq_list):
        print(f"Error: Frequency index {args.freq_index} out of range")
        print(f"Available indices: 0 to {len(freq_list) - 1}")
        list_frequencies(args.data_dir, args.channel)
        sys.exit(1)

    frequency = freq_list[args.freq_index]

    # Calculate sample indices
    time_window = 60  # seconds
    m_samples = int(fs * time_window)
    n_samples = int(args.duration_minutes * m_samples + 1)
    s = s0 + args.start_hour * 3600 * fs

    # Check data bounds
    available_hours = (s1 - s0) / 10 / 3600
    requested_end = args.start_hour + args.duration_minutes / 60
    if requested_end > available_hours:
        print(f"Warning: Requested end time ({requested_end:.2f}h) exceeds available data ({available_hours:.2f}h)")
        args.duration_minutes = int((available_hours - args.start_hour) * 60)
        n_samples = int(args.duration_minutes * m_samples + 1)
        print(f"Adjusted duration to {args.duration_minutes} minutes")

    # Read data
    print(f"Reading {args.duration_minutes} minutes of data starting at {args.start_hour:.2f} UTC...")
    do = drf.DigitalRFReader(args.data_dir)

    try:
        input_data = do.read_vector(int(s), n_samples, args.channel)
        if len(freq_list) > 1:
            data = input_data[:, args.freq_index]
        else:
            data = input_data[:]
    except Exception as e:
        print(f"Error reading data: {e}")
        sys.exit(1)

    print(f"Loaded {len(data)} samples")

    # Metadata tuple for output functions
    metadata = (date, callsign, grid, frequency, lat, lon)

    # Extract Doppler
    print(f"Extracting Doppler shifts using {args.method.upper()} method...")

    if args.method == 'acf':
        time, doppler, spread, level = extract_doppler_acf(data, fs, time_window)

        # Save CSV
        csv_file = os.path.join(args.output_dir, 'csv', callsign,
                                f"ACF_Doppler_{frequency}MHz_{date}.csv")
        save_csv_acf(csv_file, metadata, time, doppler, spread, level, args.start_hour)

        # Plot
        plot_doppler_acf(time, doppler, spread, level, metadata, args.start_hour,
                        args.output_dir, show_plot=not args.no_plot)

    else:  # cwt
        time, doppler_1st, level_1st, doppler_2nd, level_2nd = \
            extract_doppler_cwt(data, fs, time_window)

        # Save CSV
        csv_file = os.path.join(args.output_dir, 'csv', callsign,
                                f"CWT_Doppler_{frequency}MHz_{date}.csv")
        save_csv_cwt(csv_file, metadata, time, doppler_1st, level_1st,
                     doppler_2nd, level_2nd, args.start_hour)

        # Plot
        plot_doppler_cwt(time, doppler_1st, level_1st, doppler_2nd, level_2nd,
                        metadata, args.start_hour, args.output_dir,
                        show_plot=not args.no_plot)

    print(f"\n{'='*60}")
    print("Extraction complete!")
    print(f"{'='*60}")


if __name__ == '__main__':
    main()
