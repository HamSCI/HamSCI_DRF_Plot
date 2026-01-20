# Claude Session Log

## Session: 2026-01-20

**LLM:** Claude Opus 4.5 (Anthropic)
**Model ID:** claude-opus-4-5-20251101
**Date/Time:** 2026-01-20

### Task

Created a unified Python script (`extract_doppler.py`) to extract HF Doppler data from HAMSCI PSWS Grape receiver data, generate plots, and export to CSV.

### Summary

The user requested a script that would:
1. Extract Doppler frequency traces from spectrum data for a particular propagation mode
2. Plot the extracted values
3. Export all values to a CSV file

### Work Completed

Created `extract_doppler.py` with the following features:

- **Two extraction methods:**
  - `acf` (autocorrelation function): Fast, single-peak extraction per time window
  - `cwt` (continuous wavelet transform): Multi-peak extraction for detecting multiple propagation modes

- **Command-line interface with options:**
  - `--list-channels`: Show available data channels
  - `--list-frequencies`: Show available frequencies for a channel
  - `--method acf|cwt`: Choose extraction algorithm
  - `--no-plot`: Skip plot display (still saves to file)
  - `--output-dir`: Custom output directory

- **Outputs:**
  - CSV file with metadata headers and extracted data
  - PNG plot saved to `output/plots/<callsign>/`

### Files Created/Modified

- **Created:** `extract_doppler.py` - Main extraction script

### Usage Examples

```bash
# List available channels
python extract_doppler.py --list-channels

# List frequencies for a channel
python extract_doppler.py ch0_G4HZX --list-frequencies

# Extract 60 minutes starting at 8:00 UTC using ACF method
python extract_doppler.py ch0_G4HZX 0 8 60

# Extract using CWT method (detects multiple modes)
python extract_doppler.py ch1_W2NAF 0 14.5 30 --method cwt
```

### Based On

The script consolidates functionality from:
- `grape_acf_doppler_spread.py` (ACF method)
- `grape_fft_CWT_tracking_prophet.py` (CWT method)

Both original scripts by Gwyn Griffiths G3ZIL.
