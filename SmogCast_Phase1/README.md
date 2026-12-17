# SmogCast, Phase 1

## Files

- `serial.c`: serial baseline
- `smog_common.h`: instructor generator (unchanged)
- `compare.py`: instructor reference test (unchanged)
- `reference/`: instructor reference outputs
- `run.sh`: build, test and time
- `SmogCast_Phase1_Report.docx`: report for A1.1 to A1.4

## Build and run

    ./run.sh

Or by hand:

    gcc -O2 -std=c11 -o serial serial.c -lm
    ./serial 120 32 mine_S.txt
    python3 compare.py reference/ref_S_n120_M32.txt mine_S.txt
    ./serial 480 4 mine_M.txt
    python3 compare.py reference/ref_M_n480_M4.txt mine_M.txt

Arguments: grid size, number of members, output file.
The program also writes `hotspots.csv` and `probmap.csv`.

## AI use

An AI assistant (Claude) was used for debugging.
