#!/bin/bash
cd /home/aguado/Desktop/HIRES_definitivo/scripts/interactive_continuum
export MPLCONFIGDIR=/tmp/hires_interactive_mpl
export OPENBLAS_NUM_THREADS=1
exec /home/aguado/miniconda3/bin/python -u app.py --port 8765
