HIRES pipeline — recovered source repository

Four stages
1. MAKEE: hires_makee_recovery/ contains shared extraction helpers, build recipes
   and modified source/binaries. preserved_recipes/ and preserved_scripts/workflows/
   retain campaign launchers with their original data paths. Inspect the selected
   campaign configuration before running it: these are not generic sample commands.
2. Handle: python hires_handle_base.py --config /path/to/setup/config.json
3. Postprocessing: set HIRES_POSTPROCESS_INPUT_DIR and HIRES_POSTPROCESS_OUTPUT_DIR
   explicitly, then run python hires_postprocess.py. Default paths are historical.
4. PRIMARY analysis (Fe I/Fe II LTE, independent of OSIRIS): python hires_iron_equilibrium_pipeline.py --experiment
   /path/to/setup/processed/analysis --stage all
   Requires an existing validated analysis_config.json and adequate Fe lines.
   SECONDARY, explicitly selected catalog-based alternative: hires_synple_pipeline.py --help

Validation and provenance
Read RECOVERY_STATUS.txt before using recovered code in production.
recovery/ contains source provenance, reconstruction logs, numerical comparisons,
syntax checks and the tested Python/package versions. Surviving source copies
are mapped to original paths in recovery/preserved_sources.json.
Core tests: python -m unittest discover -s tests
Orientation test: python hires_makee_recovery/test_red_orientation.py
Use the recorded environment; numerical versions can affect continuum rounding.

Repository scope
Source, small reference catalogs, tests and recovery records are versioned.
Science FITS, generated plots, atmosphere grids and large caches are excluded.
Existing external dependencies and original science data remain necessary.
Copies under preserved_scripts retain historical path assumptions; continue to
launch operational wrappers from HIRES_definitivo/scripts until intentionally
migrated. Commit updated source snapshots when changing those external originals.

Backups
The local Git history is accompanied by a Git bundle and a source/recovery tar
archive outside this directory. They protect against deleting this directory;
protection against losing this computer requires a copy on another device/server.

Publicación y actualizaciones de Git: ver SUBIR_A_GIT.txt.
