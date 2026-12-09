# scripts_v1.1 — Jython stage scripts pointing at SACHET v1.1 (12 Oct 2026)

Copies, never edits, of `../scripts/`:
- `SACHET_Endosome_Tracking_pipeline_v1.1.js` — copy of `../scripts/SACHET_Endosome_Tracking_pipeline_v1.1.js` (INTERPOLATION_WIDE = 2).
- `sachet_run_lib.py` — copy of `../scripts/sachet_run_lib.py`; only `JS_NAME = "SACHET_Endosome_Tracking_pipeline_v1.1.js"` and
  `LIB_VERSION = "1.1.0"` changed (the module name must stay `sachet_run_lib` for `import`).
- `SACHET_2_PreRun_SACHET_v1.1.py`, `SACHET_5_Detailed_SACHET_v1.1.py` — copies; only the VERSION string changed. They load
  `sachet_run_lib.py` from `-Dsachet.dir` (= this folder), hence the v1.1 JS; every output's params.txt shows INTERPOLATION_WIDE = 2
  and the stage logs (`sachet_prerun/prerun_log.json`, `sachet/sachet_log.json`) record `sachet_script` = this folder's JS.
Used by `../test/integration/run_chain_v1.1.sh` (launcher `fiji_run_v1.1.sh`).
