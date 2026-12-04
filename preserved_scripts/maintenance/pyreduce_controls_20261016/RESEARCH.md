# Published-method control, 2026-10-16

PyReduce source: https://github.com/ivh/PyReduce , commit 07dcb47411616d9a2c690ce1bff589ad92cdf03b. Original source and license in vendor/. Original continuum_normalize runs unmodified. Adapter: fixed 0.15-A median fitting bins; broad-feature masks; interpolate fitted continuum over masked bands. Science flux is never smoothed. The initial per-order legacy continuum is retained as a preconditioner, therefore this is a test of a global residual continuum, not a replacement for instrumental blaze correction. No splice_orders call or official ESO recipe is run.

Sources:
- https://pyreduce-astro.readthedocs.io/en/latest/pyreduce.html : continuum approaches from above using large-scale smoothing; smoothing parameters are not fully automatic.
- https://arxiv.org/abs/2006.13098 : RASSINE operates on merged 1D spectra; reported accuracy depends strongly on spectral crowding. Earlier local RASSINE/UVES_popler tests are documented in documentation/normalization_redesign_20261013/STATUS.md; avoid repeating them without new controls.
- https://arxiv.org/abs/2601.19973 : joint constrained model of stellar absorption, tellurics and continuum/instrument response; potential next route where envelope methods confuse broad absorption and continuum. Not implemented here.

Validation: narrow and broad multiplicative lines injected into baseline merged spectrum, then the global continuum is REFITTED. The expected EW is defined relative to fixed initial continuum; this tests incremental response only, not absolute astrophysical continuum or extraction. The independent merge line-transfer check is also retained. Model parameters fixed before inspecting injected recoveries. Protected-band interpolation is an assumption and not certified Teff normalization. Error arrays omit continuum uncertainty and inherited covariance. Negative science samples retained. All outputs TESTONLY, production untouched.

Adapter checks and branches:
- pyreduce_continuum_20261016: unit-scale input; rejected as general recipe because the blue continuum of 83069 collapses to the routine's numerical floor. Small injection biases in a pathological continuum are NOT acceptance evidence.
- pyreduce_scaled_20261016: multiply both spectrum and initial continuum/error by 1000 before calling upstream, divide returned continuum by 1000. This tests upstream's intensity-dependent parameter; fails the absolute residual-continuum sanity gate in 83069. Do not adopt.
- pyreduce_fitmask_20261016: same explicit scaling; fit excludes normalized error >=0.1 and absolute normalized flux >=3, in addition to fixed broad-band masks. These are FITTING exclusions only; science samples retained. The excluded low-SNR edges have interpolated/held endpoint continuum and are not independently validated. Selection on normalized uncertainty can itself depend on the initial continuum and requires follow-up. Parameters were changed for numerical validity, not to optimize injected EWs; all trials retained.

None of these is a full PyReduce reduction, nor an ESO pipeline invocation. A global multiplicative correction common to overlapping orders cannot remove their relative mismatch. Its purpose here is to test continuum shape independently of inter-order scaling; do not claim successful order stitching from these tests alone.
