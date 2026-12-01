# Serial dependence has concurrent perceptual and post-perceptual sources

Analysis code and de-identified trial data for an orientation reproduction study with alternating mental-rotation (Trial A) and non-rotation (Trial B) trials. The analyses examine how the preceding stimulus and mentally rotated outcome relate to responses on the next trial.

## Contents

- `data/`: de-identified MATLAB MAT files containing trial stimulus and response fields. Participant names, age, sex, original timestamps, and machine paths are omitted. Participant labels are pseudonyms.
- `code/AB*.m`: analyses of Trial A to Trial B transitions.
- `code/BA*.m`: analyses of Trial B to Trial A transitions.
- `code/Figure*.m` and `code/figureS1*.m`: plotting scripts.
- `code/ErrorScatter/`: response-error variability analysis and explanation.

The source analyses were developed with MATLAB R2021a. Start with `AB0_combineDate_260311.m` or `BA0_combineDate_260311.m` from the `code` folder. Some scripts depend on third-party MATLAB functions, including Circular Statistics Toolbox functions, which are not bundled here. The full code package has not yet been verified to run from a clean environment. The accompanying Chinese code notes describe the analysis sequence and known limitations. No new statistical results were generated when preparing this repository.

The public MAT files were derived from read-only original files and retain only fields read by the initial analysis scripts. Do not use this repository as a substitute for the final manuscript's description of exclusions and statistical methods.
