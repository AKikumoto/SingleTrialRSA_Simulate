# proj_rsa_sim (Single-trial RSA simulation): Agent Instructions

Project-specific rules for AI agents and human contributors working in this repository.

## Hard rules

These hold whatever the task. The lab-wide ones (no participant names or IDs in git, no
personal data, `uv` not `pip`, no `git checkout` without being asked) arrive through the
global `~/.claude/CLAUDE.md`; these are the ones a code project adds.

1. **Never invent an answer.** Where no usable result, answer key, or reference exists, say
   so rather than filling the gap with something plausible. It will be graded, published,
   or built on.
2. **State what you verified.** Do not describe anything as checked against the code or
   the data unless you ran it, and say what you ran.
3. **Never edit the libraries from here.** `basic_lib.R` and `basic_theme.R` are the lab's
   `resources/lib_R/` (parent: the PI's `w_ONGOINGRFILES/w_OTHERS/`). `Conj_Sim_Envs.R` is
   this project's own and may be edited here.
4. **Never modify the model sets** (`analysis/configs/rsa_models/<MODEL>/*_M.txt`): they define the
   simulations. A new model set is a new folder.
5. **Never commit build products** (`.rds` outputs, rendered figures over a few MB).
   `.gitignore` covers them; if it does not, fix `.gitignore` in the same commit.
6. **Never bypass a hook.** No `--no-verify`, no override variables.

## Provenance and pinning

- **Every results directory carries a `PROVENANCE.md`**: what was run, from which commit of
  this project and which `lib_R` commit, on what date, by whom, and what was verified
  against what. A results directory without one is unverified.
- **Working documents carry front matter** with `status:` (draft, verified, ready) and
  `verified: <date>, against <what>`, so the next reader can tell how old the claim is.

## Layout

Every lab project has the same folders under the same names, by
[AItools/CLAUDE_SetupNewProject.md, Inside the folders](https://github.com/AKikumoto/CFDLab_projects/blob/main/AItools/CLAUDE_SetupNewProject.md#inside-the-folders)
in CFDLab_projects (PI, 2026-10-18): only `CLAUDE.md` and `README.md` at the top, and anything
else in `scratch/`; raw data in `data/`, never written; code by language in `analysis/`, and the
figures and tables made in `analysis/plot/`; every script is run from `analysis/` and takes its
places from `configs/paths.R` or `configs/paths.m`. Here only what is this project's: no modality folder yet; the first one takes its name from the rule's list.

## Figures

The lab's rules for every figure, panel and plot are
[reference/lab_project_start_and_end.md, Figures](https://github.com/AKikumoto/CFDLab_projects/blob/main/reference/lab_project_start_and_end.md#figures)
in CFDLab_projects: one function per panel, writing the panel and its numbers; composition only
in `compile_figures.R`; ggplot2 unless a reason is given, and numbers computed in MATLAB or
Python are drawn in R from their csv, what ggplot2 cannot draw being placed as an image panel;
no hand-written HTML and no saved notebook outputs; PDF, a 1500 px PNG preview and a Markdown index are what
a figure travels in, Quarto to PDF for a report (PI, 2026-10-11).
Here only what is this project's: panel and table functions in `analysis/plot/`, the theme in
`analysis/plot/theme.R` (`theme_bwL()` from lib_R), the
compiled figures and the indexes in `manuscripts/figures_stats/`, the panels and tables in
`manuscripts/figures_stats/sim/`.

How a figure looks is set in lib_R, not here (PI, 2026-12-01). `theme_bwL()` carries the style
sheet's sizes, so `theme.R` sets none on top of it. Colours come from RColorBrewer
(`brewer.pal(9, "Set1")` and the like) or viridis, defined once in `theme.R`; a continuous value
or a relation takes a RColorBrewer sequential palette (`"Blues"` and the like). A faceted panel
keeps its axes with `facet_wrap(axes = "all", axis.labels = "margins")` (or `facet_grid`), not
lemon. An axis of proportions is labelled with `dropLeadingZero` from basic_lib.R. A PDF is
written with `cairo_pdf`. A vertical line on a time axis (an event's onset) is solid and
black; a horizontal reference line (zero, chance) dashed and grey. A session that makes or changes a figure opens its PDF in Preview
(`open -a Preview <file>.pdf`) and reports only the checkpoints the figure breaks. Rule, Stimulus,
Response and the conjunctions keep the lab's fixed colours (style sheet, Rule-action models). A
project may fine-tune within the rules (an axis free in each facet, for one) when its `theme.R`
or the panel function says so.

## Project context

### Purpose

Read [README.md](README.md) first for what the simulation asks, its structure (the scripts and
their model sets) and where the inputs are, and analysis/configs/DEPENDENCIES.md for the
software and the run order; neither is repeated here. The README keeps the sections and the
outline of the lab's template (AItools/templates/TEMPLATE_PROJECT/README.md; PI, 2026-11-01):
How It Works opens with the three sentences that open the Notion page's Aim, close to its
words, and changes when they do; a part the page does not have is taken from DESIGN's Aim, and a part neither has is said to
be not written yet, never made up (PI, 2026-11-02); no other heading is added, and the format changes in the template, not in
one project. This file adds what
an agent needs to work in the folder. The project moved here from `w_SCRIPTS` on 2026-10-06;
the remaining migration steps (paths into `analysis/configs/`, one run end to end) are in
`scratch/PLAN_REFACTOR.md`.

### Entry point

None single: each `analysis/R/*_Simulate*.R` is one run of one model set, with its settings at
the top. `SingleTrialRSA_SIMON_Simulate.R` is the most recent of the older four (2025-10). The older
four are named after the model set they use (`SingleTrialRSA_<SET>_Simulate.R`, PI, 2026-12-03); the
scripts of 2026-12-01 after their question.

### Package structure

- `analysis/R/Conj_Sim_Envs.R` the local functions: model loading, data generation, decoding, RSA fit
- `analysis/R/*_Simulate*.R` the simulations, one per model set; `analysis/R/z_legacy/` the two earlier versions (`z_old/` until 2026-12-01)
- `analysis/R/FoldRSA_`, `Alignment_`, `Alignment12_`, `SingleTrialRSA_RuleFamily_Simulate.R` copied from proj_rule_seq and
  proj_conj_eegmri on 2026-12-01, only their paths changed (and, 2026-12-03, RuleFamily's probabilities taken at the
  chosen lambda only, unlike its original); their local functions (`is.nanM`, `simulate`,
  `fit`) came with them. `analysis/R/SingleTrialRSA_ClassSize_Simulate.R` is a generic form of proj_rule_seq's ClassSize
  simulation, written 2026-12-01 (PI), its trials made rather than read from AR
- Lab library functions this project added (2026-12-01, PI's OK, from proj_dist_hold's `alignment_sim_lib.R`):
  `factorial_contrasts()` and `gram_cosine()` in `basic_lib.R`, beside `gram_logprob()`; `sim_axes_by_cosine()`
  and `sim_trials_on_axes()` in `conj_simulation_lib.R`
- `analysis/configs/rsa_models/<MODEL>/` the RSA model matrices (inputs, tracked)
- `analysis/configs/` shared infrastructure: `paths.R` (where `lib_R` is; `paths_local.R` untracked)
- `../../../w_LABWORKS/PI/CFDLab_projects/resources/lib_R/` the libraries, outside this repository

### Data

- Inputs are the model matrices under `analysis/configs/rsa_models/`; there is no raw data and `data/` is empty
- `analysis/derivatives/` is empty: the old folder kept no output, so there is nothing to
  match (`scratch/PLAN_REFACTOR.md`); new runs write to `analysis/derivatives/sim/<analysis>/`
  with a `PROVENANCE.md`

### Environment

R (version not recorded; the scripts ran 2020 to 2025) with data.table, tidyverse, broom,
foreach, doMC, doParallel, scales, forcats, stringr, psych, lazyeval, caret and rstudioapi.
`doMC` is macOS/Linux only.

### Simulations for an analysis choice

A simulation run to choose or tune an analysis (a window, a regularisation, a number of folds,
whether a method recovers the effect at this project's size) is built from the lab's libraries
and the PI's method simulations in CFDLab_projects `resources/Simulation/`, calling the
functions the real analysis calls; no simulator is written for the occasion where one exists.
Its settings follow this project's as closely as possible (trials, conditions, channels,
sampling rate, preprocessing), taken from `configs/` and the main scripts, and any that differ
are named with the reason. It is never run on a session's own in `scratch/`: the session
proposes the question, the functions and the settings first, runs it as a main script with its
output in `analysis/derivatives/sim/<analysis>/`, and reports the result as a candidate with
its settings. The analysis changes only with the PI's OK (PI, 2026-11-29).

### Known constraints

- Every script is run with `analysis/` as the working folder (`Rscript R/<script>.R`;
  `Dir_HERE <- getwd()` or `Dir_M <- getwd()`); a clone
  needs `analysis/configs/paths_local.R` pointing at a `CFDLab_projects/resources/lib_R`. No
  script has yet been run to the end from here (`scratch/PLAN_REFACTOR.md`, B2).
- `analysis/R/z_legacy/Conjunction_Simulate.R` and `Conjunction_Simulate_F.R` point at model folders
  (`CONJ_v2`, `CONJ_v1`) that are not in the project (`info/CONFIG_proj_rsa_sim.md`); they are
  kept as the earlier versions, not run.
- `Conj_Sim_Envs.R` and the lab's `lib_R/conj_simulation_lib.R` are near-copies with one
  differing signature; do not "fix" one to match the other without the PI.
- The repository is `AKikumoto/SingleTrialRSA_Simulate` (private); its history holds
  the 2024 copies of the scripts at the root, before the project layout.

## Required reading

Read every README before making any change:

- [README.md](README.md)
- [scratch/PLAN_REFACTOR.md](scratch/PLAN_REFACTOR.md), while the migration lasts
- `CFDLab_projects/resources/lib_R/README_lib_R.md`, outside this repository

There is no `PROVENANCE.md` under `analysis/derivatives/` yet.

Before writing or changing any code, have agent-infra's `packages.md` and
`code-style-short.md` in context (PI, 2026-10-06). The lab's SessionStart hook prints both
in any project folder; if this session did not start with them, read them from
`~/agent-infra/agent_docs/` first.

## Architectural rules

### Broad guidelines

- Locate concerns where they belong
- Enforce ownership and interface design
- Avoid indirection and never duplicate
- Access content by owner
- Limit subpackage surface area

### Configuration localizes in `analysis/configs/`

- This machine's paths live in `analysis/configs/paths_local.*`, untracked
- Scripts read paths from there; no absolute path in a script

## Anti-patterns

### Resist structural growth

- Do not create new top-level directories without approval
- Do not introduce compatibility layers or change interfaces
- Do not store configuration choices with code

### Centralize, do not duplicate

- Do not duplicate and modify existing functions
- Change signatures or configurations to configure
