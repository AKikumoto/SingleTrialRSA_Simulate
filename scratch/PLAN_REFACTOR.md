# PLAN_REFACTOR: SingleTrial_DecodeEncode_RSA_Simulate (Single-trial RSA simulation)

## Goal

w_SCRIPTS/P.MethodTest/SingleTrial_DecodeEncode_RSA_Simulate を、このproject folderに移す。
パスと設定を1か所にまとめ、1本を最後まで走らせる。機能は追加しない。

## Why

- 新しい5本は rstudioapi で自分の場所を探すので、RStudioの外では動かない
- ライブラリを ~/Dropbox/w_ONGOINGRFILES/w_OTHERS から source している
- 古い2本(Conjunction_Simulate.R、_F.R)が指す model folder(CONJ_v2、CONJ_v1)がフォルダに無い
- projectの型になっていなかった

## Rules followed

- CFDLab_wiki/AItools/CLAUDE_MigrateProject.md(/cfdlab-admin-migrate)
- CFDLab_wiki/AItools/CLAUDE_SetupNewProject.md
- w_PROJECTS/README_w_PROJECTS.md
- 前例: P.MethodTest/proj_dim_sim(同じ日、同じ型)
- agent-infra: packages.md, code-style-short.md

## Decisions (PI、2026-10-06)

- slug: proj_rsa_sim(Notionのページ「Single-trial RSA simulation」を新しく作った)
- 置き場所: w_PROJECTS/P.MethodTest/proj_rsa_sim/
- 主な解析言語: R
- GitHub の AKikumoto/SingleTrialRSA_Simulate(private、2023〜2025の16コミット)をこのフォルダのリポジトリにする。履歴は残し、新しい配置と2025年版のscriptをその上にコミットする(PI、2026-10-06)
- 課題は無い。rigにもBoxにも置かない
- model set のフォルダは script の隣(analysis/)に、名前そのままで置く(scriptが file.path(Dir_HERE, "<MODEL>") で探すため)。2026-10-18、labの共通配置で analysis/configs/rsa_models/<MODEL>/ へ(名前そのまま)、script は analysis/R/ へ
- ラボの参照用コピーは CFDLab_projects/resources/Simulation/SingleTrialRSA/(analysis/ と同じ内容)
- 最初のコミットはPIの指示で行う

## Scripts and model sets

| script | model set | 最終更新 |
|---|---|---|
| z_legacy/Conjunction_Simulate.R | CONJ_v2(無い) | 2020-10 |
| z_legacy/Conjunction_Simulate_F.R | CONJ_v1(無い) | 2024-07 |
| SingleTrialRSA_TSNCONJ_Simulate.R | TSNCONJ | 2024-07 |
| SingleTrialRSA_CONJ_E_Simulate.R | CONJ_E | 2025-09 |
| SingleTrialRSA_PTSRCONJ_Simulate.R | PTSRCONJ | 2025-03 |
| SingleTrialRSA_SIMON_Simulate.R | SIMON | 2025-10 |

CONJ、PTSRCONJ_E、TDSCONJ は、どの script も読まない。

2026-12-03 に2本を直した(PI): CONJ_E の script は CONJ/ を指し、model に4つしか名前を付けていなかった(使う行列 ODDEVEN、CONJ_H は CONJ_E/ にしか無い)。読み先を CONJ_E/ にし、名前をファイル名から付けた。SIMON の script は model のファイルを analysis/ で探していた。Dir_RSAMODEL から読むようにした。どちらも parse だけ確かめた。走らせるのは B2。

2026-12-03、4本を使う model set の名で改名した(PI): Conjunction_Simulate_F_Congruency.R → SingleTrialRSA_TSNCONJ_Simulate.R、_Expand_3rules.R → SingleTrialRSA_CONJ_E_Simulate.R、_Expand_4rules.R → SingleTrialRSA_PTSRCONJ_Simulate.R、SimonTask_Simulate.R → SingleTrialRSA_SIMON_Simulate.R。中身は1行目の注記だけ変えた。

## Where files went

README.md の表「Where the w_SCRIPTS files went」に同じ。55ファイル、checksumで確認済み。
同日に軽い整理(PIの指示): .Rhistory 4個を削除、行き先の無い2本を analysis/z_old/ (今は analysis/R/z_legacy/、2026-12-01 に z_old/ から改名) へ、Expand の2本の名前から括弧を外した。

## Increments

- [x] A: 移す(2026-10-06)。コピー、checksum、MOVED_TO.md、README、DESIGN、PROTOCOL、CONFIG、CLAUDE.md、.gitignore、git init、Notionページ、ラボの参照用コピー
- [x] A-commit: GitHub の履歴の上に最初のコミット(2026-10-06)
- [x] B1: パスを analysis/configs/ にまとめた(2026-10-06)。Dir_HERE <- getwd()、configs/paths.R が Dir_R を決める。rstudioapi は外した。parse は全本通る。動かすのは B2
- [ ] B2: SingleTrialRSA_SIMON_Simulate.R を最後まで走らせる(古い出力は無いので、動くことだけ確かめる)
- [ ] B3: 残りは、使う予定が出たときに1本ずつ

## Delete

- [x] .Rhistory 4個(2026-10-06、整理で)

## Known issues (記録のみ、直さない)

- CONJ_v1、CONJ_v2 が無い。CONJ/ が同じものかは未確認
- CONJ/CONJ_M.txt は 2025 年版で Simon 型の 8x8(見出し付き、CRLF)に置き換わっている。2024 年版(53f856b)は 12x12 の単位行列。今は どの script も CONJ/ を読まない
- Conj_Sim_Envs.R と lib_R/conj_simulation_lib.R は180行ずつの近いコピーで、sort_decode の引数が違う
- seed を set している script が見当たらない(読んだ範囲で)
- GitHub 版(2024-09)と w_SCRIPTS 版(2025)で、Expand の2本と CONJ/、PTSRCONJ_E/ が違う。新しい方を採った。古い方は履歴にある
- ブランチ mcf(Michael Freund、2024-07、3コミット、未merge)に関数版(utils.R、params.R、example.R。RSA と encoding の比較)がある。取り込まない(PI、2026-10-07)。ブランチはそのまま
- 出力(<sess>_simulatedDimScore.rds)は作業フォルダに書かれ、古いものは残っていない

## External dependencies

- CFDLab_projects/resources/lib_R: basic_lib.R、basic_theme.R(親は w_ONGOINGRFILES/w_OTHERS)
- R packages: data.table, tidyverse, broom, foreach, doMC, doParallel, scales, forcats, stringr, psych, lazyeval, caret
