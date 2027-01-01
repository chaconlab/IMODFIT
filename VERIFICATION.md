# Verification against the original programs

Checked on 2026-12-29 (rcd, FRODOCK and IMOD also on 2026-12-28). "Original" means the program built from the git main branch of this repository (or its shipped binary where the source cannot be built alone). The owner considers the refactor correct.

Original = git main "version 1.0" (2024-08-12) built with compile_imodfit.sh (g++ wrapper -D_FORTIFY_SOURCE=0). Commands: imodfit 1sx4A.pdb 1oel.ccp4 (golden cases --filter 1 and 2, seed 7, 1500 it; seeds 11 and 12 with 800 and 600 it), pdb2vol (two runs), rmsd, voltool (three runs). 58 of 62 files identical (fitted PDB, movie, log, run.out, maps). The four f_score.txt differ only in column D_Score_Avg: the original prints 4.4906e-35 (uninitialised), HEAD 0; the other columns are identical. The owner considers the refactor correct.
