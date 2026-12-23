# FP sweep state (2026-12-21)
Goal: score firing-probability (FP-, FP+-) vs output-gain (A) model on 10-item checklist.
Done: fp_sweep.py (sims -> fp_li.csv, fp_active.csv; verified A-intact == package exactly),
      fp_score.py (-> fp_scorecard.csv, fp_active_summary.csv, fp_fig_cycles.png/pdf).
Decisions: silencing D1 = P_APL 5.5 in phase + APL plasticity off incl. lr_cs_minus; D2 = same with P_APL 6 (fp_li_silP6.csv);
  D2KD = CS- APL rules also on CS+ KCs; FP+- floor apl_coef 0.1; solved = median>0 & Wilcoxon p<.05.
Next: DONE (milestone complete, reported). Outputs: fp_scorecard.csv, fp_active_summary.csv, fp_fig_cycles.png/pdf.

## FPo run (2026-12-22): FP-only on the literature-based model
Goal: L (configs/traditional_model.toml = Fig 1c left; confirmed cr_cs_minus=0, lr_cs_minus=0,
  cr_cs_plus=0, cr_apl=0) + ONLY APL-driven apl_coef changes; same 13 checks, D1/D2 unchanged.
Variants: L; FPo-_x x in {.01,.02,.05,.1,.2,.4}; FPo+-_x_y x in {.02,.05,.1,.2} x y in {.01,.02,.05}.
Code: fpo_sweep.py (reuses fp_sweep.FPMB/one_fly; P_SIL set in worker) -> fpo_li.csv, fpo_active.csv
  (screen 'fpo', log fpo_sweep.log, ~45 s/variant); fpo_score.py (fp_score functions copied verbatim)
  -> fpo_scorecard.csv, fpo_counts.csv, fpo_best_items.csv, fpo_active_summary.csv, fpo_fig_cycles.png/pdf.
Best = max(pass + 0.5 partial), ties -> more passes, then grid order (smaller rates).
Scoring needs scipy: uv run --with scipy python scripts/sweep_apl_mechanism/fpo_score.py
Result: L 2 pass/8 partial/3 fail; best FPo-_0.1 = 10/3/0; FPo+- ties FPo-_0.1 at (0.1,0.01) and (0.1,0.02).
  Remaining partials in best: 5D1, 7D1 (also partial in L: P_APL 5.5 itself disrupts coding), 8 (D2KD).
  % active at test (mean 5 paradigms) FPo-_0.1: CS+ 8.1->4.6, CS- 8.1->0.2 (L flat 8.2/8.3).
Next: DONE (milestone reported).

## Run 4 (gain_, 2026-12-22): gain alone on the literature-based model
Config: traditional_model.toml + cr_cs_minus = 0.10 (= paper value, default.toml; asserted),
  lr_cs_minus = 0, cr_apl = 0, cr_cs_plus = 0 (asserted). Variant "G"; same 100 flies/seeds, CONDS, D1/D2, d2kd.
Code: gain_sweep.py (-> gain_li.csv, gain_active.csv, log gain_sweep.log, ~1 min, foreground);
  gain_score.py (score() verbatim from fpo_score.py) -> gain_scorecard.csv, gain_counts.csv,
  gain_active_summary.csv (all cycles), gain_compare.csv (G | FPo-_0.1 | paper A).
Result: G 6 pass/5 partial/2 fail (FPo-_0.1 10/3/0; paper A 10/3/0).
  Fails: 3 (FND 34->34, no repetition gain), 10 (RL -5->10). Without re-potentiation the gain rule
  only lowers CS- output; FND/RL improvement needs lr_cs_minus. Item 8 pass is trivial (intact gain 0).
  % active at test flat: CS+ 8.23, CS- 8.33 all cycles (gain rule does not change KC firing).
Next: DONE (milestone reported).

## Supp figure candidates (2026-12-22)
make_supp_mechanism.py -> supp_mechanism_cand1 (panel a 5 paradigms) / cand2 (FND+NP) .png/.pdf, supp_mechanism_stats.csv.
Rows L / A / FPo-_0.1; a LI boxplots per cycle; b % active KCs CS+/CS- per cycle (per-fly mean over 5 paradigms);
c FND intact vs D2R KD c1,c5 and NP c5 intact / CS- sil / CS+ sil (D2 = *_P6). Paired Wilcoxon, Holm per row. No reruns needed.
Next: Matthias picks candidate + style choices; scorecard goes in caption/table.

## Run 5 (fpr_, 2026-12-22): FP + drive-gated CS+ restoration (reversal learning)
Goal: FPo-_0.1 fails RL (B KCs silenced in pre-training, spiking-gated CS+ rule can't reach them).
Rule: CS+ (us=True), KCs with drive/(papl*1.0) >= g*thr: apl_coef -= y*(apl_coef - floor); CS- rule unchanged.
Grid: x {.05,.1} x y {.05,.1,.2,.5} x gate G1 (g=1)/G2 (g=.5) x floor {1.0,.67} = 32 variants "FPr_x_y_G_floor".
Conds: as fpo + d2kd_both. d2kd = CS- rule on spiking CS+ KCs REPLACES the restoration rule (as FPo+-);
  d2kd_both = CS- rule then restoration still applied (scorecard uses d2kd only).
Code: fpr_sweep.py (FPRMB subclass of fp_sweep.FPMB; verified y=0 == FPo-_0.1 exactly, intact+d2kd),
  screen 'fpr', log fpr_sweep.log (~1 min/variant) -> fpr_li.csv, fpr_active.csv.
  fpr_score.py (score() verbatim from fpo_score.py; refs L, FPo-_0.1 from fpo_li.csv; extra item 10m = RL c5 median>=20)
  -> fpr_scorecard.csv, fpr_counts.csv, fpr_rl.csv, fpr_active_summary.csv.
Scoring CHANGE (Matthias): solved = Q1 (25th pct) of LI > 0 everywhere (item 2 c1 NP: not solved = Q1<=0);
  gain/reduced/spared Wilcoxon parts unchanged. Paper A rescored from fp_li.csv + fp_li_silP6.csv. Also fpr_quartiles.csv.
Result (Q1 criterion): A 10/3/0 (partial 5D1 6D1 7D1, RL 5->38, Q1 c5 21); FPo-_0.1 9/3/1 (RL fail, Q1 c5 0).
  Best FPr (10/3/0, partial 5D1 7D1 8): x=0.1, floor 1.0, y in {.05,.1,.2}, G1 or G2. e.g. FPr_0.1_0.05_G1_1.0 RL -67->26
  (Q1 15), FPr_0.1_0.2_G1_1.0 RL -63->96. %active test (5 par) c1->c5 CS+ 8.1->4.6-4.8, CS- 8.1->0.3-0.8 (prediction holds).
  Floor 0.67 + x=.05: RL ok but CS+ active rises 8.7->10.1, CS- only ->4.7; x=.05 floor 1 loses FND gain (item 3).
  d2kd: replace-rule -> FND 18->0 (item 8 partial: c1 not spared); d2kd_both FND 18->7 (same c1).
Next: DONE (milestone reported).

## Supp v2 (S7/S8, 2026-12-22)
Models: A (fp_*) = "KC gain modulation"; FPr_0.1_0.05_G1_1.0 (fpr_*) = "KC firing probability modulation".
Done: kcset_sweep.py -> kcset.csv (per-KC sets at test, intact, 100 flies, 26 s; frac_active matches fp/fpr_active exactly).
Done: make_supp_mechanism_v2.py -> supp_mechanism_S7/S8.{png,pdf} (200 dpi), supp_mechanism_v2_stats.csv.
  S7a ylim -180..345 (no whisker caps). S8b counts pooled per fly over 5 paradigms. S8c paired Wilcoxon (same seeds).
Next: Matthias reviews S7/S8.

## D2R KD + over-activation (2026-12-22)
Problem: old `d2kd` in fpr_sweep applied the CS- rule to spiking CS+ KCs AND switched the
CS+ restoration OFF -> FND collapses to LI 0 by c5 (80% of flies exactly 0), contradicting
Fig 5 (KD = controls at c1, no improvement with repetition, still above chance at c5).
A receptor KD removes the DAN->APL modulation, it does not invert the KC rule.
CODE CHANGE: in fpr_sweep.py `d2kd` is now CANONICAL = the former `d2kd_both` (CS- rule on
  CS+ KCs, restoration KEPT); the old inverted rule is `d2kd_invert`; `d2kd_both` stays as
  an alias. CONDS now runs d2kd + d2kd_invert. fp_sweep.py: cond names starting with "d2kd"
  all map to the same (gain) KD. WARNING: fpr_li.csv predates this, its "d2kd" = invert
  (fpr_score.py item 8 reads "d2kd" -> re-running fpr_sweep changes item 8).
New code: d2r_sweep.py (gain = A, fp = FPr_0.1_0.05_G1_1.0; 100 flies, seeds = fly index;
  verified identical to fp_li.csv/fpr_li.csv for intact, gain d2kd, fp d2kd_both/d2kd_invert,
  and k=1 == intact). Log d2r_sweep.log (~6 min, screen 'd2r').
  -> d2kd_li.csv / d2kd_active.csv / d2kd_summary.csv       (part "kd")
  -> partialkd_li.csv / partialkd_summary.csv               (part "partial")
  -> aplover_li.csv / aplover_active.csv / aplover_summary.csv (part "over")
Partial KD mapping: k = fraction of DAN->APL suppression REMAINING; the CS--type rule applied
  during the CS+ is scaled by (1-k) (gain: cr_cs_minus, fp: cr_apl). k=1 == intact, k=0 = full KD.
Over-activation knobs: "papl" = global APL strength x m (papl_cs_plus/minus/test), the mirror of
  the paper's silencing convention (6 -> 5.5 = x0.917); m in {1,1.05,1.1,1.15,1.2,1.3,1.5,2}
  (beyond 1.5 the MB is dark). "rate" = APL-dependent KC plasticity rate x r (gain cr_cs_minus,
  fp cr_apl), papl unchanged; r in {1,2,3,5,10}; lr_cs_minus not scaled.
Headline FND (NF) LI median c1..c5:
  gain intact 38.8 43.8 46.5 48.5 50.1 | gain KD (= invert, identical) 35.6 37.6 38.3 38.8 38.6 (Q1 25-32)
  fp intact   34 18 29 38.5 45 | fp d2kd_both 18 1 -2 1 7 | fp d2kd_invert 18 1 -2 0 0 (80% zeros at c5)
% active KCs (test, mean 5 paradigms) c1->c5: gain flat 8.34 (CS+) / 8.40 (CS-) in EVERY cond
  (intact and KD); fp intact CS+ 7.30->4.36, CS- 7.86->0.25; fp d2kd_both CS+ 5.25->0.82,
  CS- 5.32->0.02 (d2kd_invert 0.02/0.02) -> the "MB goes dark" reading holds for BOTH fp KDs.
Partial KD: gain reproduces the Fig 5 plateau (k=0: c1 92% of control, +3.0 c1->c5 vs +11.3 intact,
  Q1>0 throughout); k interpolates smoothly to the intact rise. fp: ANY k<1 halves c1 (34->18,
  quantised threshold: the KD apl_coef bump crosses a PN-count step) and the curve is
  non-monotonic with Q1<0 at c2-c4 -> no k gives a plateau above chance.
Over-activation: knob "papl" does NOT separate the models (shared thresholding: % active drops
  identically, 8.3 -> 3.8 (m 1.15) -> 0.6 (1.5) -> 0 (2); LI falls in both, 0 at m=2). Only
  m <= 1.10 separates: gain exactly unchanged, fp shifted earlier (c1 34->18, c5 45->50).
  Knob "rate" gives the predicted dissociation: gain LI scales down smoothly and flattens
  (50.1 -> 34.0 at r=10) with % active EXACTLY unchanged; fp % active CS- collapses
  (7.86 -> 0.01 at c1) and CS+ 5.4 -> 2.9, LI saturating flat at 34. NP (elemental): "papl"
  reduces it in both; "rate" INCREASES it in both (gain c5 21.6 -> 38.5; fp 47 -> 38.8 flat).
Next: Matthias decides how/if S7c and the Fig-5 model text change (nothing re-rendered).

## Supp S7 collapsed to ONE figure + canonical-KD rescore (2026-12-22, evening)
Matthias: S7 + S8 become a single supplementary figure, still named S7.
RESCORE: fpr_score.py item 8 now reads the CANONICAL KD. d2kd_li.csv (cond
  "d2kd_both") is mapped model gain->A, fp->FPr_0.1_0.05_G1_1.0 and appended to
  `li` as cond "d2kd_canon"; variants without canonical data fall back to their
  own "d2kd" (= inverted rule) and their numbers string is tagged "[inverted KD]".
  Intact rows of d2kd_li.csv verified identical to fp_li.csv / fpr_li.csv.
  COUNTS UNCHANGED: A 10/3/0 (5D1 6D1 7D1), FPr_0.1_0.05_G1_1.0 10/3/0 (5D1 7D1 8).
  Only item 8's numbers move: FP "KD FND 18->0" -> "18->7, gain -10 vs 12";
  gain "36->39, gain 2 vs 9" (grade pass, unchanged). So item 8 is still partial
  for FP because c1 is NOT spared (18 vs 34, Q1 0.8), not because c5 hits zero.
New: make_supp_mechanism_S7.py -> supp_mechanism_S7.{png,pdf} (6.85 x 7.9 in, 200 dpi),
  supp_mechanism_S7_stats.csv (112 rows, panel column a/b/c/d).
  a  unchanged (LI per cycle, 6 paradigms x 2 models, ylim -180..345); paradigm
     codes spelled out: Simple / FND / FPD / Positive patterning / Negative
     patterning / Reversal.
  b  scorecard, 10 rows (was 13): items 5,6,7 collapse their D1/D2 pair to the
     WORSE grade; row order 1,2,3,4,9,10,5,6,7,8 with plain-language labels.
     Collapsed counts 7 pass / 3 partial / 0 fail for BOTH models (gain: 5,6,7
     partial; fp: 5,7,8 partial). Legend shows pass/partial only (no fail).
     Both pair members' grade + numbers go to the stats CSV for the caption.
  c  ONE axes, 4 x-positions (gain c1, gain c5 | fp c1, fp c5), hue intact vs
     canonical Dop2R KD; paired Wilcoxon, Holm within each model; all ***.
     gain 38.8->35.6 (c1), 50.1->38.6 (c5), KD repetition gain +1.8 vs +9.1.
     fp 34->18 (c1), 45->7 (c5), KD gain -10.5 vs +12.0.
     y tick "0 (chance)" in red marks chance.
  d  NEW: % active KCs at test (CS+/CS-, cycles 1-5, intact, mean over the 5
     discrimination paradigms), one row, two axes. gain flat ~7.8 median both
     roles; fp CS+ 7.8->4.4, CS- 7.8->0.25. Reads from d2kd_active.csv.
Old supp_mechanism_S8.{png,pdf} and supp_mechanism_v2_stats.csv LEFT on disk
  (make_supp_mechanism_v2.py still produces them; it asserts 10/3/0, still true).
CAVEAT for the discussion: with the canonical KD the FP model's KD is no longer
  pinned at zero at c5 (median 7, Q1 5 -> above chance), so the incompatibility
  with Fig 5 is that FP KD is already halved at ONE cycle (not spared) and then
  DECLINES with repetition, not that it collapses to chance.
Next: Matthias reviews supp_mechanism_S7.png, then captions + manuscript.

## Harness audit (2026-12-22) -- items 6 and 7 were HARNESS BUGS, one shared cause

Brief: verify independently whether (i) item 6 phase-specific NP and (ii) item 7
one-cycle FND under silencing are harness bugs or real model failures.
VERDICT: both are harness bugs, with a SINGLE shared cause.

CAUSE. The "D1" silencing definition (suffix "", P_SIL = 5.5) lowers
  P_APL 6 -> 5.5 during the silenced phase ON TOP of switching APL-dependent
  plasticity off. That P_APL reduction was imported from the Figs S4/S5
  opposing-traces refutation, where P_APL is the ONLY handle on APL
  (make_supp6.py / make_supp7_inhib_sweep.py use it for _DUAL only, never for
  the main model). It contradicts the paper's own definition of APL engagement,
  M&M l.120: "APL's divisive inhibition is identical during CS+ and CS-
  (P_APL = 6 in both): the CS+/CS- asymmetry is carried entirely by which
  plasticity rules apply, i.e. by APL being engaged or suppressed, and not by a
  graded change in the strength of the sparse-coding inhibition."
  => D2 (suffix "_P6", plasticity off only) IS the paper-consistent silencing.

Decomposition on model A, 100 flies (scratchpad decomp.py), medians, drop% vs intact:
  component                              FND c1   FND c5   DC c5   NP c5
  P_APL 6->5.5 both phases, plast ON       110%      86%     34%    176%
  plasticity OFF both phases, P_APL 6       13%      28%     14%    131%   <- D2
  both (= D1 sil_all)                      134%     124%     43%    313%
  P_APL 6->5.5 CS+ only, plast ON           94%      63%     21%    119%
  So the cycle-1 FND collapse is ENTIRELY the P_APL reduction. Plasticity-off
  alone leaves cycle-1 FND spared (13%), exactly as Fig 2c requires
  (F2,32 = 0.04, p = 0.96). Independent refutation of D1: it also drops DC c5
  by 43% and FPD by 27%, while Fig 2b shows DC unaffected.
  Sanity check passed: minus_both == minus_plast_only exactly (with CS--phase
  plasticity off the CS- presentation changes no state, so its P_APL is moot).

REFUTED candidates (checked, all clean -- do not re-investigate):
  - sil_plus is NOT inverted: `sil = self.sil_plus if us else self.sil_minus`
    and us=True IS the reinforced CS+ presentation (fp_sweep.py / fpr_sweep.py).
  - No silencing at test: MushroomBody.test() and FPMB.test() always use
    cfg.papl_test = 6.
  - No papl_out leak into the next cycle: diag.py -> "CS+ calls at non-6 papl
    under sil_minus: 0 / 90". simulation.py gives NP the SECOND CS+ (B+)
    papl_out, not the CS-'s; other paradigms pass config.papl_cs_plus.
  - No off-by-one in cycle coverage.
Fig S2 (make_supp5.py) is NOT a silencing figure: its second column restricts
  the targeted-KC PLASTICITY to the CS- (cr_cs_plus_inhib = 0) and keeps
  P_APL = 6 in both phases; no P_APL 5.5 condition appears anywhere in it.
  Panel (g) = the Fig 1c full model. Caption says "only during the CS-", i.e.
  the recollection of "only during CS+" has the phase backwards. The harness's
  item-6 EXPECTATION is right (data: CS- silencing abolishes NP F2,31 = 8.52
  p = 0.0011; CS+ silencing no effect F2,33 = 0.21 p = 0.81).

FIX (fpr_score.py only; model and sweep data untouched, no re-simulation --
all D2 data already existed in fp_li_silP6.csv and the _P6 conds of fpr_li.csv):
  - loop reordered to (("D2","_P6"), ("D1","")) with both definitions documented
    in a comment, D1 explicitly marked sensitivity-only;
  - new `definition` column in fpr_scorecard.csv;
  - ITEMS headline list is now ["1","2","3","4","5D2","6D2","7D2","8","9","10"];
  - fpr_counts.csv = canonical (D2); D1 counts split out to fpr_counts_D1.csv.

BEFORE -> AFTER (items 5,6,7,8; 1-4 and 9,10 unchanged):
  A (gain)
    5  partial 3/5; DC43 FND124 NP313 FPD27 PP9; NPsil -43
       -> pass    5/5; DC14 FND28  NP131 FPD5  PP-19; NPsil -7
    6  partial NP CS-sil -7, CS+sil -2 (int 22)
       -> pass    NP CS-sil -7, CS+sil 22 (int 22)
    7  partial drop c1 134%, c5 124%  -> pass drop c1 13%, c5 28%
    8  pass (unchanged) KD FND 36->39, gain 2 vs 9
    counts 7 pass / 3 partial / 0 fail  ->  10 / 0 / 0
  FPr_0.1_0.05_G1_1.0 (FP)
    5  partial 2/5; DC46 FND134 NP207 FPD46 PP21
       -> pass    5/5; DC14 FND27 NP117 FPD27 PP-11; NPsil -7
    6  pass (both) NP CS-sil -7, CS+sil 50 (int 47)
    7  partial drop c1 135%, c5 134%  -> pass drop c1 0%, c5 27%
    8  partial (unchanged) KD FND 18->7, gain -10 vs 12
    counts 7 pass / 3 partial / 0 fail  ->  9 / 1 / 0, the ONLY partial = item 8
  All other FPr variants: 9/1/0 (FPr_0.05_0.05_G2_0.67's partial is 5D2).
  => the scorecard is no longer a tie: the two mechanisms are separated by the
  Dop2R KD alone, which is exactly the dissociation the Discussion wants.

CAVEAT: `spared` uses a 0.15 drop threshold and the canonical drops are 0.13
  (FND c1) and 0.14 (DC c5) -- close to the boundary, worth stating in the
  caption rather than relying on the threshold silently.

NOT DONE (deliberately, brief said no figures/no manuscript edits):
  - make_supp_mechanism_S7.py still collapses the D1/D2 pair to the WORSE
    grade. That rule must become "use the canonical D2 grade; report P_APL 5.5
    as a sensitivity note", and its 7/3/0 assertion updated, then re-render.
  - make_supp_mechanism_v2.py asserts 10/3/0 and will now be wrong too.
  - Manuscript untouched; no existing claim in it is contradicted by this audit
    (M&M l.120 is what the fix restores consistency WITH).

## Direction-aware grading + S7 re-render (2026-12-22, 18:50)

`fpr_score.py`: "k of n sub-criteria" replaced by a tri-state rule applied to
**every** item: `pass` (all criteria met) / `partial` (right direction, short of
threshold) / `contradicts` (model moves opposite to the fly data on any
criterion). Helpers `c_solved`, `c_unsolved`, `c_retained`, `c_reduced`,
`c_increase`, `c_flat`; item grade = worst state. Item 8 gained a `c_flat(KD
c1, KD c5)` criterion (flies' KD FND is flat and above chance, never
declining). New `tile` column in `fpr_scorecard.csv` = short number string
drawn inside each figure tile; `pc()` formats signed % change with a unicode
minus. Counts CSVs now use the column `contradicts` instead of `fails`.

Headline results (canonical D2 silencing, canonical `d2kd_both` KD):
- **A (KC gain modulation): 10 pass / 0 partial / 0 contradicts**
- **FPr_0.1_0.05_G1_1.0 (firing probability): 9 pass / 0 partial / 1
  contradicts** — item 8 only (KD FND 18 → 7, gain −10 vs +12 intact).

Changes beyond that one: for the two headline models the only other moves are
the **D1 sensitivity rows** (A: 5D1/6D1/7D1; FP: 5D1/7D1) partial →
contradicts, because under D1 the control paradigms fall to chance
(`c_retained` → contradicts). These rows are no longer graded on the figure;
they go to the stats CSV as a sensitivity note. Across all 35 sweep variants
178/455 cells changed label (mostly non-headline variants; e.g. item 8
pass→contradicts ×18, item 3 fail→contradicts ×12).

`make_supp_mechanism_S7.py` now: grades the three silencing rows from the
CANONICAL D2 item (`5D2/6D2/7D2`), no worse-of-pair collapsing, no stale
assertion; prints numbers inside every tile; panel b is its own full-width
band (10 rows at 0.257 in pitch, tile height 0.72 row units) so the two-line
row labels breathe; panel c has **no** significance marks (medians/quartiles
go to the stats CSV instead — 100 simulated flies); panel d carries a
"cycle 1 → 5" arrow over each role group. `stars()/holm()/bracket()` deleted.

Near-threshold `spared` numbers now in the stats CSV (`drop_frac` column,
panel b rows): gain model — APL silenced FND c1 −12.9%, simple c5 −13.7%, PP
c5 +18.6%, Dop2R KD FND c1 −8.8%; FP model — FND c1 0.0%, simple c5 −14.3%,
PP c5 +10.6%, Dop2R KD FND c1 −32.4% (the one that is NOT spared).

Outputs (all in this directory): `supp_mechanism_S7.png` / `.pdf` (6.85 in,
200 dpi, 18:52), `supp_mechanism_S7_stats.csv`, `fpr_scorecard.csv`,
`fpr_counts.csv`, `fpr_counts_D1.csv`. Nothing committed; manuscript repo
untouched. `make_supp_mechanism_v2.py`'s `assert tuple(cnt) == (10, 3, 0)` is
still stale (that script was left alone).

## S7 cut to three panels (2026-12-22, 20:20)

Matthias dropped the scorecard tile panel entirely (it over-weighted a side
point). `make_supp_mechanism_S7.py` now has exactly three panels, re-lettered:
a = LI per cycle, 6 paradigms x 2 mechanisms (unchanged); b = ex-c, Dop2R KD
(canonical `d2kd_both`), FND cycles 1/5, intact vs KD, no significance marks;
c = ex-d, % active KCs CS+/CS- cycles 1-5, intact, "cycle 1 -> 5" arrows.
Removed: `ROWS`/`GRADES`/`GLOSS`/`panel_b` tiles, the `fpr_scorecard.csv` read,
`spared_margins()`, the grade-colour constants and the `Patch` import. The
near-threshold `drop_frac` numbers survive only where the figure shows them:
each panel-b row now carries `drop_frac` (gain 0.088 c1 / 0.240 c5; FP 0.324 c1
/ 0.822 c5). Grading provenance stays in `fpr_score.py` / `fpr_scorecard.csv`,
unmodified.
Layout rebalanced for the shorter figure: 6.85 x 6.45 in (was 7.9 high), 200 dpi.
a band 6.02..3.12 in (hspace 0.42), b 0.85..3.05 x 0.58..2.48, c 3.70..6.80 same
band. Stats CSV now 86 rows, panel column a/b/c only. No whisker-clipping
warnings. Nothing committed; manuscript repo untouched.
