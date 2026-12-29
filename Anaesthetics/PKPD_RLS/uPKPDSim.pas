{
  This file is part of anaesthesia-sims.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later

  anaesthesia-sims is free software: you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free
  Software Foundation, either version 3 of the License, or (at your
  option) any later version. It is distributed WITHOUT ANY WARRANTY; see
  the file LICENSE at the top of the repository for details.
}

unit uPKPDSim;

{*******************************************************************************

    The closed loop of PKPD_RLS, with no user interface in it: a model
    patient (TM3Comp, the three-compartment PK/PD model of
    ../PK-PD_FPC/uModel3Comp.pas) whose infusion pump is driven by the
    self-tuning pole-placement controller of uRLSControl.pas. One Step is
    one pump cycle (T_Pump, 10 s) and is what the original program's timer
    handler did (uFMXMain.pas, Timer1Timer), in the same order:

      1. the clock and the volume given move on by one cycle;
      2. the set point is worked out for the new time;
      3. the controlled variable is measured from the state as it stands
         (before this cycle's infusion acts), with noise added;
      4. the model is advanced one cycle at the present infusion rate;
      5. the controller is given the measurement, the rate that has just
         run and the set point, and returns the rate for the next cycle,
         limited to MaxRate.

    Differences from the original, each on purpose:

    - Any of the model's drugs can be controlled, not only propofol. The
      controlled variable is the BIS (propofol only: the Eleveld BIS model
      is the only pharmacodynamic one here) or the effect-site
      concentration. The original had the second as a commented-out set
      point, "4 - 1*sgn(sin(t/800))".
    - The model step is given the infusate's own concentration. The
      original passed ml/min and a 10 s interval to Analytic_Single_Step,
      which multiplies the two: right only because 1 % propofol is
      10 mg/ml and the cycle 10 s. Here the rate passed is
      (ml/h)/60 * Concentration / T_Pump, which is the same number for
      propofol and the right one for every other drug.
    - For effect-site control the controller's first guess at the plant
      gain (theta 5) is taken from the drug's steady state, the
      concentration one ml/h holds: with the original's BIS guess, -0.001,
      the gain has the wrong sign for a concentration, the control law
      asks for a negative rate, the pump stays at zero and nothing is
      ever learnt. BIS control starts from the original's numbers
      unchanged.
    - Effect-site control also sets the controller's GainSign to +1 (more
      drug, more concentration). Without it the loop fails more often than
      not once the measurement is noisy: it starts at zero concentration,
      where the first samples are all noise, the estimate of B can come
      out negative, and from then on the law asks for a negative rate,
      the pump stays off and there is nothing to correct the estimate. In
      12 runs of propofol to 3 mcg/ml (noise SD 0 to 0.1, three seeds
      each) 8 stuck like that; with the safeguard none does. BIS control
      sets it to -1 (more drug, less BIS). With the original's timing it
      was left at 0, the safeguard having made the tracking worse there;
      with the timing corrected (next note) it is needed.
    - The controller's timing is corrected (TRLSController.AlignedTiming,
      on for every drug and model: see uRLSControl.pas for what was a
      sample out). Starting from the original's guess, 16 noise seeds, 4
      hours, propofol (Eleveld) to a BIS of 50, mean |error| from 10
      minutes on: 1.74 with the original's timing; 10.0 with the timing
      corrected and GainSign 0; 1.32 with it corrected and GainSign -1,
      which is what runs now. Marsh 1.33 before and 1.23 now, Paedfusor
      2.90 and 1.56. Schneider is worse: 0.92 before, 4.43 now, two of
      the 16 runs losing the set point for a long stretch (errors of 26
      and 13). Effect-site control from the guess, each drug to its
      typical target and 1.5 times it in turn every 30 minutes, 8 seeds,
      error as a percentage of the target, before and now: fentanyl 132
      and 35, ketamine 13 and 7, Hannivoort's dexmedetomidine 10.5 and
      5.9, Paedfusor 17 and 14, Marsh 12 and 10.5, the rest within one
      or two points either way - except propofol (Eleveld), 12.7 and 32,
      which is why that one starts from the model (7.2).
    - StartFromModel (the default for propofol with the Eleveld model, and
      a choice for the rest) starts the estimator from the patient's own
      model rather than the original's fixed guess. ModelTheta works the
      vector out from the model TM3Comp built from the weight, height, age
      and sex. Sampled every T_Pump with the rate held, the four-state
      model is exactly
         A(q^-1) Ce(t) = (b1 q^-1 + b2 q^-2 + b3 q^-3 + b4 q^-4) u(t)
      with A's four roots at exp(eigenvalue * T_Pump) and b from the pulse
      response c X^(j-1) W e1. That is more than the controller's six
      parameters hold, and its numerator is awkward: one zero near -1 (the
      "sampling zero" of a system two integrations deep) and two just
      inside +1 that almost cancel the two slow poles - the peripheral
      compartments. So each slow zero is cancelled against the pole
      nearest it, which leaves the two fast poles p1, p2 (central
      compartment and effect site) and the sampling zero:
         theta = (p1+p2, -p1.p2, 0, 0, s.b1, -s.b1.z)
      s is 1 for effect-site control; for BIS it is the slope of the
      chord of the BIS curve from rest to Target1, (BIS(Ce) - BIS(0))/Ce
      at the Ce that gives the target, so the vector depends on Target1
      as it stands at Reset. Tried first, and rejected: keeping all four
      poles with b cut to two terms, by matching B and its slope at q = 1
      (pole and zero almost equal, pole placement nearly singular), or by
      dropping only the slowest pair - each did well without noise and
      worse than the original's guess with it.
      It was this start that showed the controller's timing up: with the
      original's timing it drove the pump to its limit and kept it there.
      Starting from the model also sets, in the controller: ScaledPivots
      (b1 is about
      5e-5 mcg/ml per ml/h, below the original's fixed pivot test);
      GainSign, from the sign of s; and InitialCovariance =
      ModelStartCovariance, 0.1 against the original's 1, as the start is
      now worth trusting. Measured with pkpdrlsrun, 16 noise seeds, 4
      hours, mean |error| from 10 minutes on and the highest effect-site
      concentration reached in any run: BIS to 50 (75 kg man of 35),
      1.32 and 7.5 mcg/ml from the original guess, 1.40 and 4.0 from the
      model; effect site to 3 mcg/ml (noise SD 0.03), 0.28 and 30 against
      0.12 and 4.6. The model start works for the other drugs too
      (effect site, as in the note above: 2.7 to 10 % of the target for
      all but midazolam, 36 %, with no overshoot beyond the higher
      target) but is not their default: one fentanyl run in 8 ran away. Without noise BIS control from the model settles
      1.8 high (51.8 for 50): the two-pole model is inside the dead zone,
      so nothing corrects its steady-state gain.
    - Tuning, propofol (Eleveld) under effect-site control from the model
      start (pkpdrlsrun, 75 kg man of 35, noise SD 0.03, 32 seeds): a step
      from 3 to 4.5 mcg/ml at 30 minutes, scored over the next 30 by the
      integral of |error| (IAE, mcg/ml.min) and by the mean change of
      pump rate from one cycle to the next in the last 15 (ml/h); then 4
      hours of 3 and 4.5 in turn every 30 minutes as a check on the long
      run. Lambda, pole, poles placed:
        0.999, 0.7, 1 (the original's)  IAE 4.4, rate change 133, pump
                                        off 61 % of cycles; 4 h error 0.22
        0.995, 0.8, 1                   4.3, 125, 50 %; 0.20
        0.995, 0.6, 3                   2.7, 48, 9 %; 0.16
        0.997, 0.8, 2                   3.5, 35, 5 %; 0.18
      One pole placed leaves the others at the origin and the pump
      switching between nothing and a burst whatever lambda and pole are;
      PoleCount is what quietens it. A lambda of 0.98 gives the best
      single step (IAE 2.3 with 3 poles at 0.6) but is not safe: over 4
      hours runs in the 32 ran away (effect site to 67 mcg/ml), and at
      0.99 some still did with the slower settings. 0.995 and above
      never passed 5.5 mcg/ml. Slower multiple poles (3 at 0.8, 2 at 0.9)
      track badly; 4 or more poles at 0.5 and above is not reliable.
      0.995, 0.6 and 3 (TunedLambda, TunedPole, TunedPoleCount) are what
      the GUI sets when pole placement is chosen for this case, and for
      this case only. They are not
      for BIS control: there, over 16 seeds of 4 hours to a BIS of 50,
      they gave a mean error of 3.8 against the original settings' 1.4,
      two runs losing the set point. BIS and every other drug and model
      keep the original's 0.999, 0.7 and 1.
    - The predictive law (TRLSController.Law = clPredictive; what it is,
      and that it is not a checked reproduction of Lelic and Zarrop's
      GPP, is in uRLSControl.pas) against pole placement, on the tests of
      the tuning note. Its settings came from a sweep of horizon 6 to 60,
      control horizon 1 to 3, weight 0.001 to 0.3, pole 0.5 to 0.9 and 1
      to 3 poles: horizon 12, control horizon 1, weight 0.03 (the
      controller's defaults), pole 0.7, 3 poles, lambda 0.999. Propofol
      (Eleveld), model start, pole placement first (tuned for the effect
      site, original settings for BIS) and predictive second:
        step 3 to 4.5 mcg/ml, 32 seeds   IAE 2.7 and 2.5; overshoot 0.17
                                         and 0.07; time to 90 % 1.7 and
                                         2.5 min; rate change per cycle
                                         48 and 12 ml/h; pump off 9 %
                                         and 1 % of cycles
        4 hours of 3 and 4.5 in turn     mean error 0.156 and 0.141
        BIS to 50, 16 seeds, 4 hours     mean error 1.40 and 0.65
      Horizon 30, control horizon 2, weight 0.001 is quicker (IAE 1.9,
      90 % in 1.6 min, rate change 26; BIS 0.88); horizon 60, control
      horizon 3, weight 0.001, 2 poles at 0.9 is the smoothest (rate
      change 6, IAE 2.6) but less sure under BIS (1.06, effect site to
      12.5 in one run). Effect-site control of the other drugs, 8 seeds,
      error as a percentage of the target, from the original guess: the
      predictive law is better or within a point for all but etomidate
      (8.2 against 5.0) - fentanyl 12.6 against 35, Eleveld 7.1 against
      32 - and from the model better again (2.7 to 8.6 %, midazolam 27).
      BIS control from the original GUESS is worse with it: Marsh 1.74
      against 1.23, Paedfusor 4.76 against 1.56, Schneider 6.3 against
      4.4, with runaways (effect site to 92 mcg/ml). From the MODEL it
      is better for all four propofol models: Marsh 0.81 against 1.50,
      Schneider 0.85 against 8.7, Paedfusor 1.03 against 1.97. So the
      predictive law wants the model start for BIS. Without noise it
      holds the set point exactly (3.000 mcg/ml), where pole placement
      settles a little off. The predictive law is the default for
      propofol (Eleveld), BIS and effect site alike; pole placement for
      every other drug and model.
    - The predictive law with the estimator free to move failed now and
      then, which the first comparison (one patient, 32 seeds) did not
      show. Over 9 patients (75 kg with and without opioids, 120 and 200
      kg, an obese woman with opioids, 80 years with and without, 8
      years, a neonate), BIS and effect site, 16 seeds of 4 hours each,
      9 runs in 288 failed with the covariance of 0.1 that suits pole
      placement: the pump held at its limit from the start (effect site
      to 30-57 mcg/ml) or never started. A noisy first few samples, taken
      at nearly no concentration, are enough to throw the estimate.
      Smaller covariances failed less (3 at 0.01, 5 at 0.001, 3 at
      0.0001) and 1e-6 not at all - none in 576 runs (32 seeds), and
      none either with the start's gain made wrong by 0.33, 0.5, 2 and 3
      times (PriorGainFactor), where the BIS error went 1.41, 1.28,
      0.99 (right gain), 0.69, 0.55 and the effect-site error stayed at
      0.16-0.17 mcg/ml. So with the predictive law the start is trusted
      (PredictiveStartCovariance = 1e-6): at that size the two gain
      parameters can still move by about their own size and the four of
      A hardly at all, and the law's integral action covers the rest.
      Pole placement keeps 0.1: it has no integral action and needs the
      estimator to move.
    - SteadyRate was wrong until 2026-12-28 (it ignored its argument), so
      the pump limits the GUI derived from it were too, by the ratio of
      the infusate's concentration to the target's: about 3 times too
      high for propofol, more for the opioids. The limit is now
      DefaultMaxRate, 8 times the steady rate of the deepest target
      rounded up to 1, 2 or 5 x 10^n, for BIS as for the effect site
      (500 ml/h for the 75 kg adult, either way), replacing the
      original's fixed 1200 ml/h, which let the induction of an obese
      patient overshoot under BIS control (effect site to 10-16 mcg/ml
      in 3 of 16 runs at 120 kg). The figures for the other drugs
      earlier in this header were measured with the old limits.
    - Common-factor cancellation in the pole placement law
      (TRLSController.CancelTolerance) was added in the expectation that
      near-singular designs were behind the Schneider BIS runs that lose
      the set point. They are not. BIS to 50, 32 seeds of 4 hours, mean
      error with tolerance 0 (off), 0.03 and 0.1: Schneider from the
      guess 2.56, 2.58, 2.41; Schneider from the model 6.50, 6.45, 6.08;
      Marsh 1.67, 1.69, 1.69; Paedfusor 1.22, 1.19, 1.23; Eleveld (pole
      placement) from the model 1.16 throughout, from the guess 1.12,
      1.09, 1.08. A pair is cancelled in well under a tenth of the
      designs at these tolerances, and for BIS it changes nothing that
      matters. Effect-site control from the guess (8 seeds, error as a
      percentage of the target, tolerance 0 and 0.1) is a little better
      or the same with it: Paedfusor 10.5 and 8.9, thiopentone 9.0 and
      7.8, alfentanil 7.7 and 7.0, fentanyl 9.8 and 9.3, Eleveld 8.1 and
      7.6, ketamine 4.2 and 3.7, the rest unchanged.
      What goes wrong with Schneider from the model is different: in the
      worst run the pump gave 53 mg and then stayed off for over two
      hours with the BIS at 93 - the estimate, not the design, at fault -
      and the rest sit 2 to 5 BIS units off for want of integral action.
      The predictive law has neither trouble (0.85). The tolerance is
      left at 0.
    - MeasurementDelay lags the measurement (the BIS monitor's delay,
      which the original and this port had left out; ModelBISDelay is
      the Eleveld model's 15 + exp(0.0517 age) s: 16 s at birth, 21 at
      35, 37 at 60, 52 at 70, 78 at 80) and the controller's ExtraDelay
      allows for it. BIS to 50, 16 seeds of 4 hours, mean error; "auto"
      is ExtraDelay = the delay rounded to pump cycles:
                       no     pole placement     predictive, estimator
                     delay    (model start)      as it is      frozen
                             n = 0    auto     n = 0   auto   n = 0  auto
        neonate       1.24    0.80    0.99     1.22    1.70   1.19   1.65
        8 years       1.03    3.76    1.24     1.48    4.56   0.90   1.12
        35 years      0.85    1.56    1.38     1.74    4.75   0.86   0.99
        120 kg, 35    0.86    0.91    1.70     2.14    4.12   0.79   0.86
        50 years      0.83    1.91    1.19     2.02    1.94   0.95   1.18
        60 years      0.84    2.41    1.39     2.06    2.47   1.09   1.38
        70 years      0.84    3.59    1.59     3.40    2.89   1.56   1.55
        80 years      1.01   10.91    3.33     6.18    3.79   3.08   2.12
      ("no delay" is the predictive law. "Frozen" is StartCovariance = 0,
      --p0=0.) For pole placement the adjustment is what the textbook
      says it is once the delay is three cycles or more - at 80 the
      error falls from 10.9 to 3.3 - and uncertain below that, where the
      delay is not a whole number of cycles. For the predictive law the
      delay does its damage through the estimator: with the estimator as
      it is the error doubles or worse, and allowing for the delay makes
      it worse still up to 35 years; with the estimator frozen at the
      patient's model the delay costs little up to 60 years (allowing
      for it then lowers the overshoot but not the error) and is worth
      allowing for at 80. Before PlausibleFactor was added the predictive
      law with n = 2, 5 or 6 ran away in some runs (effect site to 34
      mcg/ml): the two gain parameters had drifted to equal and opposite
      values, which passes the test of the gain's sign and reverses the
      first response. PlausibleFactor (5 then; now 10) stops
      that; it does not make the drifting estimate a good one.
      Neither the monitor delay nor ExtraDelay is on by default, and the
      estimator's covariance is as before.
    - SetVariability makes the simulated patient an individual: the
      Eleveld model's log-normal random effects on V1, V2, V3, CL, Q2,
      Q3, ke0 and Ce50 (EleveldEtaSD; the last two NOT CHECKED against
      the paper), while the controller starts from the typical patient
      of the same weight, age, height and sex. This is the test the
      typical patient cannot give: there the patient IS the starting
      model, and an estimator that learns nothing looks best.
      BIS to 50, 4 hours, 200 individuals (35 y, 75 kg), predictive law;
      error from 10 minutes, median / 90th centile / runs over 5:
                                     no monitor delay    21 s monitor delay
        estimator frozen (--p0=0)    1.02  3.40    8     1.18  4.40   15
        original estimator           1.01  2.17    2     1.84  3.52    4
        FilteredEstimator            0.48  0.95    0     0.68  1.41    0
      and the pump's mean change of rate per cycle falls from 73 to 32
      ml/h. So adaptation is needed (frozen fails 4 to 8 % of patients),
      and the original estimator was the weak part. 100 individuals each
      of a neonate, 8 years, 120 kg and 35 years with opioids: no run
      over 5 with FilteredEstimator, delay or not, medians 0.46 to 1.06.
      The typical 35-year-old: 0.45 (0.85 with the original estimator),
      0.63 with the monitor delay (1.68). Effect-site control, 100
      individuals: median error 0.152 against 0.161.
      PlausibleFactor had to go from 5 to 10: an individual can be more
      than 5 times the typical patient (ke0 especially), and at 5 the
      controller refused the right model for two patients in 48.
      What is not solved is the long monitor delay of old age (52 s at
      70, 78 s at 80; 100 individuals, FilteredEstimator, median / runs
      over 5): 70 years 2.55 / 7 with ExtraDelay 0, 1.78 / 6 with it set
      to the delay, 1.00 / 3 with that and Horizon 24; 80 years 4.94 /
      49, 1.71 / 2 and 1.06 / 2.
      FilteredEstimator is far worse outside that arrangement: with pole
      placement from the model every one of 100 runs was over 5 (median
      35), and with the predictive law from the original guess 14 were.
      So Estimator = esAuto uses it only for propofol with the Eleveld
      model, the predictive law and the model start - the default there.
    - Old age and the long monitor delay (52 s at 70, 78 s at 80), which
      the note above left unsolved, turned out not to be the estimator's
      trouble. With OracleStart (the estimator started from, and frozen
      at, each individual's own model - knowledge no controller has) 11
      of 100 individuals at 80 still had an error over 5: the law was
      asking for too much. Pole 0.7 is a time constant of 28 s, wanted
      of a loop with 100 s of dead time in it, and the pump, which
      cannot take drug back, answered with bursts at its limit. A slower
      pole and a longer horizon (PredictiveBISPole 0.85,
      PredictiveBISHorizon 36, now set for BIS; effect-site control keeps
      0.7 and 12, being worse with them - median error 0.197 against
      0.152 - for following its steps more slowly) and ExtraDelay set to
      the monitor's delay. BIS to 50, 4 hours, 100 individuals, error
      from 15 minutes, median / 90th centile / worst / runs over 5:
                         pole 0.7, horizon 12,     pole 0.85, horizon 36,
                         ExtraDelay 0              ExtraDelay = the delay
        35 y, no delay   0.48  0.91   3.4  0       0.33  0.42  1.7  0
        35 y, 21 s       0.65  1.22   3.9  0       0.35  0.45  2.0  0
        60 y, 37 s       1.21  2.23   5.1  1       0.36  0.50  2.5  0
        70 y, 52 s       2.48  4.64   8.8  7       0.36  0.58  2.9  0
        80 y, 78 s       4.81 11.84  42.5 49       0.39  0.61  1.7  0
        90 y, 120 s        -                       0.43  0.67  2.2  0
      (neonate, 8 years, 120 kg and with opioids: 0.33 to 0.39, nothing
      over 2.4, delay or not), and the pump's mean change of rate per
      cycle falls from 30 to 60 ml/h to under 10. With the new pole and
      horizon but ExtraDelay left at 0 the figures at 80 are 0.56, 1.82
      and 3.2, so most of it is the tuning and the rest the delay term.
      The price is a slower induction: BIS reaches 60 in a median of 4.5
      minutes against 3.
      What remains is the induction of a sensitive individual behind a
      long delay: at 70 and 80 with the delay 14 of 100 pass below a BIS
      of 35 in the first 15 minutes (lowest 11) and at 90 19 do, against
      1 to 3 with no delay. The controller with each individual's own
      model does not (0 of 100), so it is what is not yet known about the
      patient when the first dose is given, not the law. Holding the
      estimate still for the first 5 or 10 minutes did not help.
    - The induction overshoot just described is reduced by two things.
      CautiousGain: the predictive law's starting model is given twice
      the typical patient's response to the drug (CautiousStartGain), so
      the first dose is one a sensitive patient can take, and the
      estimator brings the figure back as the BIS answers. And NiceCeil,
      which rounded the pump limit up to 1, 2 or 5, now has finer steps:
      8 times the steady rate is just over 200 ml/h at 70 years, which
      made the limit 500 there against 200 at 75 (now 250; 300 at 35,
      was 500 - this changes the default limit for every drug).
      200 individuals, with the monitor delay at 70 and 80; how many
      pass below a BIS of 35 in the first 20 minutes, the lowest, and
      minutes to a BIS of 60 (median / 90th centile / slowest):
                        before                    after
        35 y, no delay   3  28   4.5  6.5  25.5    0  36   6    9    41.5
        70 y, 52 s      25  15   4.5  6.5  20      3  31   6    8.5  37.5
        80 y, 78 s      22  11   5.5  9    44      2  28   6.5  9.5  45
      The error after induction is unchanged (medians 0.33 to 0.42). The
      price is about a minute and a half on the median induction, and the
      most resistant individual in 200 takes much longer at 35 and 70,
      which is the lower pump limit (26 and 20.5 min with the limit put
      back to 500, when 3 and 17 pass below 35).
      Tried and not kept: a set point ramped down over 3 to 12 minutes
      (InductionRampMinutes, --ramp=; it works, but slows everybody by
      the length of the ramp - 5 minutes gives 1 below 35 at 80 for a
      median 7.5 minutes to 60); a lower pump limit alone (the resistant
      then never get there); a looser estimator at the start (more
      overshoot, not less).
      The b's starting covariance is now scaled by the square of the
      model's b (CovarianceBScale, ReferenceB): with one figure for all,
      a neonate's b, far larger per ml/h, could hardly move, and the
      doubled starting gain was not unlearnt (median error 0.65, back to
      0.39 with the scaling).
    - Induction by the controller alone, as above, takes five or six
      minutes to a BIS of 60, which is too slow to be of practical use.
      InductionSeconds has the pump give an induction dose first, at a
      steady rate over 45 (fast), 60 (medium) or 90 s (slow), and the
      controller takes over from there. The dose is the bolus that takes
      the typical patient's effect site just to the target
      (calc_eff_init_bolus: 137.5 mg at 35 years and 75 kg, 91 mg at 80,
      11.7 mg for the neonate), held to InductionMaxRate (1200 ml/h); the
      rest of it is not given once the measurement is a quarter of the
      way to the target (InductionStopFraction), and under BIS control
      the pump is off while the BIS reads more than 10 below its target
      (DeepLockout). Medium is the default for propofol with the Eleveld
      model. The times are the dose's, not the patient's: the BIS cannot
      follow in 45 s, the effect site lagging the plasma by minutes
      (ke0 0.14 /min) - a typical patient given three times the dose at
      the pump's limit still takes about 70 s to a BIS of 60.
      100 individuals; seconds to a BIS of 60 (median, 90th centile), how
      many pass below a BIS of 35 and of 25 in the first 20 minutes:
                          controller    fast         medium       slow
        35 y, no delay    342 522 0 0   108 402 32 19  132 408 26 11  192 432 14 5
        neonate           432 618 0 0   120 378 29 12  132 390 21 5   168 432 8 0
        8 years           330 540 0 0   120 390 31 17  120 402 25 8   180 420 13 4
        120 kg            342 540 0 0   120 390 24 12  120 390 24 10  180 408 14 6
        70 y, 52 s delay  330 498 3 0   120 390 34 19  120 402 33 19  138 420 34 19
        80 y, 78 s delay  378 552 2 0   132 450 33 19  132 438 32 19  150 438 34 18
      The overshoot is the price of a dose chosen before anything is
      known of the patient: a third of individuals pass below 35, and
      those that go deepest are the ones whose effect site is fast and
      sensitive (ke0 three times typical or more) - which rests on the
      two spreads in EleveldEtaSD that are NOT CHECKED. Slow, with the
      early stop, halves it where the monitor is quick enough to see the
      response before the dose is all in, and does nothing behind the
      long delay of old age. Half the dose gives 14 below 35 and a median
      of 4 minutes. Control after induction is unchanged (median error
      0.33 to 0.41), and so is effect-site control (0.152).
      Found on the way: the predictive law never saw the first rate of a
      run as a move (its filtered history started after it), so the end
      of an induction dose looked like a fall from a steady rate and the
      pump ran at its limit for minutes afterwards. Corrected in
      TRLSController.PredFilterUpdate.
    - The Eleveld model's "with opioids" covariate is TM3Comp's Opiates
      argument, passed on by Create here.
    - The set point is Target1 for the first SwitchMinutes, Target2 for the
      next, and so on (SwitchMinutes = 0 holds Target1). The original's
      75 - 25*sgn(sin(t/5000)) is Target1 = 50, Target2 = 100 and
      SwitchMinutes = 5000*pi/60 = 261.8, the defaults for BIS.
    - The measurement noise is NoiseSD times a standard normal sample,
      a new one every 30 s as in the original (it indexed its table of
      10000 by t/30, and ran off the end after 83 hours; here the index
      wraps). The table is a newVM vector filled from Math.RandG, seeded
      from the clock or, with a Seed given, repeatably.

*******************************************************************************}

{$mode delphi}{$H+}

interface

uses
  SysUtils, Math, newVM, uBodyStats, uModel3Comp, uRLSControl;

const
  // the estimator's covariance at Reset when it starts from the model
  ModelStartCovariance = 0.1;
  // and when the predictive law is in force (the note in the header)
  PredictiveStartCovariance = 1e-6;
  // and how far, either way, an estimate's response may be from the
  // model's before the predictive law will not use it
  PlausibleGainFactor = 10;
  // pole placement tuned for propofol (Eleveld) under effect-site control
  TunedLambda = 0.995;
  TunedPole = 0.6;
  TunedPoleCount = 3;
  // the predictive law's pole settings (lambda stays 0.999)
  PredictivePole = 0.7;
  PredictivePoleCount = 3;
  // and for BIS, where a slower pole and a longer horizon are better
  // (the note on old age in the header)
  PredictiveBISPole = 0.85;
  PredictiveBISHorizon = 36;
  // and its starting model is given this many times the typical
  // patient's response to the drug, so that the first dose is one a
  // sensitive patient can take; the estimator brings it back
  CautiousStartGain = 2;
  // the induction dose's delivery times, seconds
  InductionFast = 45;
  InductionMedium = 60;
  InductionSlow = 90;
  DefaultInductionStop = 0.25;
  DefaultDeepLockout = 10;
  // b1 of the typical 35-year-old, 75 kg, 1.75 m man's model, BIS control
  ReferenceB = 0.000761;
  // DefaultMaxRate: the pump's limit as a multiple of the steady rate
  MaxRateMultiple = 8;
  // Standard deviations of the Eleveld model's log-normal random effects
  // on V1, V2, V3, CL, Q2, Q3 (as tabulated by Wahlquist et al, Lund,
  // 2024, from Eleveld et al, Br J Anaesth 2018;120:942) and on ke0 and
  // Ce50 (square roots of 0.702 and 0.242 - NOT CHECKED against the
  // paper, which could not be fetched; from memory of its table).
  EleveldEtaSD: array[0..7] of Double =
    (0.781, 0.752, 0.773, 0.515, 0.588, 0.457, 0.838, 0.492);
  HistoryCount = 64;       // pump cycles of the controlled variable kept
  NoiseCount = 10000;
  NoiseHoldSeconds = 30;

type
  TControlledVar = (cvBIS, cvEffectSite);
  TModelSet = set of TModels;

  { TPKPDSim }

  TEstimatorChoice = (esAuto, esOriginal, esFiltered);

  TPKPDSim = class
  private
    FModel: TM3Comp;
    FCtrl: TRLSController;
    FNoise: TVMobj;          // 1 x NoiseCount standard normal samples
    FY: TVMobj;              // 4 x 1 state: C1, A2/V1, A3/V1, Ce
    FTime: Double;           // s
    FInfusion: Double;       // ml/h, running now
    FVolume: Double;         // ml given
    FMeasured, FSetPoint: Double;
    FVariable: TControlledVar;
    FRestValue: Double;
    FInductionLeft: Double;   // ml of the induction dose still to give
    FInductionGiven: Double;  // ml of it given
    FPatient: TM3Comp;   // the simulated patient; FModel is the typical one
    FPatientFactors: array[0..7] of Double;
    FDrug: TDrugs; FModelKind: TModels; FWeight, FHeight, FAge: Double;
    FSex: TSex; FOpiates: Boolean;
    FHistory: array[0..HistoryCount - 1] of Double;   // true values, newest first
    procedure FillNoise(Seed: Integer);
    function CeForBIS(Target: Double): Double;
  public
    Target1, Target2: Double;    // set points, in the controlled variable's units
    SwitchMinutes: Double;       // 0 = Target1 throughout
    NoiseSD: Double;
    MaxRate: Double;             // ml/h
    // True: Reset starts the estimator at the patient model's own ARX
    // parameters (ModelTheta) rather than the original's fixed guess. The
    // default is True for propofol with the Eleveld model, False otherwise.
    StartFromModel: Boolean;
    // For testing a model that is wrong for the patient: the gain (theta 5
    // and 6) of the model-derived start is multiplied by this (1).
    PriorGainFactor: Double;
    // The predictive law's starting model is given this many times the
    // response of the patient's model (CautiousStartGain for propofol
    // with the Eleveld model under BIS control, 1 otherwise): a first
    // dose a sensitive patient can take. See the header.
    CautiousGain: Double;
    BCovarianceFactor: Double;   // multiplies the b's starting covariance (1)
    // Seconds by which the measurement lags the patient (a BIS monitor's
    // processing delay; ModelBISDelay is the Eleveld model's figure for
    // the patient's age). 0, the default, is the original's none. The
    // lagged value is interpolated between pump cycles.
    MeasurementDelay: Double;
    // The estimator's covariance at Reset; negative (the default) leaves
    // the choice to Reset (1, ModelStartCovariance or
    // PredictiveStartCovariance).
    StartCovariance: Double;
    // What the estimator fits (TRLSController.FilteredEstimator). esAuto,
    // the default: the filtered increments for propofol with the Eleveld
    // model when the law is predictive and the start is the patient's
    // model - the one arrangement it has been shown to be better in (it
    // is far worse with pole placement or from the original guess) - and
    // the original's signals otherwise.
    Estimator: TEstimatorChoice;
    // For measuring only: True starts the estimator from the simulated
    // individual's own model, which no controller could know - the mark
    // an estimator is to be judged against.
    OracleStart: Boolean;
    // Minutes over which the set point is brought from the resting value
    // to Target1 at the start of a run (0: at once).
    InductionRampMinutes: Double;
    // An induction dose given by the pump at a steady rate over
    // InductionSeconds from the start of a run, whatever the controller
    // asks for meanwhile and whatever MaxRate is (0 seconds, the
    // default: none; the controller inducts). InductionDose is the dose,
    // in the drug's units of mass (mg for propofol); 0 has it worked out
    // as InductionDoseFactor times the bolus that takes the typical
    // patient's effect site just to the target (TM3Comp's
    // calc_eff_init_bolus). The rate is held to InductionMaxRate ml/h,
    // the dose then taking longer.
    InductionSeconds: Double;
    InductionDose: Double;
    InductionDoseFactor: Double;
    InductionMaxRate: Double;
    // the estimator is held still for the dose and this long after it
    InductionHoldMinutes: Double;
    InductionStopFraction: Double;
    DeepLockout: Double;   // BIS units; 0: none
    PlausibleOverride: Double;   // likewise for the controller's PlausibleFactor
    // Seed = 0 seeds the noise from the clock; any other value repeats.
    constructor Create(Drug: TDrugs; Model: TModels; Weight: Double;
      Height: Double; Age: Double; Sex: TSex; Variable: TControlledVar;
      Seed: Integer = 0; Opiates: Boolean = False);
    destructor Destroy; override;
    procedure Reset;
    procedure Step;
    function TrueValue: Double;      // the controlled variable without noise
    // ml/h that holds an effect-site concentration at steady state
    function SteadyRate(Concentration: Double): Double;
    function DefaultMaxRate: Double;
    // Makes the simulated patient an individual: the Eleveld model's
    // random effects, drawn with Seed and scaled by PKScale and PDScale
    // (1 = the published spread, 0 = the typical patient, the default).
    // The controller's model-derived start and the pump limit stay those
    // of the typical patient. Follow with Reset.
    procedure SetVariability(PKScale, PDScale: Double; Seed: Integer);
    function PatientFactor(i: Integer): Double;   // V1 V2 V3 CL Q2 Q3 ke0 Ce50
    function InductionDoseInUse: Double;
    function InductionGiven: Double;   // mass of the induction dose given so far
    function InductionCycleRate: Double;
    function ModelBISDelay: Double;   // s, 15 + exp(0.0517 age) for Eleveld
    // The controller's six parameters worked out from the patient model:
    // see the note in the header.
    procedure ModelTheta(out Theta: array of Double);
    function Cp: Double;             // plasma concentration
    function Ce: Double;             // effect-site concentration
    function BIS: Double;            // propofol only
    function TotalDose: Double;      // mass given, in the infusate's units
    function DoseUnits: string;      // 'mg' or 'mcg'
    function ConcUnits: string;      // the compartments' units
    function VariableName: string;
    property Model: TM3Comp read FModel;
    property Controller: TRLSController read FCtrl;
    property Variable: TControlledVar read FVariable;
    property Time: Double read FTime;
    property Infusion: Double read FInfusion;
    property VolumeGiven: Double read FVolume;
    property Measured: Double read FMeasured;
    property SetPoint: Double read FSetPoint;
  end;

function NiceCeil(x: Double): Double;

// The models TM3Comp.Create accepts for a drug (it raises for any other).
function ValidModelsFor(Drug: TDrugs): TModelSet;

implementation

const
  // the original's starting vector (TRLSController.Create sets the same)
  OriginalTheta: array[0..NumParams - 1] of Double =
    (0.4, 0.08, -0.45, 0.33, -0.001, 0);

function ValidModelsFor(Drug: TDrugs): TModelSet;
begin
  case Drug of
    Propofol:        result := [Marsh, Schneider, Paedfusor, Eleveld];
    Fentanyl:        result := [Schafer];
    Alfentanil:      result := [Scott];
    Remifentanil:    result := [Minto];
    Thiopentone:     result := [Maitre];
    Midazolam:       result := [Geller];
    Dexmedetomidine: result := [Dyck, Hannivoort];
    Ketamine:        result := [Domino];
    Etomidate:       result := [Arden];
  else
    result := [];
  end;
end;

{ TPKPDSim }

constructor TPKPDSim.Create(Drug: TDrugs; Model: TModels; Weight: Double;
  Height: Double; Age: Double; Sex: TSex; Variable: TControlledVar;
  Seed: Integer = 0; Opiates: Boolean = False);
var
  i: Integer;
begin
  inherited Create;
  if (Variable = cvBIS) and (Drug <> Propofol) then
    raise Exception.Create('BIS is only modelled for propofol');
  // whole years for the models that count in them, the fraction for Eleveld
  FModel := TM3Comp.Create(Drug, Model, Weight, Height,
    EnsureRange(Trunc(Age), Low(TAge), High(TAge)), Sex, Max(0, Age), Opiates);
  FPatient := TM3Comp.Create(Drug, Model, Weight, Height,
    EnsureRange(Trunc(Age), Low(TAge), High(TAge)), Sex, Max(0, Age), Opiates);
  FDrug := Drug; FModelKind := Model; FWeight := Weight; FHeight := Height;
  FAge := Age; FSex := Sex; FOpiates := Opiates;
  for i := 0 to 7 do FPatientFactors[i] := 1;
  FCtrl := TRLSController.Create;
  FVariable := Variable;
  MaxRate := 1200;   // the original's; see DefaultMaxRate
  StartFromModel := (Drug = Propofol) and (Model = Eleveld);
  PriorGainFactor := 1;
  CautiousGain := 1;
  BCovarianceFactor := 1;
  MeasurementDelay := 0;
  StartCovariance := -1;
  PlausibleOverride := -1;
  Estimator := esAuto;
  OracleStart := False;
  InductionRampMinutes := 0;
  InductionSeconds := 0;
  InductionDose := 0;
  InductionDoseFactor := 1;
  InductionMaxRate := 1200;
  InductionHoldMinutes := 0;
  InductionStopFraction := DefaultInductionStop;
  DeepLockout := 0;
  if Variable = cvBIS then DeepLockout := DefaultDeepLockout;
  // an induction dose by default where it has been measured
  if (Drug = Propofol) and (Model = Eleveld) then InductionSeconds := InductionMedium;
  if Variable = cvBIS then begin
    Target1 := 50; Target2 := 100;
    SwitchMinutes := 5000 * Pi / 60;
    NoiseSD := 1;
  end else begin
    Target1 := 0; Target2 := 0;
    SwitchMinutes := 0;
    NoiseSD := 0;
  end;
  if (Drug = Propofol) and (Model = Eleveld) then begin
    // the predictive law and its settings (the note in the header);
    // everything else keeps the original's law and settings
    FCtrl.Law := clPredictive;
    FCtrl.Pole := PredictivePole;
    FCtrl.PoleCount := PredictivePoleCount;
    if Variable = cvBIS then begin
      FCtrl.Pole := PredictiveBISPole;
      FCtrl.Horizon := PredictiveBISHorizon;
      CautiousGain := CautiousStartGain;
    end;
  end;
  FillNoise(Seed);
  Reset;
end;

destructor TPKPDSim.Destroy;
begin
  FCtrl.Free;
  FPatient.Free;
  FModel.Free;
  inherited Destroy;
end;

procedure TPKPDSim.FillNoise(Seed: Integer);
var
  i: Integer;
begin
  if Seed = 0 then Randomize else RandSeed := Seed;
  FNoise := TVMobj.Create(1, NoiseCount);
  for i := 0 to NoiseCount - 1 do FNoise[0, i] := RandG(0, 1);
end;

procedure TPKPDSim.Reset;
var
  Gain: Double;
  Theta: array[0..NumParams - 1] of Double;
  i: Integer;
  Tmp: TM3Comp;
begin
  FY := TVMobj.Create(4, 1);
  FTime := 0;
  FInfusion := 0;
  FVolume := 0;
  FMeasured := TrueValue;
  FRestValue := FMeasured;
  for i := 0 to HistoryCount - 1 do FHistory[i] := FMeasured;
  FSetPoint := Target1;
  for i := 0 to NumParams - 1 do FCtrl.InitialTheta[i] := OriginalTheta[i];
  FCtrl.ScaledPivots := False;
  FCtrl.AlignedTiming := True;
  FCtrl.PlausibleFactor := 0;
  FCtrl.InitialCovariance := 1;
  FCtrl.CovarianceBScale := BCovarianceFactor;
  // more drug: more concentration, less BIS
  if FVariable = cvEffectSite then FCtrl.GainSign := 1 else FCtrl.GainSign := -1;
  if StartFromModel then begin
    if OracleStart then begin
      Tmp := FModel; FModel := FPatient;
      try ModelTheta(Theta); finally FModel := Tmp; end;
    end else
      ModelTheta(Theta);
    for i := 0 to NumParams - 1 do FCtrl.InitialTheta[i] := Theta[i];
    FCtrl.ScaledPivots := True;
    FCtrl.PlausibleFactor := PlausibleGainFactor;
    if FCtrl.Law = clPredictive then FCtrl.InitialCovariance := PredictiveStartCovariance
    else FCtrl.InitialCovariance := ModelStartCovariance;
    // the b's are in BIS (or concentration) per ml/h, far larger for a
    // neonate than an adult: their covariance is kept in proportion (1
    // for the typical 35-year-old of 75 kg under BIS control)
    FCtrl.CovarianceBScale := BCovarianceFactor;
    if (FVariable = cvBIS) and (FCtrl.Law = clPredictive) then
      FCtrl.CovarianceBScale := BCovarianceFactor * Sqr(Theta[Na] / ReferenceB);
    Gain := PriorGainFactor;
    if FCtrl.Law = clPredictive then Gain := Gain * CautiousGain;
    FCtrl.InitialTheta[Na] := FCtrl.InitialTheta[Na] * Gain;
    FCtrl.InitialTheta[Na + 1] := FCtrl.InitialTheta[Na + 1] * Gain;
    if Theta[Na] < 0 then FCtrl.GainSign := -1 else FCtrl.GainSign := 1;
  end
  else if FVariable = cvEffectSite then
    with FModel.fModelParams do begin
      // concentration held by 1 ml/h at steady state, as the first guess
      // at the plant gain B(1)/A(1); A(1) is 0.64 for the initial theta
      Gain := Concentration / 60 / (k10 * V1);
      FCtrl.InitialTheta[Na] := 0.64 * Gain;
    end;
  case Estimator of
    esOriginal: FCtrl.FilteredEstimator := False;
    esFiltered: FCtrl.FilteredEstimator := True;
  else
    FCtrl.FilteredEstimator := (FDrug = Propofol) and (FModelKind = Eleveld) and
      StartFromModel and (FCtrl.Law = clPredictive);
  end;
  if StartCovariance >= 0 then FCtrl.InitialCovariance := StartCovariance;
  if PlausibleOverride >= 0 then FCtrl.PlausibleFactor := PlausibleOverride;
  FCtrl.HoldSamples := 0;
  if InductionSeconds > 0 then
    FCtrl.HoldSamples := Round((InductionSeconds + InductionHoldMinutes * 60) / T_Pump);
  FCtrl.Reset;
  FInductionLeft := 0;
  FInductionGiven := 0;
  if InductionSeconds > 0 then begin
    FInductionLeft := InductionDoseInUse / FModel.fModelParams.Concentration;
    FInfusion := InductionCycleRate;
  end;
end;

// The effect-site concentration at which the model's BIS is Target, by
// bisection (the BIS falls as the concentration rises). A target at or
// above the resting BIS, or one no concentration reaches, gives Ce50.
function TPKPDSim.CeForBIS(Target: Double): Double;
var
  Lo, Hi, Mid: Double;
  i: Integer;
begin
  Lo := 0;
  Hi := 100 * FModel.pCe50;
  if (Target >= FModel.BIS(Lo)) or (Target <= FModel.BIS(Hi)) then begin
    result := FModel.pCe50;
    Exit;
  end;
  for i := 1 to 60 do begin
    Mid := 0.5 * (Lo + Hi);
    if FModel.BIS(Mid) > Target then Lo := Mid else Hi := Mid;
  end;
  result := 0.5 * (Lo + Hi);
end;

procedure TPKPDSim.ModelTheta(out Theta: array of Double);
var
  Phi, V: TVMobj;
  pole: array[0..3] of Double;
  Dropped: array[0..3] of Boolean;
  Zero: array[0..2] of Double;   // B's zeros, smallest first
  a: array[0..4] of Double;      // A(q^-1) = prod(1 - p_i q^-1)
  h, b: array[1..4] of Double;   // pulse response and numerator
  x, f, df, dx, c1, c0, Disc, Scale, CeT, p1, p2: Double;
  i, j, k, Nearest: Integer;
begin
  assert(Length(Theta) >= NumParams, 'TPKPDSim.ModelTheta : Theta too short');
  // no "with" here: the record has a field called I
  Phi := FModel.fModelParams.X;
  // W's first column, for one ml/h: (ml/h)/60 * Concentration / V1 is
  // the rise of C1 per minute
  V := SubMatrix(FModel.fModelParams.W, 0, 0, 4, 1) *
    (FModel.fModelParams.Concentration / 60 / FModel.fModelParams.V1);
  for i := 0 to 3 do
    pole[i] := Exp(FModel.fModelParams.Eigenvals[i, 0] * (T_Pump / 60));
  a[0] := 1;
  for i := 1 to 4 do a[i] := 0;
  for i := 0 to 3 do
    for j := i + 1 downto 1 do a[j] := a[j] - pole[i] * a[j - 1];
  // h[j] = c Phi^(j-1) Gamma with c picking out the effect site
  for j := 1 to 4 do begin
    h[j] := V[3, 0];
    V := MatMult(Phi, V);
  end;
  // B = A.H, which ends at q^-4
  for j := 1 to 4 do begin
    b[j] := 0;
    for i := 0 to j - 1 do b[j] := b[j] + a[i] * h[j - i];
  end;

  // B's zeros: the roots in z of b1 z^3 + b2 z^2 + b3 z + b4. All three
  // are real; Newton from z = 1, to the right of them all, comes down on
  // the largest, and the other two are the roots of what is left.
  x := 1;
  for i := 1 to 100 do begin
    f := ((b[1] * x + b[2]) * x + b[3]) * x + b[4];
    df := (3 * b[1] * x + 2 * b[2]) * x + b[3];
    if df = 0 then Break;
    dx := f / df;
    x := x - dx;
    if Abs(dx) < 1e-15 then Break;
  end;
  Zero[2] := x;
  c1 := b[2] + b[1] * x;
  c0 := b[3] + c1 * x;
  Disc := Sqrt(Max(0, c1 * c1 - 4 * b[1] * c0));
  Zero[0] := Min((-c1 - Disc) / (2 * b[1]), (-c1 + Disc) / (2 * b[1]));
  Zero[1] := Max((-c1 - Disc) / (2 * b[1]), (-c1 + Disc) / (2 * b[1]));

  // each of the two slow zeros takes the pole nearest it out of the model
  for i := 0 to 3 do Dropped[i] := False;
  for k := 2 downto 1 do begin
    Nearest := -1;
    for i := 0 to 3 do
      if not Dropped[i] and
         ((Nearest < 0) or (Abs(pole[i] - Zero[k]) < Abs(pole[Nearest] - Zero[k]))) then
        Nearest := i;
    Dropped[Nearest] := True;
  end;
  p1 := 0; p2 := 0; j := 0;
  for i := 0 to 3 do
    if not Dropped[i] then begin
      if j = 0 then p1 := pole[i] else p2 := pole[i];
      Inc(j);
    end;

  Scale := 1;
  if FVariable = cvBIS then begin
    CeT := CeForBIS(Target1);
    Scale := (FModel.BIS(CeT) - FModel.BIS(0)) / CeT;
  end;
  Theta[0] := p1 + p2;
  Theta[1] := -p1 * p2;
  Theta[2] := 0;
  Theta[3] := 0;
  Theta[Na] := Scale * b[1];
  Theta[Na + 1] := -Scale * b[1] * Zero[0];
end;

// (Until 2026-12-28 this was written inside "with fModelParams", where
// "Concentration" is the infusate's, so it ignored its argument and gave
// the rate for a concentration numerically equal to the infusate's.)
function TPKPDSim.SteadyRate(Concentration: Double): Double;
begin
  result := Concentration * 60 * FModel.fModelParams.k10 * FModel.fModelParams.V1 /
    FModel.fModelParams.Concentration;
end;

// The smallest of 1, 2, 5 x 10^n that is not below x.
function NiceCeil(x: Double): Double;
const
  // (1, 2, 5 until 2026-12-29: 8 times the steady rate is just over 200
  // ml/h at 70 years, and the limit jumped from 200 to 500 there)
  Steps: array[0..8] of Double = (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8);
var
  p: Double;
  i: Integer;
begin
  if x <= 0 then begin result := 1; Exit; end;
  p := Power(10, Floor(Log10(x)));
  result := 10 * p;
  for i := High(Steps) downto Low(Steps) do
    if x <= Steps[i] * p then result := Steps[i] * p;
end;

// A pump limit to suit the patient and the set points as they stand:
// MaxRateMultiple times the rate that holds the deepest target at steady
// state, rounded up to 1, 2 or 5 x 10^n.
function TPKPDSim.DefaultMaxRate: Double;
var
  CeMax: Double;
begin
  if FVariable = cvBIS then begin
    CeMax := CeForBIS(Target1);
    if (SwitchMinutes > 0) and (Target2 < Target1) then CeMax := CeForBIS(Target2);
  end else begin
    CeMax := Target1;
    if SwitchMinutes > 0 then CeMax := Max(Target1, Target2);
  end;
  result := NiceCeil(MaxRateMultiple * SteadyRate(CeMax));
end;

procedure TPKPDSim.SetVariability(PKScale, PDScale: Double; Seed: Integer);
var
  i: Integer;
  State: QWord;
  Scale: Double;

  // its own generator (splitmix64), so that the patient does not depend
  // on the noise's seed and neighbouring seeds give unrelated patients
  function Uniform: Double;
  var
    z: QWord;
  begin
    {$PUSH}{$Q-}{$R-}
    State := State + QWord($9E3779B97F4A7C15);
    z := State;
    z := (z xor (z shr 30)) * QWord($BF58476D1CE4E5B9);
    z := (z xor (z shr 27)) * QWord($94D049BB133111EB);
    z := z xor (z shr 31);
    {$POP}
    result := ((z shr 11) + 0.5) / 9007199254740992.0;
  end;

begin
  State := QWord(Int64(Seed));
  for i := 0 to 7 do begin
    if i < 6 then Scale := PKScale else Scale := PDScale;
    FPatientFactors[i] := Exp(Scale * EleveldEtaSD[i] *
      Sqrt(-2 * Ln(Uniform)) * Cos(2 * Pi * Uniform));
  end;
  FPatient.Free;
  FPatient := TM3Comp.Create(FDrug, FModelKind, FWeight, FHeight,
    EnsureRange(Trunc(FAge), Low(TAge), High(TAge)), FSex, Max(0, FAge), FOpiates);
  FPatient.ScaleParameters(FPatientFactors);
end;

function TPKPDSim.PatientFactor(i: Integer): Double;
begin
  result := FPatientFactors[i];
end;

function TPKPDSim.InductionGiven: Double;
begin
  result := FInductionGiven * FModel.fModelParams.Concentration;
end;

function TPKPDSim.InductionDoseInUse: Double;
var
  CeT: Double;
begin
  result := InductionDose;
  if result > 0 then Exit;
  if FVariable = cvBIS then CeT := CeForBIS(Target1) else CeT := Target1;
  result := InductionDoseFactor * FModel.calc_eff_init_bolus(CeT);
end;

// The rate for the cycle starting at FTime that keeps the induction dose
// on its schedule, and takes that cycle's share off what is left.
function TPKPDSim.InductionCycleRate: Double;
var
  Total, Vol, From, Till: Double;
begin
  Total := InductionDoseInUse / FModel.fModelParams.Concentration;
  From := Min(FTime, InductionSeconds);
  Till := Min(FTime + T_Pump, InductionSeconds);
  Vol := Total * (Till - From) / InductionSeconds;
  if FTime + T_Pump >= InductionSeconds then Vol := FInductionLeft;   // the last of it
  Vol := Min(Min(Vol, FInductionLeft), InductionMaxRate * T_Pump / 3600);
  FInductionLeft := FInductionLeft - Vol;
  FInductionGiven := FInductionGiven + Vol;
  result := Vol * 3600 / T_Pump;
end;

function TPKPDSim.ModelBISDelay: Double;
begin
  result := Calc_bis_delay(FModel.fAgeYears);
end;

function TPKPDSim.Cp: Double;
begin
  result := FY[0, 0];
end;

function TPKPDSim.Ce: Double;
begin
  result := FY[3, 0];
end;

function TPKPDSim.BIS: Double;
begin
  result := FPatient.BIS(Ce);
end;

function TPKPDSim.TrueValue: Double;
begin
  if FVariable = cvBIS then result := BIS else result := Ce;
end;

function TPKPDSim.TotalDose: Double;
begin
  result := FVolume * FModel.fModelParams.Concentration;
end;

// V1 is in litres, so a compartment in mcg/ml means doses in mg, and one
// in ng/ml doses in mcg.
function TPKPDSim.DoseUnits: string;
begin
  if Pos('ng', FModel.fModelParams.Compartment_Units) > 0 then result := 'mcg'
  else result := 'mg';
end;

function TPKPDSim.ConcUnits: string;
begin
  result := FModel.fModelParams.Compartment_Units;
end;

function TPKPDSim.VariableName: string;
begin
  if FVariable = cvBIS then result := 'BIS'
  else result := 'Effect site (' + ConcUnits + ')';
end;

procedure TPKPDSim.Step;
var
  MassRate, Lag: Double;
  i: Integer;
begin
  FTime := FTime + T_Pump;
  FVolume := FVolume + FInfusion / 60 * T_Pump / 60;

  if (SwitchMinutes > 0) and Odd(Trunc(FTime / (SwitchMinutes * 60))) then
    FSetPoint := Target2
  else
    FSetPoint := Target1;
  // induction: the set point comes down from the resting value
  if (InductionRampMinutes > 0) and (FTime < InductionRampMinutes * 60) and
     (FSetPoint = Target1) then
    FSetPoint := FRestValue + (Target1 - FRestValue) * FTime / (InductionRampMinutes * 60);

  for i := HistoryCount - 1 downto 1 do FHistory[i] := FHistory[i - 1];
  FHistory[0] := TrueValue;
  Lag := EnsureRange(MeasurementDelay / T_Pump, 0, HistoryCount - 2);
  i := Trunc(Lag);
  FMeasured := FHistory[i] + (Lag - i) * (FHistory[i + 1] - FHistory[i]) +
    NoiseSD * FNoise[0, Round(FTime / NoiseHoldSeconds) mod NoiseCount];

  // mass per minute, over the cycle length Analytic_Single_Step multiplies by
  MassRate := FInfusion / 60 * FPatient.fModelParams.Concentration;
  FY := FPatient.Analytic_Single_Step(FY, MassRate / T_Pump, 0, T_Pump);

  FInfusion := FCtrl.Update(FMeasured, FInfusion, FSetPoint);
  if FInfusion > MaxRate then FInfusion := MaxRate;
  // the rest of the induction dose is not given once the measurement has
  // come InductionStopFraction of the way from rest to the target
  if (FInductionLeft > 1e-9) and (InductionStopFraction > 0) and
     ((FMeasured - FRestValue) * (Target1 - FRestValue) > 0) and
     (Abs(FMeasured - FRestValue) >= InductionStopFraction * Abs(Target1 - FRestValue)) then
    FInductionLeft := 0;
  if FInductionLeft > 1e-9 then FInfusion := InductionCycleRate;
  // BIS control: the pump is off while the BIS reads more than
  // DeepLockout below its target, whatever the controller would give
  if (FVariable = cvBIS) and (DeepLockout > 0) and (FMeasured < FSetPoint - DeepLockout) then begin
    FInfusion := 0;
    FInductionLeft := 0;
  end;
end;

end.
