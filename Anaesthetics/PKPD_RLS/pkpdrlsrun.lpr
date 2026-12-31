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

program pkpdrlsrun;

{*******************************************************************************

    PKPD_RLS's closed loop on the command line: runs the simulation of
    uPKPDSim.pas with no window and prints the record, for checking the
    controller and for comparing drugs, models and patients.

    Build (from this folder), then run:
      fpc -MObjFPC -Scghi -Sa -Fu../PK-PD_FPC -Fu../../newVM
          -Fu../../newVM/LMath/UGenMath -Fu../../newVM/LMath/UIntegrals
          -Fu../../newVM/LMath/UNonLinEq -Fi../../newVM -FUlib pkpdrlsrun.lpr
      pkpdrlsrun [--drug=Propofol] [--model=Eleveld] [--weight=75]
        [--height=1.75] [--age=35] [--sex=M] [--var=bis|ce] [--target=50]
        [--target2=100] [--switch=261.8] [--noise=1] [--maxrate=]
        [--lambda=0.999] [--pole=0.7] [--poles=1] [--start=model|original]
        [--opioids=0|1] [--priorgain=1] [--p0=] [--pkvar=0] [--pdvar=0] [--patient=1] [--est=auto|orig|filt] [--plaus=] [--cancel=0] [--measdelay=0|model|seconds] [--delay=auto|samples] [--oracle=0|1] [--caution=] [--ramp=0] [--induct=none|fast|medium|slow|seconds] [--inductdose=] [--inductfactor=1] [--inductstop=0.25] [--lockout=10] [--law=pp|gpp] [--horizon=12] [--nu=1] [--moveweight=0.03]
        [--minutes=120] [--every=5] [--seed=1]
    --lambda is the estimator's forgetting factor, --pole the closed-loop
    pole and --poles how many closed-loop poles are put there (the rest are
    at the origin). --law=gpp is the predictive law of uRLSControl.pas,
    with its horizon, control horizon and weight on the pump's moves; it
    wants --pole=0.7 --poles=3 and, for BIS, --start=model. --start chooses the estimator's starting vector: the patient's own
    model (the default for propofol with the Eleveld model) or the
    original's fixed guess.
    --maxrate defaults to TPKPDSim.DefaultMaxRate, 8 times the rate that
    holds the deepest target, rounded up.
    --every is the interval between printed rows, in minutes. The noise is
    seeded with --seed (default 1, so two runs agree; 0 seeds from the clock).

*******************************************************************************}

{$mode delphi}{$H+}
{$I ../../newVM/newVMConfig.inc}

uses
  {$IF defined(UNIX) and not defined(DARWIN)}
  cthreads,
  {$ENDIF}
  SysUtils, Math, cblas, newVM, uBodyStats, uModel3Comp, uRLSControl, uPKPDSim;

function Opt(const Name, Default: string): string;
var
  i: Integer;
  Key: string;
begin
  result := Default;
  Key := '--' + Name + '=';
  for i := 1 to ParamCount do
    if Pos(Key, ParamStr(i)) = 1 then
      result := Copy(ParamStr(i), Length(Key) + 1, MaxInt);
end;

function OptF(const Name: string; Default: Double): Double;
var
  FS: TFormatSettings;
begin
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';
  result := StrToFloat(Opt(Name, FloatToStr(Default, FS)), FS);
end;

var
  Sim: TPKPDSim;
  Drug, d: TDrugs;
  Model, m: TModels;
  Variable: TControlledVar;
  Sex: TSex;
  i, Steps, Every: Integer;
  Found: Boolean;
  SumAbs, SumSq: Double;
  NErr: Integer;
begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  Drug := Propofol; Found := False;
  for d := Low(TDrugs) to High(TDrugs) do
    if SameText(DrugNameStrings[d], Opt('drug', 'Propofol')) then begin Drug := d; Found := True; end;
  if not Found then begin WriteLn('Unknown drug'); Halt(2); end;
  Found := False; Model := Eleveld;
  for m := Low(TModels) to High(TModels) do
    if SameText(ModelNameStrings[m], Opt('model', '')) then begin Model := m; Found := True; end;
  if not Found then
    for m := High(TModels) downto Low(TModels) do
      if m in ValidModelsFor(Drug) then Model := m;
  if (Drug = Propofol) and not Found then Model := Eleveld;
  if SameText(Opt('var', 'bis'), 'ce') or (Drug <> Propofol) then Variable := cvEffectSite
  else Variable := cvBIS;
  if SameText(Opt('sex', 'M'), 'F') then Sex := Female else Sex := Male;

  Sim := TPKPDSim.Create(Drug, Model, OptF('weight', 75), OptF('height', 1.75),
    OptF('age', 35), Sex, Variable, Round(OptF('seed', 1)),
    Opt('opioids', '0') = '1');
  try
    Sim.Target1 := OptF('target', Sim.Target1);
    Sim.Target2 := OptF('target2', Sim.Target2);
    Sim.SwitchMinutes := OptF('switch', Sim.SwitchMinutes);
    Sim.NoiseSD := OptF('noise', Sim.NoiseSD);
    if Opt('maxrate', '') = '' then Sim.MaxRate := Sim.DefaultMaxRate
    else Sim.MaxRate := OptF('maxrate', Sim.MaxRate);
    Sim.Controller.Lambda := OptF('lambda', Sim.Controller.Lambda);
    Sim.Controller.Pole := OptF('pole', Sim.Controller.Pole);
    Sim.Controller.PoleCount := Round(OptF('poles', Sim.Controller.PoleCount));
    if SameText(Opt('law', ''), 'gpp') then Sim.Controller.Law := clPredictive
    else if SameText(Opt('law', ''), 'pp') then Sim.Controller.Law := clPolePlacement;
    Sim.PriorGainFactor := OptF('priorgain', 1);
    Sim.CautiousGain := OptF('caution', Sim.CautiousGain);
    Sim.StartCovariance := OptF('p0', -1);
    Sim.OracleStart := Opt('oracle', '0') = '1';
    Sim.InductionRampMinutes := OptF('ramp', Sim.InductionRampMinutes);
    if SameText(Opt('induct', ''), 'fast') then Sim.InductionSeconds := InductionFast
    else if SameText(Opt('induct', ''), 'medium') then Sim.InductionSeconds := InductionMedium
    else if SameText(Opt('induct', ''), 'slow') then Sim.InductionSeconds := InductionSlow
    else if SameText(Opt('induct', ''), 'none') then Sim.InductionSeconds := 0
    else Sim.InductionSeconds := OptF('induct', Sim.InductionSeconds);
    Sim.InductionDose := OptF('inductdose', 0);
    Sim.InductionDoseFactor := OptF('inductfactor', 1);
    Sim.InductionHoldMinutes := OptF('inducthold', Sim.InductionHoldMinutes);
    Sim.InductionStopFraction := OptF('inductstop', Sim.InductionStopFraction);
    Sim.DeepLockout := OptF('lockout', Sim.DeepLockout);
    if SameText(Opt('est', ''), 'filt') then Sim.Estimator := esFiltered
    else if SameText(Opt('est', ''), 'orig') then Sim.Estimator := esOriginal;
    Sim.Controller.DeadBand := OptF('deadband', 0);
    Sim.BCovarianceFactor := OptF('p0b', 1);
    Sim.PlausibleOverride := OptF('plaus', -1);
    Sim.Controller.CancelTolerance := OptF('cancel', 0);
    if SameText(Opt('measdelay', ''), 'model') then Sim.MeasurementDelay := Sim.ModelBISDelay
    else Sim.MeasurementDelay := OptF('measdelay', 0);
    if SameText(Opt('delay', 'auto'), 'auto') then
      Sim.Controller.ExtraDelay := Round(Sim.MeasurementDelay / T_Pump)
    else Sim.Controller.ExtraDelay := Round(OptF('delay', 0));
    Sim.Controller.Horizon := Round(OptF('horizon', Sim.Controller.Horizon));
    Sim.Controller.ControlHorizon := Round(OptF('nu', Sim.Controller.ControlHorizon));
    Sim.Controller.ControlWeight := OptF('moveweight', Sim.Controller.ControlWeight);
    if SameText(Opt('start', ''), 'model') then Sim.StartFromModel := True
    else if SameText(Opt('start', ''), 'original') then Sim.StartFromModel := False;
    if (OptF('pkvar', 0) <> 0) or (OptF('pdvar', 0) <> 0) then begin
      Sim.SetVariability(OptF('pkvar', 0), OptF('pdvar', 0), Round(OptF('patient', 1)));
      Write('patient factors (V1 V2 V3 CL Q2 Q3 ke0 Ce50):');
      for i := 0 to 7 do Write(Format(' %.2f', [Sim.PatientFactor(i)]));
      WriteLn;
    end;
    Sim.Reset;
    Steps := Round(OptF('minutes', 120) * 60 / T_Pump);
    Every := Max(1, Round(OptF('every', 5) * 60 / T_Pump));
    if Sim.Model.fOpiates then WriteLn('with opioids (Eleveld covariate)');
    WriteLn(Format('%s (%s), %.4g kg, %.2f m, %.4g y; controlling %s',
      [DrugNameStrings[Drug], ModelNameStrings[Model], Sim.Model.fWeight,
       Sim.Model.fHeight, Sim.Model.fAgeYears, Sim.VariableName]));
    with Sim.Model.fModelParams do
      WriteLn(Format('V1 %.4g V2 %.4g V3 %.4g l; k10 %.4g k12 %.4g k13 %.4g k21 %.4g k31 %.4g ke0 %.4g /min',
        [V1, V2, V3, k10, k12, k13, k21, k31, ke0]));
    WriteLn(Format('pump limit %.4g ml/h', [Sim.MaxRate]));
    if Sim.InductionSeconds > 0 then
      WriteLn(Format('induction dose %.4g %s over %.4g s', [Sim.InductionDoseInUse, Sim.DoseUnits, Sim.InductionSeconds]));
    if (Sim.MeasurementDelay > 0) or (Sim.Controller.ExtraDelay > 0) then
      WriteLn(Format('measurement delay %.1f s; controller allows %d extra samples',
        [Sim.MeasurementDelay, Sim.Controller.ExtraDelay]));
    Write('theta at start:');
    for i := 0 to NumParams - 1 do Write(Format(' %.6g', [Sim.Controller.Theta[i]]));
    WriteLn;
    WriteLn(Format('%8s %8s %9s %9s %9s %9s %9s %10s %6s',
      ['min', 'target', 'measured', 'true', 'Cp', 'Ce', 'ml/h', 'dose ' + Sim.DoseUnits, 'tuned']));
    SumAbs := 0; SumSq := 0; NErr := 0;
    for i := 1 to Steps do begin
      Sim.Step;
      if i > Steps div 2 then begin   // tracking error over the second half
        SumAbs := SumAbs + Abs(Sim.TrueValue - Sim.SetPoint);
        SumSq := SumSq + Sqr(Sim.TrueValue - Sim.SetPoint);
        Inc(NErr);
      end;
      if (i mod Every = 0) or (i = Steps) then
        WriteLn(Format('%8.1f %8.2f %9.3f %9.3f %9.3f %9.3f %9.2f %10.1f %6s',
          [Sim.Time / 60, Sim.SetPoint, Sim.Measured, Sim.TrueValue, Sim.Cp, Sim.Ce,
           Sim.Infusion, Sim.TotalDose, BoolToStr(Sim.Controller.Tuned, 'yes', 'no')]));
    end;
    if Sim.Controller.CancelTolerance > 0 then
      WriteLn(Format('common factor cancelled in %d of %d designs',
        [Sim.Controller.CancelCount, Sim.Controller.NumSamples]));
    Write('theta:');
    for i := 0 to NumParams - 1 do Write(Format(' %.6g', [Sim.Controller.Theta[i]]));
    WriteLn;
    if NErr > 0 then
      WriteLn(Format('second half: mean |error| %.3f, rms error %.3f',
        [SumAbs / NErr, Sqrt(SumSq / NErr)]));
  finally
    Sim.Free;
  end;
end.
