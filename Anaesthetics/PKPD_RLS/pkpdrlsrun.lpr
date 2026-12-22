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
        [--target2=100] [--switch=261.8] [--noise=1] [--maxrate=1200]
        [--minutes=120] [--every=5] [--seed=1]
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

  Sim := TPKPDSim.Create(Drug, Model, Round(OptF('weight', 75)), OptF('height', 1.75),
    Round(OptF('age', 35)), Sex, Variable, Round(OptF('seed', 1)));
  try
    Sim.Target1 := OptF('target', Sim.Target1);
    Sim.Target2 := OptF('target2', Sim.Target2);
    Sim.SwitchMinutes := OptF('switch', Sim.SwitchMinutes);
    Sim.NoiseSD := OptF('noise', Sim.NoiseSD);
    Sim.MaxRate := OptF('maxrate', Sim.MaxRate);
    Sim.Reset;
    Steps := Round(OptF('minutes', 120) * 60 / T_Pump);
    Every := Max(1, Round(OptF('every', 5) * 60 / T_Pump));
    WriteLn(Format('%s (%s), %d kg, %.2f m, %d y; controlling %s',
      [DrugNameStrings[Drug], ModelNameStrings[Model], Round(Sim.Model.fWeight),
       Sim.Model.fHeight, Integer(Sim.Model.fAge), Sim.VariableName]));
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
    Write('theta:');
    for i := 0 to NumParams - 1 do Write(Format(' %.5g', [Sim.Controller.Theta[i]]));
    WriteLn;
    if NErr > 0 then
      WriteLn(Format('second half: mean |error| %.3f, rms error %.3f',
        [SumAbs / NErr, Sqrt(SumSq / NErr)]));
  finally
    Sim.Free;
  end;
end.
