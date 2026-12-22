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
      leaves it at 0, as the original: it starts at a BIS of 93, well away
      from zero, and there the safeguard (tried as -1 over 8 seeds of 4
      hours) made the tracking worse in 5 and better in 2.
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
  NoiseCount = 10000;
  NoiseHoldSeconds = 30;

type
  TControlledVar = (cvBIS, cvEffectSite);
  TModelSet = set of TModels;

  { TPKPDSim }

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
    procedure FillNoise(Seed: Integer);
  public
    Target1, Target2: Double;    // set points, in the controlled variable's units
    SwitchMinutes: Double;       // 0 = Target1 throughout
    NoiseSD: Double;
    MaxRate: Double;             // ml/h
    // Seed = 0 seeds the noise from the clock; any other value repeats.
    constructor Create(Drug: TDrugs; Model: TModels; Weight: Integer;
      Height: Double; Age: TAge; Sex: TSex; Variable: TControlledVar;
      Seed: Integer = 0);
    destructor Destroy; override;
    procedure Reset;
    procedure Step;
    function TrueValue: Double;      // the controlled variable without noise
    // ml/h that holds an effect-site concentration at steady state
    function SteadyRate(Concentration: Double): Double;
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

// The models TM3Comp.Create accepts for a drug (it raises for any other).
function ValidModelsFor(Drug: TDrugs): TModelSet;

implementation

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

constructor TPKPDSim.Create(Drug: TDrugs; Model: TModels; Weight: Integer;
  Height: Double; Age: TAge; Sex: TSex; Variable: TControlledVar;
  Seed: Integer = 0);
begin
  inherited Create;
  if (Variable = cvBIS) and (Drug <> Propofol) then
    raise Exception.Create('BIS is only modelled for propofol');
  FModel := TM3Comp.Create(Drug, Model, Weight, Height, Age, Sex);
  FCtrl := TRLSController.Create;
  FVariable := Variable;
  MaxRate := 1200;
  if Variable = cvBIS then begin
    Target1 := 50; Target2 := 100;
    SwitchMinutes := 5000 * Pi / 60;
    NoiseSD := 1;
  end else begin
    Target1 := 0; Target2 := 0;
    SwitchMinutes := 0;
    NoiseSD := 0;
  end;
  FillNoise(Seed);
  Reset;
end;

destructor TPKPDSim.Destroy;
begin
  FCtrl.Free;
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
begin
  FY := TVMobj.Create(4, 1);
  FTime := 0;
  FInfusion := 0;
  FVolume := 0;
  FMeasured := TrueValue;
  FSetPoint := Target1;
  if FVariable = cvEffectSite then
    with FModel.fModelParams do begin
      // concentration held by 1 ml/h at steady state, as the first guess
      // at the plant gain B(1)/A(1); A(1) is 0.64 for the initial theta
      Gain := Concentration / 60 / (k10 * V1);
      FCtrl.InitialTheta[Na] := 0.64 * Gain;
      FCtrl.GainSign := 1;
    end
  else FCtrl.GainSign := 0;
  FCtrl.Reset;
end;

function TPKPDSim.SteadyRate(Concentration: Double): Double;
begin
  with FModel.fModelParams do
    result := Concentration * 60 * k10 * V1 / Self.FModel.fModelParams.Concentration;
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
  result := FModel.BIS(Ce);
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
  MassRate: Double;
begin
  FTime := FTime + T_Pump;
  FVolume := FVolume + FInfusion / 60 * T_Pump / 60;

  if (SwitchMinutes > 0) and Odd(Trunc(FTime / (SwitchMinutes * 60))) then
    FSetPoint := Target2
  else
    FSetPoint := Target1;

  FMeasured := TrueValue +
    NoiseSD * FNoise[0, Round(FTime / NoiseHoldSeconds) mod NoiseCount];

  // mass per minute, over the cycle length Analytic_Single_Step multiplies by
  MassRate := FInfusion / 60 * FModel.fModelParams.Concentration;
  FY := FModel.Analytic_Single_Step(FY, MassRate / T_Pump, 0, T_Pump);

  FInfusion := FCtrl.Update(FMeasured, FInfusion, FSetPoint);
  if FInfusion > MaxRate then FInfusion := MaxRate;
end;

end.
