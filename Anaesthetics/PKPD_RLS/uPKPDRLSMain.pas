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

unit uPKPDRLSMain;

{*******************************************************************************

    PKPD_RLS: a self-tuning (recursive least squares, pole placement)
    controller driving an infusion pump into a three-compartment PK/PD
    model patient, drawn as it runs on TVMPlot2D used as a polygraph.

    The Lazarus/newVM port of Dr H. Dent's Delphi FireMonkey program
    PD_PK_Demo (prjFMXPKModel.dpr, uFMXMain.pas, 1/04/2024), which used
    MtxVec for the model and TeeChart for the chart. Here:

    - the model is ../PK-PD_FPC/uModel3Comp.pas (already on newVM);
    - the controller is uRLSControl.pas, and the loop uPKPDSim.pas - see
      those for what was kept and what was changed;
    - the chart is newVM's TVMPlot2D with the polygraph features added to
      it for this program (two Y axes, fixed ranges, hh:mm time axis,
      scrolling), which reproduce the Delphi TPolygraf component.

    "With opioids" is the Eleveld model's covariate. The pump limit, when
    left to the program, is TPKPDSim.DefaultMaxRate.
    The patient's weight and age are not restricted to adults: the
    Eleveld model runs down to the neonate (age 0, a fraction for months),
    and uModel3Comp takes a fractional weight and age for it. The other
    models are given the whole years and may refuse (Paedfusor under 1).
    The original was fixed at propofol (Eleveld), 75 kg, 1.75 m, 35, male,
    with remifentanil commented out. The drug, model, patient, controlled
    variable, set points, noise, pump limit, closed-loop pole and how many
    poles are placed there, forgetting factor (lambda) and the estimator's starting vector are controls here.
    Changing the drug, model, patient, controlled variable or estimator
    start begins a new run; the rest take effect at the next pump cycle.
    "Control law" is the original's pole placement or the multi-step
    predictive law of uRLSControl.pas, which "Horizon" and "Move weight"
    belong to; choosing it starts a new run from the patient's model.
    "Variability" makes the simulated patient an individual, not the
    model's typical patient (TPKPDSim.SetVariability; "Individual number"
    picks which), while the controller still starts from the typical one.
    "Estimator fits" chooses what the model is fitted to
    (TRLSController.FilteredEstimator; "Automatic" is TPKPDSim's esAuto).
    "Induction" has the pump give an induction dose at the start of a
    run, over 45, 60 or 90 seconds, before the controller takes over
    (TPKPDSim.InductionSeconds); "Controller only" leaves it all to the
    controller, which is slower and overshoots less.
    "Monitor delay" lags the measurement behind the patient (a BIS
    monitor's processing; the Eleveld model's figure is 15 + exp(0.0517
    age) seconds) and "Model delay" tells the controller how many pump
    cycles of it to allow for (TRLSController.ExtraDelay); changing
    the first sets the second to match.
    "Cancel tolerance" belongs to pole placement: above 0 it cancels a
    pole of the estimated model against its zero when they are that close
    (TRLSController.CancelTolerance).
    "Estimator start" is the original's fixed guess or, the default for
    propofol with the Eleveld model, the parameters worked out from the
    patient's own model (TPKPDSim.ModelTheta, uPKPDSim.pas).

    Tabs:
      Controller    - "Patient" above (plasma and effect-site concentration
                      on Y1; target and measured BIS on Y2, or with
                      effect-site control target and measurement on Y1) and
                      "Pump" below (infusion rate on Y1, total dose on Y2).
                      Start/Stop runs it; the original's timer handler is
                      TPKPDSim.Step.
      Induction doses - a table of the induction dose in mg/kg at the
                      three speeds for standard patients and the one set
                      on the left (FillDoseTable)
      Bolus         - the original's Execute button: the analytic response
                      to a bolus over 20 minutes, the four compartments and
                      for propofol the BIS (which the original took from
                      row 3 of the result, the second compartment; the
                      effect site, row 5, is used here).
      Chart symbols - TPolygraf's remaining features on a made-up
                      anaesthetic record: PlotPressure's systolic,
                      diastolic, mean, pulse and CVP symbols, a second
                      axis, and the X axis through zero.

    Command line: --snapshot=<prefix> runs --minutes (default 120) of the
    simulation at once, saves <prefix>_patient.png, _pump.png, _bolus.png
    and _symbols.png, prints the status text and exits. --drug=, --model=,
    --var=bis|ce, --lambda=, --pole=, --poles=, --law=pp|gpp, --horizon=, --moveweight=, --weight=, --height=, --age=, --opioids=0|1, --cancel=, --measdelay=model|seconds, --pkvar=, --patient=, --est=auto|orig|filt, --induct=none|fast|medium|slow, --delay=auto|cycles,
    --start=model|original, --scroll=0|1|2 (the
    time axis choice) and --seed= choose
    the run (seed 0, the default with no
    snapshot, draws new noise each time).

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls,
  ExtCtrls, ComCtrls, Spin, Grids,
  newVM, uBodyStats, uModel3Comp, uRLSControl, uPKPDSim, uVMPlot2D;

type

  { TfmMain }

  TfmMain = class(TForm)
    pnlLeft: TPanel;
    pcMain: TPageControl;
    tsControl: TTabSheet;
    tsBolus: TTabSheet;
    tsSymbols: TTabSheet;
    pnlPlots: TPanel;
    Timer1: TTimer;
    procedure FormCreate(Sender: TObject);
    procedure FormDestroy(Sender: TObject);
    procedure FormShow(Sender: TObject);
    procedure Timer1Timer(Sender: TObject);
    procedure pnlPlotsResize(Sender: TObject);
  private
    cbDrug, cbModel, cbSex, cbVariable, cbScroll, cbStart, cbLaw, cbEstimator, cbInduction: TComboBox;
    seSpeed, sePoles, seHorizon, seDelay, sePatient: TSpinEdit;
    fseWeight, fseAge, fseHeight, fseTarget1, fseTarget2, fseSwitch, fseNoise, fseMaxRate,
      fsePole, fseLambda, fseMoveWeight, fseCancel, fseMeasDelay, fseVariability, fseBolus: TFloatSpinEdit;
    btnStart, btnReset, btnBolus: TButton;
    chkOpioids: TCheckBox;
    Memo1: TMemo;
    FPatient, FPump, FBolus, FSymbols: TVMPlot2D;
    FSim: TPKPDSim;
    FUpdating: Boolean;
    FSeed: Integer;
    tsDoses: TTabSheet;
    FDoseGrid: TStringGrid;
    FNextY: Integer;
    FSnapshot: string;
    FDelayOptDone: Boolean;
    function AddLabel(const ACaption: string): TLabel;
    function AddCombo(const ACaption: string; AOnChange: TNotifyEvent): TComboBox;
    function AddSpin(const ACaption: string; AMin, AMax, AValue: Integer;
      AOnChange: TNotifyEvent): TSpinEdit;
    function AddFloat(const ACaption: string; AMin, AMax, AValue, AInc: Double;
      ADecimals: Integer; AOnChange: TNotifyEvent): TFloatSpinEdit;
    function AddButton(const ACaption: string; AOnClick: TNotifyEvent): TButton;
    procedure AddHeading(const ACaption: string);
    function SelectedDrug: TDrugs;
    function SelectedModel: TModels;
    procedure FillModels;
    procedure FillVariables;
    procedure SetDefaultTargets;
    procedure SetDefaultStart;
    procedure SetDefaultTuning;
    procedure DoseRow(ARow: Integer; const AName: string; W, H, Age: Double;
      ASex: TSex; Opiates: Boolean; Target, Delay: Double);
    procedure FillDoseTable;
    procedure CurrentDoseRow;
    procedure SetDefaultInduction;
    procedure MeasDelayChanged(Sender: TObject);
    procedure SetDefaultLaw;
    procedure SetDefaultDoses;
    procedure DrugChanged(Sender: TObject);
    procedure LawChanged(Sender: TObject);
    procedure RunChanged(Sender: TObject);
    procedure SettingChanged(Sender: TObject);
    procedure ScrollChanged(Sender: TObject);
    procedure StartClick(Sender: TObject);
    procedure ResetClick(Sender: TObject);
    procedure BolusClick(Sender: TObject);
    procedure NewRun;
    procedure ApplySettings;
    procedure SetupPlots;
    procedure PlotStep;
    procedure ShowStatus;
    procedure DrawBolus;
    procedure DrawSymbols;
    procedure DoSnapshot(Data: PtrInt);
  public
  end;

var
  fmMain: TfmMain;

implementation

{$R *.lfm}

const
  XSpan = 1800;       // the time axis starts at 30 minutes long
  XInterval = 300;    // with a tick every 5

// A typical effect-site target for each drug, in its compartment units
// (mcg/ml for propofol, thiopentone, midazolam, ketamine and etomidate,
// ng/ml for the opioids and dexmedetomidine): starting values only.
function DefaultTarget(Drug: TDrugs): Double;
begin
  case Drug of
    Propofol:        result := 3;
    Fentanyl:        result := 2;
    Alfentanil:      result := 100;
    Remifentanil:    result := 4;
    Thiopentone:     result := 10;
    Midazolam:       result := 0.1;
    Dexmedetomidine: result := 1;
    Ketamine:        result := 1;
    Etomidate:       result := 0.5;
  else
    result := 1;
  end;
end;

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

{ TfmMain - building the left-hand panel }

const
  LeftX = 8;
  EditX = 128;
  EditW = 124;
  RowH = 27;

function TfmMain.AddLabel(const ACaption: string): TLabel;
begin
  result := TLabel.Create(Self);
  result.Parent := pnlLeft;
  result.SetBounds(LeftX, FNextY + 4, EditX - LeftX - 4, 17);
  result.Caption := ACaption;
end;

procedure TfmMain.AddHeading(const ACaption: string);
var
  L: TLabel;
begin
  Inc(FNextY, 4);
  L := TLabel.Create(Self);
  L.Parent := pnlLeft;
  L.SetBounds(LeftX, FNextY, 240, 17);
  L.Caption := ACaption;
  L.Font.Style := [fsBold];
  Inc(FNextY, 21);
end;

function TfmMain.AddCombo(const ACaption: string; AOnChange: TNotifyEvent): TComboBox;
begin
  AddLabel(ACaption);
  result := TComboBox.Create(Self);
  result.Parent := pnlLeft;
  result.SetBounds(EditX, FNextY, EditW, 23);
  result.Style := csDropDownList;
  result.OnChange := AOnChange;
  Inc(FNextY, RowH);
end;

function TfmMain.AddSpin(const ACaption: string; AMin, AMax, AValue: Integer;
  AOnChange: TNotifyEvent): TSpinEdit;
begin
  AddLabel(ACaption);
  result := TSpinEdit.Create(Self);
  result.Parent := pnlLeft;
  result.SetBounds(EditX, FNextY, EditW, 23);
  result.MinValue := AMin;
  result.MaxValue := AMax;
  result.Value := AValue;
  result.OnChange := AOnChange;
  Inc(FNextY, RowH);
end;

function TfmMain.AddFloat(const ACaption: string; AMin, AMax, AValue, AInc: Double;
  ADecimals: Integer; AOnChange: TNotifyEvent): TFloatSpinEdit;
begin
  AddLabel(ACaption);
  result := TFloatSpinEdit.Create(Self);
  result.Parent := pnlLeft;
  result.SetBounds(EditX, FNextY, EditW, 23);
  result.DecimalPlaces := ADecimals;
  result.Increment := AInc;
  result.MinValue := AMin;
  result.MaxValue := AMax;
  result.Value := AValue;
  result.OnChange := AOnChange;
  Inc(FNextY, RowH);
end;

function TfmMain.AddButton(const ACaption: string; AOnClick: TNotifyEvent): TButton;
begin
  result := TButton.Create(Self);
  result.Parent := pnlLeft;
  result.Caption := ACaption;
  result.OnClick := AOnClick;
end;

procedure TfmMain.FormCreate(Sender: TObject);
var
  d: TDrugs;

  function NewPlot(AParent: TWinControl): TVMPlot2D;
  begin
    result := TVMPlot2D.Create(Self);
    result.Parent := AParent;
  end;

begin
  FSnapshot := Opt('snapshot', '');
  if FSnapshot <> '' then FSeed := StrToIntDef(Opt('seed', '1'), 1)
  else FSeed := StrToIntDef(Opt('seed', '0'), 0);

  FUpdating := True;
  FNextY := 6;
  AddHeading('Drug and model');
  cbDrug := AddCombo('Drug', @DrugChanged);
  for d := Low(TDrugs) to High(TDrugs) do cbDrug.Items.Add(DrugNameStrings[d]);
  cbDrug.ItemIndex := Max(0, cbDrug.Items.IndexOf(Opt('drug', 'Propofol')));
  cbModel := AddCombo('Model', @RunChanged);

  AddHeading('Patient');
  // no lower limits to speak of: the Eleveld model runs down to neonates
  // (age 0; 0.5 is six months). The other models take the whole years.
  fseWeight := AddFloat('Weight (kg)', 0.5, 300, 75, 1, 1, @RunChanged);
  fseHeight := AddFloat('Height (m)', 0.3, 2.5, 1.75, 0.01, 2, @RunChanged);
  fseAge := AddFloat('Age (years)', 0, 110, 35, 1, 2, @RunChanged);
  cbSex := AddCombo('Sex', @RunChanged);
  cbSex.Items.Add('Male');
  cbSex.Items.Add('Female');
  cbSex.ItemIndex := 0;
  // the Eleveld model's covariate; the other models take no notice of it
  chkOpioids := TCheckBox.Create(Self);
  chkOpioids.Parent := pnlLeft;
  chkOpioids.SetBounds(LeftX, FNextY, 244, 23);
  chkOpioids.Caption := 'With opioids (Eleveld model)';
  chkOpioids.Checked := Opt('opioids', '0') = '1';
  chkOpioids.OnChange := @RunChanged;
  Inc(FNextY, RowH);
  // 0: the model's typical patient; 1: an individual drawn with the
  // model's published spread (TPKPDSim.SetVariability)
  fseVariability := AddFloat('Variability (x model)', 0, 2, 0, 0.25, 2, @RunChanged);
  fseVariability.Value := EnsureRange(StrToFloatDef(Opt('pkvar', ''), 0), 0, 2);
  sePatient := AddSpin('Individual number', 1, 100000, 1, @RunChanged);
  sePatient.Value := EnsureRange(StrToIntDef(Opt('patient', ''), 1), 1, 100000);
  fseWeight.Value := EnsureRange(StrToFloatDef(Opt('weight', ''), 75), 0.5, 300);
  fseHeight.Value := EnsureRange(StrToFloatDef(Opt('height', ''), 1.75), 0.3, 2.5);
  fseAge.Value := EnsureRange(StrToFloatDef(Opt('age', ''), 35), 0, 110);

  AddHeading('Controller');
  cbVariable := AddCombo('Control', @RunChanged);
  fseTarget1 := AddFloat('Target', 0, 10000, 50, 1, 2, @SettingChanged);
  fseTarget2 := AddFloat('Second target', 0, 10000, 100, 1, 2, @SettingChanged);
  fseSwitch := AddFloat('Switch every (min)', 0, 10000, 5000 * Pi / 60, 5, 1, @SettingChanged);
  fseNoise := AddFloat('Noise SD', 0, 1000, 1, 0.1, 3, @SettingChanged);
  fseMaxRate := AddFloat('Max rate (ml/h)', 0, 5000, 1200, 50, 0, @SettingChanged);
  cbLaw := AddCombo('Control law', @LawChanged);
  cbLaw.Items.Add('Pole placement');
  cbLaw.Items.Add('Predictive');
  cbLaw.ItemIndex := 0;
  fsePole := AddFloat('Closed-loop pole', 0, 0.99, 0.7, 0.05, 2, @SettingChanged);
  sePoles := AddSpin('Poles placed there', 1, 5, 1, @SettingChanged);
  fseLambda := AddFloat('Forgetting factor', 0.9, 1, 0.999, 0.001, 4, @SettingChanged);
  seHorizon := AddSpin('Horizon (cycles)', 2, MaxHorizon, 12, @SettingChanged);
  seHorizon.Value := EnsureRange(StrToIntDef(Opt('horizon', ''), 12), 2, MaxHorizon);
  fseMoveWeight := AddFloat('Move weight', 0, 100, 0.03, 0.01, 3, @SettingChanged);
  fseMoveWeight.Value := EnsureRange(StrToFloatDef(Opt('moveweight', ''), 0.03), 0, 100);
  fseCancel := AddFloat('Cancel tolerance', 0, 1, 0, 0.01, 3, @SettingChanged);
  fseCancel.Value := EnsureRange(StrToFloatDef(Opt('cancel', ''), 0), 0, 1);
  fseMeasDelay := AddFloat('Monitor delay (s)', 0, 300, 0, 5, 1, @MeasDelayChanged);
  seDelay := AddSpin('Model delay (cycles)', 0, MaxExtraDelay, 0, @SettingChanged);
  cbInduction := AddCombo('Induction', @RunChanged);
  cbInduction.Items.Add('Controller only');
  cbInduction.Items.Add('Fast (dose over 45 s)');
  cbInduction.Items.Add('Medium (60 s)');
  cbInduction.Items.Add('Slow (90 s)');
  cbInduction.ItemIndex := 0;
  cbEstimator := AddCombo('Estimator fits', @RunChanged);
  cbEstimator.Items.Add('Automatic');
  cbEstimator.Items.Add('Signals (original)');
  cbEstimator.Items.Add('Filtered increments');
  if SameText(Opt('est', ''), 'filt') then cbEstimator.ItemIndex := 2
  else if SameText(Opt('est', ''), 'orig') then cbEstimator.ItemIndex := 1
  else cbEstimator.ItemIndex := 0;
  cbStart := AddCombo('Estimator start', @RunChanged);
  cbStart.Items.Add('Original guess');
  cbStart.Items.Add('Patient model');

  AddHeading('Run');
  seSpeed := AddSpin('Cycles per tick', 1, 200, 1, nil);
  cbScroll := AddCombo('Time axis', @ScrollChanged);
  cbScroll.Items.Add('Whole record');
  cbScroll.Items.Add('Page by page');
  cbScroll.Items.Add('Sweep');
  cbScroll.ItemIndex := EnsureRange(StrToIntDef(Opt('scroll', '0'), 0), 0, 2);
  btnStart := AddButton('Start', @StartClick);
  btnStart.SetBounds(LeftX, FNextY + 2, 118, 28);
  btnReset := AddButton('Reset', @ResetClick);
  btnReset.SetBounds(LeftX + 126, FNextY + 2, 118, 28);
  Inc(FNextY, 36);
  fseBolus := AddFloat('Bolus', 0, 100000, 210, 10, 1, nil);
  btnBolus := AddButton('Bolus response', @BolusClick);
  btnBolus.SetBounds(LeftX, FNextY + 2, 244, 28);
  Inc(FNextY, 38);

  Memo1 := TMemo.Create(Self);
  Memo1.Parent := pnlLeft;
  Memo1.SetBounds(LeftX, FNextY, 244, Max(120, pnlLeft.ClientHeight - FNextY - 8));
  Memo1.Anchors := [akLeft, akTop, akRight, akBottom];
  Memo1.ReadOnly := True;
  Memo1.ScrollBars := ssAutoVertical;
  Memo1.Font.Name := 'Consolas';
  Memo1.Font.Size := 9;

  FPatient := NewPlot(pnlPlots);
  FPatient.Align := alTop;
  FPump := NewPlot(pnlPlots);
  FPump.Align := alClient;
  // the induction doses, as a table (FillDoseTable)
  tsDoses := pcMain.AddTabSheet;
  tsDoses.Caption := 'Induction doses';
  with TLabel.Create(Self) do begin
    Parent := tsDoses;
    Align := alBottom;
    BorderSpacing.Around := 8;
    WordWrap := True;
    Caption := 'Propofol (Eleveld model), BIS control. The dose is the bolus that takes the ' +
      'typical patient''s effect site just to the concentration for the target BIS; fast, ' +
      'medium and slow give it over 45, 60 and 90 s, at no more than 1200 ml/h. On slow the ' +
      'rest is withheld once the measured BIS is a quarter of the way to the target, so less ' +
      'is given. Times are for the typical patient with no measurement noise, read at the ' +
      '10 s pump cycle; the standard patients have a BIS target of 50 and no monitor delay, ' +
      'the first row the settings on the left.';
  end;
  FDoseGrid := TStringGrid.Create(Self);
  FDoseGrid.Parent := tsDoses;
  FDoseGrid.Align := alClient;
  FDoseGrid.BorderSpacing.Around := 8;
  FDoseGrid.FixedCols := 1;
  FDoseGrid.FixedRows := 1;
  FDoseGrid.Options := FDoseGrid.Options - [goEditing] + [goColSizing];
  FillDoseTable;
  FBolus := NewPlot(tsBolus);
  FBolus.Align := alClient;
  FSymbols := NewPlot(tsSymbols);
  FSymbols.Align := alClient;
  pnlPlotsResize(nil);

  FillModels;
  if cbModel.Items.IndexOf(Opt('model', '')) >= 0 then
    cbModel.ItemIndex := cbModel.Items.IndexOf(Opt('model', ''));
  FillVariables;
  if SameText(Opt('var', ''), 'ce') then cbVariable.ItemIndex := cbVariable.Items.Count - 1;
  SetDefaultTargets;
  SetDefaultLaw;
  if SameText(Opt('law', ''), 'gpp') then cbLaw.ItemIndex := 1
  else if SameText(Opt('law', ''), 'pp') then cbLaw.ItemIndex := 0;
  SetDefaultStart;
  SetDefaultInduction;
  if cbLaw.ItemIndex = 1 then cbStart.ItemIndex := 1;
  if SameText(Opt('induct', ''), 'none') then cbInduction.ItemIndex := 0
  else if SameText(Opt('induct', ''), 'fast') then cbInduction.ItemIndex := 1
  else if SameText(Opt('induct', ''), 'medium') then cbInduction.ItemIndex := 2
  else if SameText(Opt('induct', ''), 'slow') then cbInduction.ItemIndex := 3;
  SetDefaultTuning;
  fsePole.Value := EnsureRange(StrToFloatDef(Opt('pole', ''), fsePole.Value), 0, 0.99);
  sePoles.Value := EnsureRange(StrToIntDef(Opt('poles', ''), sePoles.Value), 1, 5);
  fseLambda.Value := EnsureRange(StrToFloatDef(Opt('lambda', ''), fseLambda.Value), 0.9, 1);
  seHorizon.Value := EnsureRange(StrToIntDef(Opt('horizon', ''), seHorizon.Value), 2, MaxHorizon);
  if SameText(Opt('start', ''), 'model') then cbStart.ItemIndex := 1
  else if SameText(Opt('start', ''), 'original') then cbStart.ItemIndex := 0;
  FUpdating := False;

  pcMain.ActivePage := tsControl;
  NewRun;
  DrawSymbols;
end;

procedure TfmMain.FormDestroy(Sender: TObject);
begin
  Timer1.Enabled := False;
  FSim.Free;
end;

procedure TfmMain.FormShow(Sender: TObject);
begin
  if FSnapshot <> '' then Application.QueueAsyncCall(@DoSnapshot, 0);
end;

procedure TfmMain.pnlPlotsResize(Sender: TObject);
begin
  if Assigned(FPatient) then FPatient.Height := (pnlPlots.ClientHeight * 3) div 5;
end;

{ choices }

function TfmMain.SelectedDrug: TDrugs;
begin
  result := TDrugs(Max(0, cbDrug.ItemIndex));
end;

function TfmMain.SelectedModel: TModels;
var
  m: TModels;
begin
  result := Marsh;
  for m := Low(TModels) to High(TModels) do
    if (cbModel.ItemIndex >= 0) and
       (ModelNameStrings[m] = cbModel.Items[cbModel.ItemIndex]) then result := m;
end;

procedure TfmMain.FillModels;
var
  m: TModels;
begin
  cbModel.Items.Clear;
  for m := Low(TModels) to High(TModels) do
    if m in ValidModelsFor(SelectedDrug) then cbModel.Items.Add(ModelNameStrings[m]);
  // the original's choice for propofol; the only or first model otherwise
  cbModel.ItemIndex := Max(0, cbModel.Items.IndexOf('Eleveld'));
end;

procedure TfmMain.FillVariables;
begin
  cbVariable.Items.Clear;
  if SelectedDrug = Propofol then cbVariable.Items.Add('BIS');
  cbVariable.Items.Add('Effect site');
  cbVariable.ItemIndex := 0;
end;

// The original's set points for BIS; a typical effect-site target, held,
// with a little noise, otherwise.
procedure TfmMain.SetDefaultTargets;
var
  T: Double;
begin
  if (SelectedDrug = Propofol) and (cbVariable.ItemIndex = 0) then begin
    fseTarget1.Value := 50;
    fseTarget2.Value := 100;
    fseSwitch.Value := 5000 * Pi / 60;
    fseNoise.Value := 1;
    SetDefaultDoses;
  end else begin
    T := DefaultTarget(SelectedDrug);
    fseTarget1.Value := T;
    fseTarget2.Value := T * 1.5;
    fseSwitch.Value := 30;
    fseNoise.Value := T * 0.01;
    fseBolus.Value := 0;    // NewRun fills these in once the model is known
    fseMaxRate.Value := 0;
  end;
end;

// The estimator starts from the patient's own model for propofol with the
// Eleveld model, and from the original's fixed guess for the rest.
// An induction dose (medium) for propofol with the Eleveld model, where
// it has been measured; the controller alone for the rest.
procedure TfmMain.SetDefaultInduction;
begin
  if (SelectedDrug = Propofol) and (SelectedModel = Eleveld) then cbInduction.ItemIndex := 2
  else cbInduction.ItemIndex := 0;
end;

// One row of the induction-dose table: the typical patient of that
// weight, height, age and sex run three times with no noise, once for
// each induction speed.
procedure TfmMain.DoseRow(ARow: Integer; const AName: string; W, H, Age: Double;
  ASex: TSex; Opiates: Boolean; Target, Delay: Double);
const
  Speeds: array[0..2] of Double = (InductionFast, InductionMedium, InductionSlow);
var
  Sim: TPKPDSim;
  k, i: Integer;
  T60: Double;
begin
  FDoseGrid.Cells[0, ARow] := AName;
  FDoseGrid.Cells[1, ARow] := Format('%.4g', [W]);
  for k := 2 to FDoseGrid.ColCount - 1 do FDoseGrid.Cells[k, ARow] := '-';
  for k := 0 to 2 do
    try
      Sim := TPKPDSim.Create(Propofol, Eleveld, W, H, Age, ASex, cvBIS, 1, Opiates);
      try
        Sim.Target1 := Target;
        Sim.NoiseSD := 0;
        Sim.MaxRate := Sim.DefaultMaxRate;
        Sim.MeasurementDelay := Delay;
        Sim.Controller.ExtraDelay := Min(MaxExtraDelay, Round(Delay / T_Pump));
        Sim.InductionSeconds := Speeds[k];
        Sim.Reset;
        T60 := -1;
        for i := 1 to Round(600 / T_Pump) do begin
          Sim.Step;
          if (T60 < 0) and (Sim.TrueValue <= 60) then T60 := Sim.Time;
        end;
        if k = 0 then FDoseGrid.Cells[2, ARow] := Format('%.1f', [Sim.InductionDoseInUse]);
        FDoseGrid.Cells[3 + k, ARow] := Format('%.2f', [Sim.InductionGiven / W]);
        if T60 >= 0 then FDoseGrid.Cells[6 + k, ARow] := Format('%.0f', [T60])
        else FDoseGrid.Cells[6 + k, ARow] := '> 600';
      finally
        Sim.Free;
      end;
    except
      // a patient the model will not take: the row stays at '-'
    end;
end;

procedure TfmMain.FillDoseTable;
const
  Heads: array[0..8] of string = ('Patient', 'Weight (kg)', 'Dose planned (mg)',
    'Fast (45 s) mg/kg', 'Medium (60 s) mg/kg', 'Slow (90 s) mg/kg',
    'To BIS 60, fast (s)', 'medium (s)', 'slow (s)');
  Names: array[0..7] of string = ('Neonate', '1 year', '8 years', '35 years',
    '35 years, 120 kg', '50 years', '70 years', '80 years');
  Pts: array[0..7, 0..2] of Double = ((3.5, 0.5, 0), (10, 0.76, 1), (26, 1.28, 8),
    (75, 1.75, 35), (120, 1.70, 35), (75, 1.75, 50), (75, 1.75, 70), (75, 1.75, 80));
var
  i: Integer;
begin
  FDoseGrid.ColCount := Length(Heads);
  FDoseGrid.RowCount := Length(Names) + 2;
  for i := 0 to High(Heads) do begin
    FDoseGrid.Cells[i, 0] := Heads[i];
    FDoseGrid.ColWidths[i] := 135;
  end;
  FDoseGrid.ColWidths[0] := 200;
  FDoseGrid.Cells[0, 1] := 'The patient on the left';
  for i := 0 to High(Names) do
    DoseRow(i + 2, Names[i] + ', male', Pts[i, 0], Pts[i, 1], Pts[i, 2], Male, False, 50, 0);
end;

// The table's first row follows the patient, target and monitor delay set
// on the left (propofol with the Eleveld model under BIS control only).
procedure TfmMain.CurrentDoseRow;
var
  k: Integer;
  ASex: TSex;
begin
  if FDoseGrid = nil then Exit;
  if (SelectedDrug = Propofol) and (SelectedModel = Eleveld) and (FSim <> nil) and
     (FSim.Variable = cvBIS) then begin
    if cbSex.ItemIndex = 1 then ASex := Female else ASex := Male;
    DoseRow(1, 'The patient on the left', fseWeight.Value, fseHeight.Value, fseAge.Value,
      ASex, chkOpioids.Checked, fseTarget1.Value, fseMeasDelay.Value);
  end else begin
    FDoseGrid.Cells[0, 1] := 'The patient on the left';
    FDoseGrid.Cells[1, 1] := Format('%.4g', [fseWeight.Value]);
    for k := 2 to FDoseGrid.ColCount - 1 do FDoseGrid.Cells[k, 1] := 'n/a';
  end;
end;

procedure TfmMain.SetDefaultStart;
begin
  if (SelectedDrug = Propofol) and (SelectedModel = Eleveld) then cbStart.ItemIndex := 1
  else cbStart.ItemIndex := 0;
end;

// The predictive law for propofol with the Eleveld model, the original's
// pole placement for the rest.
procedure TfmMain.SetDefaultLaw;
begin
  if (SelectedDrug = Propofol) and (SelectedModel = Eleveld) then cbLaw.ItemIndex := 1
  else cbLaw.ItemIndex := 0;
end;

// The bolus and the pump's limit. For BIS the bolus is the original's
// 210 mg, which was for 75 kg, in proportion to the weight; the rest are
// set to 0, which NewRun fills in once the model is known.
procedure TfmMain.SetDefaultDoses;
begin
  if (SelectedDrug = Propofol) and (cbVariable.Items[cbVariable.ItemIndex] = 'BIS') then begin
    fseBolus.Value := 210 / 75 * fseWeight.Value;
    fseMaxRate.Value := 0;
  end else begin
    fseBolus.Value := 0;
    fseMaxRate.Value := 0;
  end;
end;

// Lambda, the pole and how many poles go there: the tuned values for
// propofol (Eleveld) under effect-site control, the original's otherwise
// (see the tuning note in uPKPDSim.pas).
procedure TfmMain.SetDefaultTuning;
begin
  if cbLaw.ItemIndex = 1 then begin
    // the predictive law's settings: a slower pole and a longer horizon
    // for BIS (uPKPDSim.pas, the note on old age)
    fseLambda.Value := 0.999;
    sePoles.Value := PredictivePoleCount;
    if cbVariable.Items[cbVariable.ItemIndex] = 'BIS' then begin
      fsePole.Value := PredictiveBISPole;
      seHorizon.Value := PredictiveBISHorizon;
    end else begin
      fsePole.Value := PredictivePole;
      seHorizon.Value := 12;
    end;
  end
  else if (SelectedDrug = Propofol) and (SelectedModel = Eleveld) and
     (cbVariable.Items[cbVariable.ItemIndex] <> 'BIS') then begin
    fseLambda.Value := TunedLambda;
    fsePole.Value := TunedPole;
    sePoles.Value := TunedPoleCount;
  end else begin
    fseLambda.Value := 0.999;
    fsePole.Value := 0.7;
    sePoles.Value := 1;
  end;
end;

// Changing the law starts a new run with that law's settings. The
// predictive law also turns the estimator's start to the patient's model,
// which it needs for BIS control (uRLSControl.pas); it can be turned back.
procedure TfmMain.LawChanged(Sender: TObject);
begin
  if FUpdating then Exit;
  FUpdating := True;
  try
    if cbLaw.ItemIndex = 1 then cbStart.ItemIndex := 1 else SetDefaultStart;
    SetDefaultTuning;
  finally
    FUpdating := False;
  end;
  NewRun;
end;

procedure TfmMain.DrugChanged(Sender: TObject);
begin
  if FUpdating then Exit;
  FUpdating := True;
  try
    FillModels;
    FillVariables;
    SetDefaultTargets;
    SetDefaultLaw;
    SetDefaultStart;
    SetDefaultInduction;
    if cbLaw.ItemIndex = 1 then cbStart.ItemIndex := 1;
    SetDefaultTuning;
  finally
    FUpdating := False;
  end;
  NewRun;
end;

procedure TfmMain.RunChanged(Sender: TObject);
begin
  if FUpdating then Exit;
  if (Sender = cbVariable) or (Sender = cbModel) or (Sender = fseWeight) or
     (Sender = fseHeight) or (Sender = fseAge) or (Sender = cbSex) or
     (Sender = chkOpioids) then begin
    FUpdating := True;
    try
      if Sender = cbVariable then begin
        SetDefaultTargets;
        SetDefaultTuning;
      end
      else if Sender = cbModel then begin
        SetDefaultLaw;
        SetDefaultStart;
        SetDefaultInduction;
        if cbLaw.ItemIndex = 1 then cbStart.ItemIndex := 1;
        SetDefaultTuning;
        SetDefaultDoses;
      end
      else SetDefaultDoses;   // the patient: a new bolus and pump limit
    finally
      FUpdating := False;
    end;
  end;
  NewRun;
end;

// The controller is told of the monitor's delay, to the nearest pump
// cycle; "Model delay" can then be changed to see what a wrong figure does.
procedure TfmMain.MeasDelayChanged(Sender: TObject);
begin
  seDelay.Value := Min(MaxExtraDelay, Round(fseMeasDelay.Value / T_Pump));
  SettingChanged(Sender);
end;

procedure TfmMain.SettingChanged(Sender: TObject);
begin
  if FUpdating then Exit;
  ApplySettings;
  ShowStatus;
end;

procedure TfmMain.ScrollChanged(Sender: TObject);
var
  Mode: TVMPlotScrollMode;
begin
  case cbScroll.ItemIndex of
    1: Mode := psmFinite;
    2: Mode := psmRepeat;
  else
    Mode := psmInfinite;
  end;
  FPatient.XScrollMode := Mode;
  FPump.XScrollMode := Mode;
end;

procedure TfmMain.StartClick(Sender: TObject);
begin
  Timer1.Enabled := not Timer1.Enabled;
  if Timer1.Enabled then btnStart.Caption := 'Stop' else btnStart.Caption := 'Start';
end;

procedure TfmMain.ResetClick(Sender: TObject);
begin
  NewRun;
end;

procedure TfmMain.BolusClick(Sender: TObject);
begin
  DrawBolus;
  pcMain.ActivePage := tsBolus;
end;

{ the run }

procedure TfmMain.ApplySettings;
begin
  if FSim = nil then Exit;
  FSim.Target1 := fseTarget1.Value;
  FSim.Target2 := fseTarget2.Value;
  FSim.SwitchMinutes := fseSwitch.Value;
  FSim.NoiseSD := fseNoise.Value;
  FSim.MaxRate := fseMaxRate.Value;
  FSim.Controller.Pole := fsePole.Value;
  FSim.Controller.Lambda := fseLambda.Value;
  FSim.Controller.PoleCount := sePoles.Value;
  if cbLaw.ItemIndex = 1 then FSim.Controller.Law := clPredictive
  else FSim.Controller.Law := clPolePlacement;
  FSim.Controller.Horizon := seHorizon.Value;
  FSim.Controller.ControlWeight := fseMoveWeight.Value;
  FSim.Controller.CancelTolerance := fseCancel.Value;
  FSim.MeasurementDelay := fseMeasDelay.Value;
  FSim.Estimator := TEstimatorChoice(cbEstimator.ItemIndex);
  case cbInduction.ItemIndex of
    1: FSim.InductionSeconds := InductionFast;
    2: FSim.InductionSeconds := InductionMedium;
    3: FSim.InductionSeconds := InductionSlow;
  else
    FSim.InductionSeconds := 0;
  end;
  FSim.Controller.ExtraDelay := seDelay.Value;
end;

// A new patient, model and controller from the controls, and empty charts.
procedure TfmMain.NewRun;
var
  Variable: TControlledVar;
  Sex: TSex;
  Old: TPKPDSim;
begin
  Timer1.Enabled := False;
  btnStart.Caption := 'Start';
  if (SelectedDrug = Propofol) and (cbVariable.ItemIndex = 0) then Variable := cvBIS
  else Variable := cvEffectSite;
  if cbSex.ItemIndex = 1 then Sex := Female else Sex := Male;
  Old := FSim;
  try
    FSim := TPKPDSim.Create(SelectedDrug, SelectedModel, fseWeight.Value,
      fseHeight.Value, fseAge.Value, Sex, Variable, FSeed, chkOpioids.Checked);
  except
    on E: Exception do begin
      FSim := Old;
      Memo1.Lines.Text := 'This combination cannot be modelled: ' + E.Message;
      Exit;
    end;
  end;
  Old.Free;
  if fseVariability.Value > 0 then
    FSim.SetVariability(fseVariability.Value, fseVariability.Value, sePatient.Value);
  if fseBolus.Value = 0 then
    // enough to take the plasma to three times the target at once
    fseBolus.Value := 3 * fseTarget1.Value * FSim.Model.fModelParams.V1;
  // --measdelay=model and --delay=auto need the patient, so are read here
  if SameText(Opt('measdelay', ''), 'model') and not FDelayOptDone then
    fseMeasDelay.Value := Min(300, FSim.ModelBISDelay)
  else if not FDelayOptDone then
    fseMeasDelay.Value := EnsureRange(StrToFloatDef(Opt('measdelay', ''), 0), 0, 300);
  if not FDelayOptDone then begin
    if SameText(Opt('delay', 'auto'), 'auto') then
      seDelay.Value := Min(MaxExtraDelay, Round(fseMeasDelay.Value / T_Pump))
    else seDelay.Value := EnsureRange(StrToIntDef(Opt('delay', ''), 0), 0, MaxExtraDelay);
    FDelayOptDone := True;
  end;
  ApplySettings;
  if fseMaxRate.Value = 0 then
    // eight times what holds the deepest target (TPKPDSim.DefaultMaxRate)
    fseMaxRate.Value := FSim.DefaultMaxRate;
  ApplySettings;
  FSim.StartFromModel := cbStart.ItemIndex = 1;
  FSim.Reset;
  SetupPlots;
  ShowStatus;
  DrawBolus;
  CurrentDoseRow;
end;

procedure TfmMain.SetupPlots;
var
  CMax: Double;
begin
  // --- Patient ---
  FPatient.ClearSeries;
  FPatient.Title := Format('%s (%s): %.4g kg, %.2f m, %.4g y, %s',
    [FSim.Model.fModelParams.DrugName, FSim.Model.fModelParams.ModelName,
     fseWeight.Value, fseHeight.Value, fseAge.Value, cbSex.Text]);
  FPatient.XAxisTitle := 'Time (h:min)';
  FPatient.XAxisFormat := pxfHM;
  FPatient.SetXAxis(0, XSpan, XInterval);
  FPatient.YAxisTitle := 'Concentration (' + FSim.ConcUnits + ')';
  FPatient.LegendCorner := lcTopRight;
  if FSim.Variable = cvBIS then begin
    // the original's axes: concentrations 0 to 10 on the left, BIS on the
    // right (0 to 200 there; 0 to 100 here, which is all a BIS can be)
    FPatient.SetY1Axis(0, 10, 2);
    FPatient.SetY2Axis(0, 100, 20);
    FPatient.Y2AxisTitle := 'BIS';
    FPatient.NewLine(plsSolid, 2.0, clBlue, pyaY1, 'Plasma');
    FPatient.NewLine(plsSolid, 2.0, clRed, pyaY1, 'Effect site');
    FPatient.NewLine(plsDash, 1.5, clGreen, pyaY2, 'Target BIS');
    FPatient.NewLine(plsSolid, 1.0, clBlack, pyaY2, 'BIS (measured)');
  end else begin
    CMax := NiceCeil(2.5 * Max(fseTarget1.Value, fseTarget2.Value));
    FPatient.SetY1Axis(0, CMax, CMax / 5);
    FPatient.AutoY2Axis;
    FPatient.Y2AxisTitle := '';
    FPatient.NewLine(plsSolid, 2.0, clBlue, pyaY1, 'Plasma');
    FPatient.NewLine(plsSolid, 2.0, clRed, pyaY1, 'Effect site');
    FPatient.NewLine(plsDash, 1.5, clGreen, pyaY1, 'Target');
    FPatient.NewLine(plsSolid, 1.0, clBlack, pyaY1, 'Effect site (measured)');
  end;

  // --- Pump ---
  FPump.ClearSeries;
  FPump.Title := '';
  FPump.XAxisTitle := 'Time (h:min)';
  FPump.XAxisFormat := pxfHM;
  FPump.SetXAxis(0, XSpan, XInterval);
  FPump.YAxisTitle := 'Infusion rate (ml/h)';
  FPump.Y2AxisTitle := 'Total dose (' + FSim.DoseUnits + ')';
  FPump.LegendCorner := lcTopLeft;
  FPump.NewLine(plsSolid, 1.5, clPurple, pyaY1, 'Infusion rate');
  FPump.NewLine(plsSolid, 2.0, clTeal, pyaY2, 'Total dose');
  ScrollChanged(nil);
end;

// One point on each line for the cycle just run - the original's five
// AddXY calls.
procedure TfmMain.PlotStep;
var
  t: Double;
begin
  t := FSim.Time;
  FPatient.NewPoint(t, FSim.Cp, 0);
  FPatient.NewPoint(t, FSim.Ce, 1);
  FPatient.NewPoint(t, FSim.SetPoint, 2);
  FPatient.NewPoint(t, FSim.Measured, 3);
  FPump.NewPoint(t, FSim.Infusion, 0);
  FPump.NewPoint(t, FSim.TotalDose, 1);
end;

procedure TfmMain.Timer1Timer(Sender: TObject);
var
  i: Integer;
begin
  if FSim = nil then Exit;
  for i := 1 to seSpeed.Value do begin
    FSim.Step;
    PlotStep;
  end;
  ShowStatus;
end;

procedure TfmMain.ShowStatus;
var
  L: TStrings;
  i, Secs: Integer;
begin
  if FSim = nil then Exit;
  L := Memo1.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    Secs := Round(FSim.Time);
    L.Add(Format('Time        %.2d:%.2d:%.2d', [Secs div 3600, (Secs div 60) mod 60, Secs mod 60]));
    L.Add(Format('Set point   %.3g', [FSim.SetPoint]));
    L.Add(Format('Measured    %.4g', [FSim.Measured]));
    if FSim.Variable = cvBIS then
      L.Add(Format('BIS         %.4g', [FSim.BIS]));
    L.Add(Format('Plasma      %.4g %s', [FSim.Cp, FSim.ConcUnits]));
    L.Add(Format('Effect site %.4g %s', [FSim.Ce, FSim.ConcUnits]));
    L.Add(Format('Infusion    %.1f ml/h', [FSim.Infusion]));
    L.Add(Format('Volume      %.1f ml', [FSim.VolumeGiven]));
    L.Add(Format('Total dose  %.4g %s', [FSim.TotalDose, FSim.DoseUnits]));
    L.Add(Format('Infusate    %.4g %s/ml', [FSim.Model.fModelParams.Concentration, FSim.DoseUnits]));
    L.Add('');
    if FSim.Controller.Law = clPredictive then L.Add('Law         predictive')
    else L.Add('Law         pole placement');
    if FSim.StartFromModel then L.Add('Estimator (from the model)')
    else L.Add('Estimator (original guess)');
    L.Add(Format('Lambda      %.4f', [FSim.Controller.Lambda]));
    L.Add(Format('Model error %.3g', [FSim.Controller.Epsilon]));
    if FSim.Controller.Tuned then L.Add('Tuned       yes') else L.Add('Tuned       no');
    for i := 0 to Na - 1 do
      L.Add(Format('a%d  %9.5f', [i + 1, -FSim.Controller.Theta[i]]));
    for i := Na to NumParams - 1 do
      L.Add(Format('b%d  %9.2e', [i - Na + 1, FSim.Controller.Theta[i]]));
  finally
    L.EndUpdate;
  end;
end;

// The original's Execute button: the analytic response to a bolus.
procedure TfmMain.DrawBolus;
const
  Minutes = 20;
  Names: array[0..3] of string = ('Plasma', 'Compartment 2', 'Compartment 3', 'Effect site');
  Colours: array[0..3] of TColor = (clBlue, clOlive, clGray, clRed);
var
  Res, T, B: TVMobj;
  Rows: array[0..3] of TVMobj;
  i, N: Integer;
begin
  if (FSim = nil) or (fseBolus.Value <= 0) then Exit;
  // row 0 is the time (min); rows 1 to 4 the state C1, A2/V1, A3/V1, Ce
  Res := FSim.Model.Analytic_initBolus_solve(fseBolus.Value, Minutes, T_Pump);
  N := Res.Cols;
  T := SubMatrix(Res, 0, 0, 1, N);
  for i := 0 to 3 do Rows[i] := SubMatrix(Res, i + 1, 0, 1, N);

  FBolus.ClearSeries;
  FBolus.Title := Format('%s (%s): %.4g %s bolus',
    [FSim.Model.fModelParams.DrugName, FSim.Model.fModelParams.ModelName,
     fseBolus.Value, FSim.DoseUnits]);
  FBolus.XAxisTitle := 'Time (min)';
  FBolus.YAxisTitle := 'Amount / V1 (' + FSim.ConcUnits + ')';
  FBolus.Y2AxisTitle := '';
  for i := 0 to 4 do FBolus.Series[i].Axis := pyaY1;
  FBolus.SetSeriesStyle(4, clBlack, 1.0, plsSolid, '');
  for i := 0 to 3 do FBolus.SetSeriesStyle(i, Colours[i], 2.0, plsSolid, Names[i]);
  FBolus.SetData(T, [Rows[0], Rows[1], Rows[2], Rows[3]]);
  if FSim.Model.fDrug = Propofol then begin
    B := TVMobj.Create(1, N);
    for i := 0 to N - 1 do B[0, i] := FSim.Model.BIS(Rows[3][0, i]);
    FBolus.Series[4].Axis := pyaY2;
    FBolus.SetSeriesStyle(4, clBlack, 1.5, plsDash, 'BIS');
    FBolus.SetY2Axis(0, 100, 20);
    FBolus.Y2AxisTitle := 'BIS';
    FBolus.SetSeriesData(4, T, B);
  end else
    FBolus.AutoY2Axis;
end;

// A made-up half hour of an anaesthetic record, to show the chart symbols
// and the other TPolygraf features the simulation itself has no use for.
procedure TfmMain.DrawSymbols;
var
  i, Line: Integer;
  t, Sys, Dia: Double;
begin
  FSymbols.ClearSeries;
  FSymbols.ClearPressures;
  FSymbols.Title := 'Chart symbols: an invented anaesthetic record';
  FSymbols.XAxisTitle := 'Time (h:min)';
  FSymbols.XAxisFormat := pxfHM;
  FSymbols.SetXAxis(-300, 1800, 300);
  FSymbols.SetY1Axis(-20, 200, 20);
  FSymbols.YAxisTitle := 'Pressure (mmHg), pulse (/min)';
  FSymbols.SetY2Axis(0, 10, 2);
  FSymbols.Y2AxisTitle := 'End-tidal sevoflurane (%)';
  FSymbols.ZeroXAxis := True;      // the time axis on the 0 mmHg line
  FSymbols.LegendCorner := lcTopLeft;
  Line := FSymbols.NewLine(plsSolid, 2.0, clPurple, pyaY2, 'Sevoflurane');
  for i := 0 to 6 do begin
    t := i * 300;
    Sys := 135 - 35 * (1 - Exp(-i / 1.5)) + 6 * Sin(i * 2.1);
    Dia := 82 - 22 * (1 - Exp(-i / 1.5)) + 4 * Sin(i * 1.7);
    FSymbols.PlotPressure(t, Sys, ppkSystolic);
    FSymbols.PlotPressure(t, Dia, ppkDiastolic);
    FSymbols.PlotPressure(t, Dia + (Sys - Dia) / 3, ppkMean);
    FSymbols.PlotPressure(t, 78 - 14 * (1 - Exp(-i / 2)), ppkPulse);
    FSymbols.PlotPressure(t, 8 + Sin(i), ppkCVP, i = 0);
    FSymbols.NewPoint(t, 2.2 * (1 - Exp(-i / 1.2)), Line);
  end;
end;

// --snapshot: the run all at once, each chart to a PNG, then out.
procedure TfmMain.DoSnapshot(Data: PtrInt);
var
  i, Steps: Integer;
  OK: Boolean;
begin
  Steps := Round(StrToFloatDef(Opt('minutes', '120'), 120) * 60 / T_Pump);
  for i := 1 to Steps do begin
    FSim.Step;
    PlotStep;
  end;
  ShowStatus;
  Application.ProcessMessages;
  OK := FPatient.SaveToPNG(FSnapshot + '_patient.png');
  OK := FPump.SaveToPNG(FSnapshot + '_pump.png') and OK;
  pcMain.ActivePage := tsBolus;       // a GL control has no context until shown
  Application.ProcessMessages;
  OK := FBolus.SaveToPNG(FSnapshot + '_bolus.png') and OK;
  pcMain.ActivePage := tsSymbols;
  Application.ProcessMessages;
  OK := FSymbols.SaveToPNG(FSnapshot + '_symbols.png') and OK;
  try
    Memo1.Lines.SaveToFile(FSnapshot + '.txt');
  FDoseGrid.SaveToCSVFile(FSnapshot + '_doses.csv');
    WriteLn(Memo1.Lines.Text);
    if not OK then WriteLn('A chart could not be saved');
  except
    // no standard output in a GUI-subsystem build
  end;
  Application.Terminate;
end;

end.
