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

unit ustoneriskmain;

{*******************************************************************************

     Main form for the StoneRisk demo: the risk of ureteroscopy and laser
     for a kidney or ureteric stone under general anaesthesia, set against
     the risk of leaving the stone. NOT A VALIDATED CLINICAL TOOL: see
     ustoneriskmodel.pas, which holds every figure and its source.

     The controls are created in code (FormCreate), down a scroll box on
     the left: the patient, the stone and its history, and the operation.
     On the right, two TVMPlot2D plots follow both strategies over the
     chosen number of years - the chance of sepsis and the chance of
     death - above a memo with the breakdown. A second tab lists the
     evidence and the assumptions.

     DemoNotice ("DEMO APP ONLY - NOT FOR CLINICAL USE") is shown four
     ways, so no view of the program lacks it: a red banner across the top
     and bottom of the window (above and below every other control), the
     window's title, a label in the middle of each plot (a plain label
     would be hidden on macOS: native and OpenGL views draw over sibling
     LCL graphics), and the first line of the report and the evidence tab,
     so it goes with any text copied out.

     --snapshot=<prefix> saves <prefix>_sepsis.png, <prefix>_death.png and
     <prefix>_window.bmp, prints the memo and exits. --preset=<0..3>
     chooses an example patient first.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, ExtCtrls,
  StdCtrls, Spin, ComCtrls,
  newVM, uVMPlot2D, ustoneriskmodel;

type

  { TForm1 }

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FInputs: TScrollBox;
    FPages: TPageControl;
    FPlotPanel: TPanel;
    FPlotSepsis, FPlotDeath: TVMPlot2D;
    FMemo, FEvidence: TMemo;
    FY: Integer;
    FReady: Boolean;
    FSnapshot: string;
    seAge, seHeight, seWeight, seSize, seMinutes, seHorizon: TSpinEdit;
    cbSex, cbASA, cbDiabetes, cbIHD, cbValve, cbHistory, cbSite, cbStent,
      cbUrine, cbProc, cbUrgency, cbPreset: TComboBox;
    ckHF, ckStroke, ckCKD, ckObstructed: TCheckBox;
    lblBMI: TLabel;
    procedure AddHeading(const ACaption: string);
    procedure AddBanner(AAlign: TAlign);
    function AddCombo(const ACaption: string; const AItems: array of string;
      ADefault: Integer): TComboBox;
    function AddSpin(const ACaption: string; AMin, AMax, AValue: Integer): TSpinEdit;
    function AddCheck(const ACaption: string): TCheckBox;
    procedure ControlChange(Sender: TObject);
    procedure PresetChange(Sender: TObject);
    procedure PlotPanelResize(Sender: TObject);
    procedure ApplyPreset(N: Integer);
    function ReadInput: TStoneInput;
    procedure Recalculate;
    procedure PlotKind(APlot: TVMPlot2D; const Inp: TStoneInput;
      const R: TStoneResult; Kind: Integer; BreakEven: Double);
    procedure WriteMemo(const Inp: TStoneInput; const R: TStoneResult);
    procedure DoSnapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  LabelLeft = 10;
  ControlLeft = 178;
  ControlWidth = 250;
  RowPitch = 31;
  ColourLeave = TColor($002020D0);     // red
  ColourOperate = TColor($00C06000);   // blue
  DemoNotice = 'DEMO APP ONLY - NOT FOR CLINICAL USE';
  ColourNotice = TColor($004040E0);    // the plot watermark: a lighter red

{ A probability as a percentage with sensible digits, and as 1 in N. }
function Pct(P: Double): string;
begin
  if P >= 0.0995 then
    Result := FormatFloat('0.0', 100 * P) + ' %'
  else if P >= 0.00095 then
    Result := FormatFloat('0.00', 100 * P) + ' %'
  else
    Result := FormatFloat('0.000', 100 * P) + ' %';
end;

function OneIn(P: Double): string;
begin
  if P <= 0 then
    Result := ''
  else if P >= 0.5 then
    Result := ''
  else
    Result := '1 in ' + IntToStr(Round(1.0 / P));
end;

{ TForm1 }

procedure TForm1.AddBanner(AAlign: TAlign);
{ A red strip carrying DemoNotice, across the whole window (see the header). }
var
  B: TPanel;
begin
  B := TPanel.Create(Self);
  B.Parent := Self;
  B.Align := AAlign;
  B.Height := 34;
  B.BevelOuter := bvNone;
  B.ParentBackground := False;
  B.Color := clRed;
  B.Font.Color := clWhite;
  B.Font.Style := [fsBold];
  B.Font.Size := 16;
  B.Caption := DemoNotice;
end;

procedure TForm1.AddHeading(const ACaption: string);
var
  L: TLabel;
begin
  Inc(FY, 6);
  L := TLabel.Create(Self);
  L.Parent := FInputs;
  L.SetBounds(LabelLeft, FY, 400, 18);
  L.Caption := ACaption;
  L.Font.Style := [fsBold];
  Inc(FY, 24);
end;

function TForm1.AddCombo(const ACaption: string; const AItems: array of string;
  ADefault: Integer): TComboBox;
var
  L: TLabel;
  i: Integer;
begin
  L := TLabel.Create(Self);
  L.Parent := FInputs;
  L.SetBounds(LabelLeft, FY + 5, ControlLeft - LabelLeft - 4, 18);
  L.Caption := ACaption;
  Result := TComboBox.Create(Self);
  Result.Parent := FInputs;
  Result.SetBounds(ControlLeft, FY, ControlWidth, 27);
  Result.Style := csDropDownList;
  for i := 0 to High(AItems) do
    Result.Items.Add(AItems[i]);
  Result.ItemIndex := ADefault;
  Result.OnChange := @ControlChange;
  Inc(FY, RowPitch);
end;

function TForm1.AddSpin(const ACaption: string; AMin, AMax, AValue: Integer): TSpinEdit;
var
  L: TLabel;
begin
  L := TLabel.Create(Self);
  L.Parent := FInputs;
  L.SetBounds(LabelLeft, FY + 5, ControlLeft - LabelLeft - 4, 18);
  L.Caption := ACaption;
  Result := TSpinEdit.Create(Self);
  Result.Parent := FInputs;
  Result.SetBounds(ControlLeft, FY, 90, 27);
  Result.MinValue := AMin;
  Result.MaxValue := AMax;
  Result.Value := AValue;
  Result.OnChange := @ControlChange;
  Inc(FY, RowPitch);
end;

function TForm1.AddCheck(const ACaption: string): TCheckBox;
begin
  Result := TCheckBox.Create(Self);
  Result.Parent := FInputs;
  Result.SetBounds(LabelLeft, FY, ControlLeft + ControlWidth - LabelLeft, 22);
  Result.Caption := ACaption;
  Result.OnChange := @ControlChange;
  Inc(FY, 26);
end;

procedure TForm1.FormCreate(Sender: TObject);
var
  i: Integer;
  Arg: string;
  Tab: TTabSheet;
  Preset: Integer;
begin
  FReady := False;

  Caption := DemoNotice + ' - ' + Caption;
  AddBanner(alTop);
  AddBanner(alBottom);

  FInputs := TScrollBox.Create(Self);
  FInputs.Parent := Self;
  FInputs.Align := alLeft;
  FInputs.Width := 460;
  FInputs.BorderStyle := bsNone;

  FY := 6;
  cbPreset := AddCombo('Example', ['Colic, 8 mm ureteric, fit',
    'Symptomless 6 mm kidney stone',
    'Critical care sepsis, stented',
    '22 mm stone, aortic stenosis'], 0);
  cbPreset.OnChange := @PresetChange;

  AddHeading('The patient');
  seAge := AddSpin('Age (years)', 16, 100, 60);
  cbSex := AddCombo('Sex', ['Male', 'Female'], 0);
  seHeight := AddSpin('Height (cm)', 120, 220, 172);
  seWeight := AddSpin('Weight (kg)', 30, 250, 80);
  lblBMI := TLabel.Create(Self);
  lblBMI.Parent := FInputs;
  lblBMI.SetBounds(ControlLeft + 100, FY - RowPitch + 5, 160, 18);
  cbASA := AddCombo('ASA grade', ['1  healthy', '2  mild systemic disease',
    '3  severe systemic disease', '4  constant threat to life'], 0);
  cbDiabetes := AddCombo('Diabetes', ['None', 'Diet or tablets', 'Insulin'], 0);
  cbIHD := AddCombo('Ischaemic heart disease', ['None', 'Stable (angina, old MI, stents)',
    'Event or stent within 3 months'], 0);
  cbValve := AddCombo('Valve disease', ['None', 'Mild or moderate',
    'Severe, not aortic stenosis', 'Severe aortic stenosis'], 0);
  ckHF := AddCheck('Heart failure');
  ckStroke := AddCheck('Stroke or TIA');
  ckCKD := AddCheck('Creatinine over 177 umol/l');

  AddHeading('The stone and its history');
  cbHistory := AddCombo('Worst episode so far', ['Incidental finding, no symptoms',
    'Pain (colic), no infection', 'Repeated colic or admissions',
    'Urinary infection with the stone', 'Urosepsis: admitted, IV antibiotics',
    'Urosepsis: inotropes, critical care'], 1);
  cbSite := AddCombo('Where', ['Kidney', 'Ureter'], 1);
  seSize := AddSpin('Size (mm)', 1, 60, 8);
  ckObstructed := AddCheck('Obstructed (hydronephrosis)');
  cbStent := AddCombo('Stent in now', ['No', 'Yes, under 1 month', 'Yes, 1-2 months',
    'Yes, 2-3 months', 'Yes, over 3 months'], 0);
  cbUrine := AddCombo('Pre-operative urine', ['Culture negative',
    'Positive, treated', 'Positive, not treated', 'Not known'], 0);

  AddHeading('The operation');
  cbProc := AddCombo('Procedure', ['Ureteroscopy + laser', 'Ureteroscopy + laser + stent',
    'Stent insertion only (staged)'], 0);
  seMinutes := AddSpin('Operating time (min)', 10, 240, 45);
  cbUrgency := AddCombo('Urgency', ['Elective', 'Expedited (days)', 'Urgent (hours)'], 0);
  seHorizon := AddSpin('Follow for (years)', 1, 10, 2);

  FPages := TPageControl.Create(Self);
  FPages.Parent := Self;
  FPages.Align := alClient;

  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Assessment';
  FPlotPanel := TPanel.Create(Self);
  FPlotPanel.Parent := Tab;
  FPlotPanel.Align := alTop;
  FPlotPanel.Height := 360;
  FPlotPanel.BevelOuter := bvNone;
  FPlotPanel.OnResize := @PlotPanelResize;
  FPlotSepsis := TVMPlot2D.Create(Self);
  FPlotSepsis.Parent := FPlotPanel;
  FPlotSepsis.Align := alLeft;
  FPlotDeath := TVMPlot2D.Create(Self);
  FPlotDeath.Parent := FPlotPanel;
  FPlotDeath.Align := alClient;
  FMemo := TMemo.Create(Self);
  FMemo.Parent := Tab;
  FMemo.Align := alClient;
  FMemo.ReadOnly := True;
  FMemo.ScrollBars := ssAutoVertical;
  FMemo.WordWrap := True;
  FMemo.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};

  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Evidence and assumptions';
  FEvidence := TMemo.Create(Self);
  FEvidence.Parent := Tab;
  FEvidence.Align := alClient;
  FEvidence.ReadOnly := True;
  FEvidence.ScrollBars := ssAutoBoth;
  FEvidence.WordWrap := False;
  FEvidence.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  FEvidence.Lines.Add(DemoNotice);
  FEvidence.Lines.Add('');
  for i := 0 to High(EvidenceText) do
    FEvidence.Lines.Add(EvidenceText[i]);

  FSnapshot := '';
  Preset := 0;
  for i := 1 to ParamCount do
  begin
    Arg := ParamStr(i);
    if Pos('--snapshot=', Arg) = 1 then
      FSnapshot := Copy(Arg, 12, MaxInt)
    else if Pos('--preset=', Arg) = 1 then
      Preset := EnsureRange(StrToIntDef(Copy(Arg, 10, MaxInt), 0), 0, 3);
  end;
  cbPreset.ItemIndex := Preset;
  ApplyPreset(Preset);
  FReady := True;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  PlotPanelResize(nil);
  Recalculate;
  if FSnapshot <> '' then
    Application.QueueAsyncCall(@DoSnapshot, 0);
end;

procedure TForm1.PlotPanelResize(Sender: TObject);
begin
  if FPlotSepsis <> nil then
    FPlotSepsis.Width := FPlotPanel.ClientWidth div 2;
end;

procedure TForm1.ControlChange(Sender: TObject);
begin
  if FReady then
    Recalculate;
end;

procedure TForm1.PresetChange(Sender: TObject);
begin
  if not FReady then
    Exit;
  FReady := False;
  ApplyPreset(cbPreset.ItemIndex);
  FReady := True;
  Recalculate;
end;

procedure TForm1.ApplyPreset(N: Integer);

  procedure SetAll(Age, Sex, Height, Weight, ASA, DM, IHD, Valve: Integer;
    HF, Stroke, CKD: Boolean; Hist, Site, Size: Integer; Obstr: Boolean;
    Stent, Urine, Proc, Minutes: Integer);
  begin
    seAge.Value := Age;
    cbSex.ItemIndex := Sex;
    seHeight.Value := Height;
    seWeight.Value := Weight;
    cbASA.ItemIndex := ASA - 1;
    cbDiabetes.ItemIndex := DM;
    cbIHD.ItemIndex := IHD;
    cbValve.ItemIndex := Valve;
    ckHF.Checked := HF;
    ckStroke.Checked := Stroke;
    ckCKD.Checked := CKD;
    cbHistory.ItemIndex := Hist;
    cbSite.ItemIndex := Site;
    seSize.Value := Size;
    ckObstructed.Checked := Obstr;
    cbStent.ItemIndex := Stent;
    cbUrine.ItemIndex := Urine;
    cbProc.ItemIndex := Proc;
    seMinutes.Value := Minutes;
    cbUrgency.ItemIndex := 0;
  end;

begin
  case N of
    1: SetAll(45, 0, 178, 78, 1, 0, 0, 0, False, False, False, 0, 0, 6, False, 0, 0, 0, 40);
    2: SetAll(78, 1, 160, 97, 3, 2, 1, 0, False, False, False, 5, 1, 9, True, 3, 1, 1, 60);
    3: SetAll(70, 0, 175, 86, 4, 0, 0, 3, False, False, False, 3, 0, 22, False, 0, 1, 1, 100);
  else
    SetAll(60, 0, 172, 80, 1, 0, 0, 0, False, False, False, 1, 1, 8, True, 0, 0, 0, 45);
  end;
end;

function TForm1.ReadInput: TStoneInput;
var
  H: Double;
begin
  Result := Default(TStoneInput);
  Result.Age := seAge.Value;
  Result.Female := cbSex.ItemIndex = 1;
  H := seHeight.Value / 100.0;
  Result.BMI := seWeight.Value / (H * H);
  Result.ASA := cbASA.ItemIndex + 1;
  Result.Diabetes := TDiabetes(cbDiabetes.ItemIndex);
  Result.IHD := TIHD(cbIHD.ItemIndex);
  Result.Valve := TValve(cbValve.ItemIndex);
  Result.HeartFailure := ckHF.Checked;
  Result.Stroke := ckStroke.Checked;
  Result.CKD := ckCKD.Checked;
  Result.History := TStoneHistory(cbHistory.ItemIndex);
  Result.Site := TStoneSite(cbSite.ItemIndex);
  Result.SizeMM := seSize.Value;
  Result.Obstructed := ckObstructed.Checked;
  Result.Stent := TStentState(cbStent.ItemIndex);
  Result.Urine := TUrine(cbUrine.ItemIndex);
  Result.Proc := TProcedure(cbProc.ItemIndex);
  Result.OpMinutes := seMinutes.Value;
  Result.Urgency := TUrgency(cbUrgency.ItemIndex);
  Result.HorizonYears := seHorizon.Value;
end;

procedure TForm1.Recalculate;
var
  Inp: TStoneInput;
  R: TStoneResult;
begin
  Inp := ReadInput;
  R := AssessStone(Inp);
  lblBMI.Caption := Format('BMI %.1f; implies ASA %d+', [Inp.BMI, R.ImpliedASA]);
  PlotKind(FPlotSepsis, Inp, R, 0, R.BreakEvenSepsis);
  PlotKind(FPlotDeath, Inp, R, 2, R.BreakEvenDeath);
  WriteMemo(Inp, R);
end;

procedure TForm1.PlotKind(APlot: TVMPlot2D; const Inp: TStoneInput;
  const R: TStoneResult; Kind: Integer; BreakEven: Double);
const
  N = 201;
var
  X, YL, YO: TVMobj;
  i: Integer;
  T: Double;
  OpName: string;
begin
  X := TVMobj.Create(1, N);
  YL := TVMobj.Create(1, N);
  YO := TVMobj.Create(1, N);
  for i := 0 to N - 1 do
  begin
    T := Inp.HorizonYears * i / (N - 1);
    X[0, i] := T;
    YL[0, i] := 100 * CumulativeRisk(Inp, R, False, Kind, T);
    YO[0, i] := 100 * CumulativeRisk(Inp, R, True, Kind, T);
  end;
  if Inp.Proc = prStentOnly then
    OpName := 'stent now'
  else
    OpName := 'operate now';
  APlot.ClearSeries;
  APlot.ClearXMarkers;
  APlot.SetSeriesStyle(0, ColourLeave, 2.5, plsSolid, 'leave the stone');
  APlot.SetSeriesStyle(1, ColourOperate, 2.5, plsSolid, OpName);
  if Kind = 0 then
  begin
    APlot.Title := 'Sepsis needing admission';
    APlot.YAxisTitle := 'chance so far (%)';
  end
  else
  begin
    APlot.Title := 'Death (operation or sepsis)';
    APlot.YAxisTitle := 'chance so far (%)';
  end;
  APlot.XAxisTitle := 'years from now';
  APlot.LegendCorner := lcBottomRight;
  APlot.SetData(X, [YL, YO]);
  { the notice in the middle of the plot (see the header) }
  T := 0;
  for i := 0 to N - 1 do
    T := Max(T, Max(YL[0, i], YO[0, i]));
  if T <= 0 then T := 1;
  APlot.ClearLabels;
  APlot.AddLabel(Inp.HorizonYears / 2, 0.55 * T, DemoNotice, ColourNotice, plaCentre);
  if (not IsNan(BreakEven)) and (BreakEven < Inp.HorizonYears) then
    APlot.AddXMarker(BreakEven, clGreen, Format('equal at %.1f y', [BreakEven]));
end;

procedure TForm1.WriteMemo(const Inp: TStoneInput; const R: TStoneResult);
var
  L: TStrings;
  i: Integer;
  OpName, S: string;

  procedure Row(const AName: string; PLeave, POp: Double);
  begin
    L.Add(Format('  %-34s%12s%12s', [AName, Pct(PLeave), Pct(POp)]));
  end;

  function BreakEvenText(V: Double): string;
  begin
    if IsNan(V) then
      Result := 'not within 10 years'
    else if V <= 0.011 then
      Result := 'from the start'
    else
      Result := Format('after %.1f years', [V]);
  end;

begin
  if Inp.Proc = prStentOnly then
    OpName := 'stent insertion alone'
  else if Inp.Proc = prLaserStent then
    OpName := 'ureteroscopy, laser and stent'
  else
    OpName := 'ureteroscopy and laser';

  L := FMemo.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    L.Add(DemoNotice);
    L.Add('NOT A VALIDATED CLINICAL TOOL: published figures and assumed values (see the second tab).');
    L.Add('');
    L.Add(Format('OVER %d YEARS%29s%12s', [Round(Inp.HorizonYears), 'leave it', 'operate']));
    Row('Sepsis needing admission', R.ConsSepsis, R.SurgSepsis);
    Row('Sepsis needing critical care', R.ConsCriticalCare, R.SurgCriticalCare);
    Row('Death (operation or sepsis)', R.ConsDeath, R.SurgDeath);
    L.Add('  The operation''s sepsis risk is repaid ' + BreakEvenText(R.BreakEvenSepsis)
      + '; its risk of death ' + BreakEvenText(R.BreakEvenDeath) + '.');
    L.Add('');

    L.Add('THE OPERATION: ' + OpName);
    L.Add(Format('  Sepsis afterwards              %9s   (range %s to %s)   %s',
      [Pct(R.OpSepsis), Pct(R.OpSepsisLo), Pct(R.OpSepsisHi), OneIn(R.OpSepsis)]));
    L.Add(Format('    baseline, no risk factor     %9s', [Pct(BaseOpSepsis)]));
    for i := 0 to High(R.Factors) do
    begin
      if R.Factors[i].Weight >= 1.0 then
        S := 'in full'
      else
        S := Format('weight 1/%d', [Round(1.0 / R.Factors[i].Weight)]);
      L.Add(Format('    x %-36s odds ratio %5.2f  %s',
        [R.Factors[i].Name, R.Factors[i].OddsRatio, S]));
    end;
    L.Add(Format('  Sepsis needing critical care   %9s   %s',
      [Pct(R.OpCriticalCare), OneIn(R.OpCriticalCare)]));
    L.Add(Format('  Death within 30 days           %9s   %s',
      [Pct(R.OpDeath), OneIn(R.OpDeath)]));
    L.Add(Format('    SORT (ASA %d, age %d)         %9s',
      [Inp.ASA, Inp.Age, Pct(R.SortMortality)]));
    L.Add(Format('    sepsis beyond SORT''s average %9s', [Pct(R.OpSepsisDeath)]));
    L.Add(Format('  Major cardiac event            %9s   Revised Cardiac Risk Index %d; upper limit, from major surgery',
      [Pct(R.Mace), R.RCRI]));
    L.Add(Format('  Major airway event             %6.1f per 100,000   BMI %.1f',
      [R.AirwayPer100k, Inp.BMI]));
    if Inp.Proc = prStentOnly then
      L.Add('  The stone stays: a second operation is still needed.')
    else
      L.Add(Format('  Stone-free after one operation      %2.0f %%', [100 * R.StoneFree]));
    if Inp.Proc <> prLaser then
      L.Add('  A stent left in: no effect on sepsis assumed; urinary symptoms in most, and it must come out.');
    L.Add('');

    L.Add('LEAVING THE STONE');
    L.Add(Format('  Sepsis needing admission       %9s a year while the stone is there',
      [Pct(R.SepsisRate)]));
    L.Add(Format('  Of those, critical care %s, death %s',
      [Pct(R.ConsCCGivenSepsis), Pct(R.ConsDeathGivenSepsis)]));
    if Inp.Site = ssUreter then
    begin
      L.Add(Format('  Chance the stone passes by itself   %2.0f %%  (%d mm, ureter)',
        [100 * R.PassChance, Round(Inp.SizeMM)]));
      L.Add(Format('  Needs an operation anyway           %2.0f %%', [100 * R.InterventionAnyway]));
    end
    else
      L.Add(Format('  Admission or operation within %d years   %2.0f %%',
        [Round(Inp.HorizonYears), 100 * R.InterventionAnyway]));

    if Length(R.Warnings) > 0 then
    begin
      L.Add('');
      L.Add('POINTS TO ACT ON');
      for i := 0 to High(R.Warnings) do
        L.Add('  - ' + R.Warnings[i]);
    end;
  finally
    L.EndUpdate;
  end;
  FMemo.SelStart := 0;
end;

procedure TForm1.DoSnapshot(Data: PtrInt);
var
  Bmp: TBitmap;
  i: Integer;
begin
  Application.ProcessMessages;
  if FPlotSepsis.SaveToPNG(FSnapshot + '_sepsis.png') then
    WriteLn('saved ', FSnapshot, '_sepsis.png');
  if FPlotDeath.SaveToPNG(FSnapshot + '_death.png') then
    WriteLn('saved ', FSnapshot, '_death.png');
  Bmp := GetFormImage;
  try
    Bmp.SaveToFile(FSnapshot + '_window.bmp');
  finally
    Bmp.Free;
  end;
  for i := 0 to FMemo.Lines.Count - 1 do
    WriteLn(FMemo.Lines[i]);
  Application.Terminate;
end;

end.
