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

unit ulifeexpmain;

{*******************************************************************************

     Main form for the LifeExpectancy demo: UK actuarial life expectancy
     against age, males and females, on one TVMPlot2D (Graphs/uVMPlot2D.pas).

     THE DATA

     The Office for National Statistics' "National life tables: UK"
     (Open Government Licence v3.0), compiled in as lifetables.inc by
     make_life_data.py, whose header gives the source. One table per
     three-year period, the latest first, for each sex and each exact age
     x from 0 to 100:

         lx   survivors to age x out of 100,000 live births
         ex   expectation of life at age x, in years

     These are PERIOD life tables: ex is the average number of further
     years a person aged x would live if, at every later age, they met the
     death rates of that three-year period. They make no allowance for
     death rates changing in future, so they are not a forecast for
     someone alive now (ONS publishes cohort tables for that).

     WHAT IS SHOWN

     - Expected years remaining: ex against x.
     - Expected age at death: x + ex against x. It rises with age, since
       someone aged x has already survived to x.
     - Chance of surviving from your age: 100 l(a)/l(x) against a, from
       the age x in the spin edit, with the 50 % line. Where a curve
       crosses that line is the median age at death.

     An earlier period can be drawn dashed beside the latest. The spin
     edit's age is marked on the curves, and the memo gives that age's
     figures: years remaining, expected and median age at death, and the
     chance of reaching each later decade.

     --snapshot=<file.png> saves the plot, prints the memo and exits;
     --age=<0..100>, --show=<0..2> and --compare=<period, e.g. 1980-1982>
     set the controls first.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, ExtCtrls,
  StdCtrls, Spin,
  newVM, uVMPlot2D;

type

  { TForm1 }

  TForm1 = class(TForm)
    cbCompare: TComboBox;
    cbFemale: TCheckBox;
    cbMale: TCheckBox;
    lblAge: TLabel;
    lblCompare: TLabel;
    lblSource: TLabel;
    memResults: TMemo;
    pnlControls: TPanel;
    pnlPlot: TPanel;
    rgShow: TRadioGroup;
    seAge: TSpinEdit;
    procedure ControlChange(Sender: TObject);
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FPlot: TVMPlot2D;
    FSnapshot: string;
    FReady: Boolean;
    procedure Replot;
    procedure WriteMemo(Age, Cmp: Integer);
    procedure DoSnapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

{$I lifetables.inc}

const
  SexName: array[0..1] of string = ('males', 'females');
  SexColour: array[0..1] of TColor = (TColor($00C06000), TColor($002020D0));  // blue, red
  PaleColour: array[0..1] of TColor = (TColor($00E0A060), TColor($007070F0));

{ Chance (%) that someone alive at Age is still alive at Target. }
function SurvivalPct(Period, Sex, Age, Target: Integer): Double;
begin
  Result := 100.0 * LifeLx[Period, Sex, Target] / LifeLx[Period, Sex, Age];
end;

{ The age by which half of those alive at Age have died, interpolating lx
  linearly within the year; NaN when more than half reach 100, the table's
  last age. }
function MedianAgeAtDeath(Period, Sex, Age: Integer): Double;
var
  Half, L0, L1: Double;
  a: Integer;
begin
  Result := NaN;
  Half := 0.5 * LifeLx[Period, Sex, Age];
  for a := Age to LifeMaxAge - 1 do
  begin
    L0 := LifeLx[Period, Sex, a];
    L1 := LifeLx[Period, Sex, a + 1];
    if L1 <= Half then
    begin
      Result := a + (L0 - Half) / (L0 - L1);
      Exit;
    end;
  end;
end;

{ FPC's Format has no '+' flag. }
function Signed(V: Double): string;
begin
  if V >= 0 then
    Result := '+' + FormatFloat('0.00', V)
  else
    Result := FormatFloat('0.00', V);
end;

{ TForm1 }

procedure TForm1.FormCreate(Sender: TObject);
var
  i, k: Integer;
  Arg: string;
begin
  {$IFDEF DARWIN}
  //the .lfm's 'Monospace' is a fontconfig alias on Linux; macOS has no
  //font of that name and falls back to a proportional one
  memResults.Font.Name := 'Menlo';
  {$ENDIF}
  FPlot := TVMPlot2D.Create(Self);
  FPlot.Parent := pnlPlot;
  FPlot.Align := alClient;

  cbCompare.Items.Add('(none)');
  for i := 1 to LifePeriodCount - 1 do
    cbCompare.Items.Add(LifePeriodName[i]);
  cbCompare.ItemIndex := 0;

  lblSource.Caption := 'Office for National Statistics,' + LineEnding
    + 'National life tables: UK, ' + LifePeriodName[0] + LineEnding
    + '(released ' + LifeRelease + ').' + LineEnding
    + 'Period tables: the death rates of ' + LifePeriodName[0] + LineEnding
    + 'at every later age, no allowance for future change.';

  FSnapshot := '';
  for i := 1 to ParamCount do
  begin
    Arg := ParamStr(i);
    if Pos('--snapshot=', Arg) = 1 then
      FSnapshot := Copy(Arg, 12, MaxInt)
    else if Pos('--age=', Arg) = 1 then
      seAge.Value := EnsureRange(StrToIntDef(Copy(Arg, 7, MaxInt), 60), 0, LifeMaxAge)
    else if Pos('--show=', Arg) = 1 then
      rgShow.ItemIndex := EnsureRange(StrToIntDef(Copy(Arg, 8, MaxInt), 0), 0, 2)
    else if Pos('--compare=', Arg) = 1 then
    begin
      k := cbCompare.Items.IndexOf(Copy(Arg, 11, MaxInt));
      if k > 0 then
        cbCompare.ItemIndex := k;
    end;
  end;

  FReady := True;
  Replot;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if FSnapshot <> '' then
    Application.QueueAsyncCall(@DoSnapshot, 0);
end;

procedure TForm1.DoSnapshot(Data: PtrInt);
begin
  Application.ProcessMessages;
  if FPlot.SaveToPNG(FSnapshot) then
    WriteLn('saved ', FSnapshot)
  else
    WriteLn('could not save ', FSnapshot);
  WriteLn(memResults.Lines.Text);
  Application.Terminate;
end;

procedure TForm1.ControlChange(Sender: TObject);
begin
  if FReady then
    Replot;
end;

procedure TForm1.Replot;
var
  Age, Cmp, Mode, A0, N, i, iser, sex, pass, per: Integer;
  ShowSex: array[0..1] of Boolean;
  X: TVMobj;
  Y: array of TVMobj;
  SerSex, SerPer: array of Integer;
  V: Double;
begin
  Age := seAge.Value;
  Cmp := cbCompare.ItemIndex;          // 0 = none, else the period's index
  Mode := rgShow.ItemIndex;
  ShowSex[0] := cbMale.Checked;
  ShowSex[1] := cbFemale.Checked;
  if not (ShowSex[0] or ShowSex[1]) then   // neither ticked: show both
  begin
    ShowSex[0] := True;
    ShowSex[1] := True;
  end;

  { The survival curve starts at the chosen age (from 99 at most, so that
    there are two points); the other two cover every age. }
  if Mode = 2 then
    A0 := Min(Age, LifeMaxAge - 1)
  else
    A0 := 0;
  N := LifeMaxAge - A0 + 1;
  X := TVMobj.Create(1, N);
  for i := 0 to N - 1 do
    X[0, i] := A0 + i;

  { Latest period first (solid), then the comparison period (dashed) }
  Y := nil;
  SerSex := nil;
  SerPer := nil;
  for pass := 0 to 1 do
  begin
    if (pass = 1) and (Cmp = 0) then
      Break;
    if pass = 0 then per := 0 else per := Cmp;
    for sex := 0 to 1 do
      if ShowSex[sex] then
      begin
        iser := Length(Y);
        SetLength(Y, iser + 1);
        SetLength(SerSex, iser + 1);
        SetLength(SerPer, iser + 1);
        SerSex[iser] := sex;
        SerPer[iser] := per;
        Y[iser] := TVMobj.Create(1, N);
        for i := 0 to N - 1 do
        begin
          case Mode of
            0: V := LifeEx[per, sex, A0 + i];
            1: V := A0 + i + LifeEx[per, sex, A0 + i];
          else
            V := SurvivalPct(per, sex, A0, A0 + i);
          end;
          Y[iser][0, i] := V;
        end;
      end;
  end;
  if Mode = 2 then                      // the 50 % line
  begin
    iser := Length(Y);
    SetLength(Y, iser + 1);
    Y[iser] := AddScalar(TVMobj.Create(1, N), 50.0);   // Create zero-fills
  end;

  FPlot.ClearSeries;
  FPlot.ClearXMarkers;
  for i := 0 to VMPlotMaxSeries - 1 do  // drop the names of unused slots
    FPlot.SetSeriesStyle(i, clBlack, 1.0, plsSolid, '');
  for iser := 0 to High(SerSex) do
    if SerPer[iser] = 0 then
      FPlot.SetSeriesStyle(iser, SexColour[SerSex[iser]], 2.5, plsSolid,
        SexName[SerSex[iser]] + ' ' + LifePeriodName[0])
    else
      FPlot.SetSeriesStyle(iser, PaleColour[SerSex[iser]], 1.5, plsDash,
        SexName[SerSex[iser]] + ' ' + LifePeriodName[SerPer[iser]]);
  if Mode = 2 then
    FPlot.SetSeriesStyle(High(Y), clGray, 1.0, plsDot, 'half still alive');

  case Mode of
    0: begin
         FPlot.Title := 'UK period life expectancy by age, ' + LifePeriodName[0];
         FPlot.XAxisTitle := 'age now (years)';
         FPlot.YAxisTitle := 'expected years remaining';
         FPlot.LegendCorner := lcTopRight;
       end;
    1: begin
         FPlot.Title := 'UK expected age at death by age now, ' + LifePeriodName[0];
         FPlot.XAxisTitle := 'age now (years)';
         FPlot.YAxisTitle := 'expected age at death (years)';
         FPlot.LegendCorner := lcTopLeft;
       end;
  else
    FPlot.Title := Format('UK chance of surviving from age %d, %s', [A0, LifePeriodName[0]]);
    FPlot.XAxisTitle := 'age reached (years)';
    FPlot.YAxisTitle := Format('still alive, of those alive at %d (%%)', [A0]);
    FPlot.LegendCorner := lcBottomLeft;
  end;
  FPlot.SetData(X, Y);

  { The chosen age, marked on the latest period's curves }
  if Mode < 2 then
  begin
    iser := Length(Y);
    for i := 0 to High(SerSex) do
      if SerPer[i] = 0 then
      begin
        V := LifeEx[0, SerSex[i], Age];
        if Mode = 1 then
          V := V + Age;
        FPlot.SetSeriesStyle(iser, SexColour[SerSex[i]], 1.0, plsNone, '', pmsCircle, 10.0);
        FPlot.PlotXY(Age, V, iser);
        Inc(iser);
      end;
    FPlot.AddXMarker(Age, clGreen, Format('age %d', [Age]));
  end;

  WriteMemo(Age, Cmp);
end;

procedure TForm1.WriteMemo(Age, Cmp: Integer);
const
  Decades: array[0..4] of Integer = (60, 70, 80, 90, 100);
var
  L: TStrings;
  sex, i, a: Integer;
  Med: array[0..1] of Double;
  MedText: array[0..1] of string;
  Line: string;
begin
  L := memResults.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    for sex := 0 to 1 do
    begin
      Med[sex] := MedianAgeAtDeath(0, sex, Age);
      if IsNan(Med[sex]) then
        MedText[sex] := 'over 100'
      else
        MedText[sex] := FormatFloat('0.0', Med[sex]);
    end;

    L.Add(Format('%-38s%10s%10s', [Format('At age %d, UK %s', [Age, LifePeriodName[0]]), 'Males', 'Females']));
    L.Add(Format('%-38s%10.2f%10.2f', ['  expected years remaining (ex)',
      LifeEx[0, 0, Age], LifeEx[0, 1, Age]]));
    L.Add(Format('%-38s%10.2f%10.2f', ['  expected age at death',
      Age + LifeEx[0, 0, Age], Age + LifeEx[0, 1, Age]]));
    L.Add(Format('%-38s%10s%10s', ['  median age at death', MedText[0], MedText[1]]));
    for i := 0 to High(Decades) do
      if Decades[i] > Age then
        L.Add(Format('%-38s%10.1f%10.1f', [Format('  chance of reaching %d (%%)', [Decades[i]]),
          SurvivalPct(0, 0, Age, Decades[i]), SurvivalPct(0, 1, Age, Decades[i])]));
    if Cmp > 0 then
    begin
      L.Add(Format('%-38s%10.2f%10.2f', ['  years remaining in ' + LifePeriodName[Cmp],
        LifeEx[Cmp, 0, Age], LifeEx[Cmp, 1, Age]]));
      L.Add(Format('%-38s%10s%10s', ['  change since then',
        Signed(LifeEx[0, 0, Age] - LifeEx[Cmp, 0, Age]),
        Signed(LifeEx[0, 1, Age] - LifeEx[Cmp, 1, Age])]));
    end;

    L.Add('');
    Line := Format('%-18s', ['Age now']);
    for a := 0 to 10 do
      Line := Line + Format('%7d', [a * 10]);
    L.Add(Line);
    for sex := 0 to 1 do
    begin
      Line := Format('%-18s', ['ex, ' + SexName[sex]]);
      for a := 0 to 10 do
        Line := Line + Format('%7.2f', [LifeEx[0, sex, a * 10]]);
      L.Add(Line);
    end;
    for sex := 0 to 1 do
    begin
      Line := Format('%-18s', ['alive %, ' + SexName[sex]]);
      for a := 0 to 10 do
        Line := Line + Format('%7.1f', [SurvivalPct(0, sex, 0, a * 10)]);
      L.Add(Line);
    end;
    L.Add('');
    L.Add('Period figures: what would follow if ' + LifePeriodName[0]
      + '''s death rates at each age stayed as they are. Not a forecast.');
  finally
    L.EndUpdate;
  end;
end;

end.
