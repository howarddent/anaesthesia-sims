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

unit ustoneriskmodel;

{*******************************************************************************

     Risk model for the StoneRisk demo: ureteroscopy and laser for a kidney
     or ureteric stone under general anaesthesia, against leaving the stone.

     NOT A VALIDATED CLINICAL TOOL. It strings together published figures
     and, where none exist, assumed round values. Every number is a
     constant in this unit, and EvidenceText (shown on the form's second
     tab) says where each came from and which are assumed.

     THREE PARTS

     1. Sepsis after the operation. A baseline odds for a patient with no
        risk factor, times an odds ratio per factor present (stent dwell
        time, urine culture, infection history, diabetes, ischaemic heart
        disease, sex, age, operating time, stone size, obstruction).
        The published odds ratios are mostly unadjusted and the factors
        go together (a stent placed for sepsis, a positive culture, a
        history of sepsis), so multiplying them all would count the same
        risk several times. The largest factor is therefore taken in full
        and each further one at OverlapWeight (0.5) times the weight of
        the one before: 1, 1/2, 1/4 ... of their log odds ratios. The
        range printed beside the estimate uses 0.33 and 0.67.

     2. The anaesthetic and the patient's general health.
        - 30-day mortality: the Surgical Outcome Risk Tool (SORT), from
          ASA grade, age band and urgency. Ureteroscopy is not a
          high-risk specialty, not Xmajor/complex, and not cancer surgery.
        - Major cardiac event: Lee's Revised Cardiac Risk Index, with
          severe aortic stenosis doubling the odds.
        - Airway: NAP4's relative risks for obesity.
        Obesity, diabetes and heart disease also set a minimum ASA grade
        (ImpliedASA), which the form shows beside the one chosen.

     3. Leaving the stone. A yearly rate of sepsis needing admission, set
        by the worst episode so far, with modifiers. A ureteric stone that
        passes (by size) stops carrying the risk after six weeks.
        After surgery the same rate carries on for the fraction not
        stone-free.

     Both strategies are then followed over the horizon: the chance of
     sepsis, of sepsis needing critical care, and of death.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

type
  TStoneHistory = (shIncidental, shColic, shRecurrentColic, shUTI,
                   shSepsisWard, shSepsisICU);
  TStoneSite = (ssKidney, ssUreter);
  TStentState = (stNone, stUnder1, st1to2, st2to3, stOver3);
  TUrine = (ucNegative, ucPositiveTreated, ucPositiveUntreated, ucUnknown);
  TDiabetes = (dmNone, dmNonInsulin, dmInsulin);
  TIHD = (ihdNone, ihdStable, ihdRecent);
  TValve = (vdNone, vdMildModerate, vdSevereOther, vdSevereAS);
  TUrgency = (ugElective, ugExpedited, ugUrgent);
  TProcedure = (prLaser, prLaserStent, prStentOnly);

  TStoneInput = record
    Age: Integer;
    Female: Boolean;
    BMI: Double;
    ASA: Integer;                 // 1..4
    Diabetes: TDiabetes;
    IHD: TIHD;
    Valve: TValve;
    HeartFailure, Stroke, CKD: Boolean;
    History: TStoneHistory;
    Site: TStoneSite;
    SizeMM: Double;
    Obstructed: Boolean;
    Stent: TStentState;
    Urine: TUrine;
    Proc: TProcedure;
    OpMinutes: Integer;
    Urgency: TUrgency;
    HorizonYears: Double;
  end;

  TRiskFactor = record
    Name: string;
    OddsRatio: Double;
    Weight: Double;               // 1 for the largest, then 1/2, 1/4 ...
  end;

  TStoneResult = record
    Factors: array of TRiskFactor;      // those present, largest first
    { the operation }
    OpSepsis, OpSepsisLo, OpSepsisHi: Double;
    OpCriticalCare: Double;             // sepsis needing critical care
    SortMortality: Double;              // SORT, 30 days
    OpSepsisDeath: Double;              // sepsis deaths beyond SORT's average case
    OpDeath: Double;                    // the two together
    RCRI: Integer;
    Mace: Double;
    AirwayPer100k: Double;
    ImpliedASA: Integer;
    StoneFree: Double;
    { leaving the stone }
    PassChance: Double;                 // ureteric stone passing by itself
    SepsisRate: Double;                 // per year, while the stone is there
    ConsCCGivenSepsis, ConsDeathGivenSepsis: Double;
    InterventionAnyway: Double;         // within the horizon
    { at the horizon }
    ConsSepsis, ConsCriticalCare, ConsDeath: Double;
    SurgSepsis, SurgCriticalCare, SurgDeath: Double;
    BreakEvenSepsis, BreakEvenDeath: Double;   // years; NaN if never within 10
    Warnings: array of string;
  end;

const
  OverlapWeight = 0.5;

  { --- sepsis after ureteroscopy: baseline and odds ratios --- }
  BaseOpSepsis = 0.010;        // no stent, sterile urine, no other factor (Nevo: 1.2 % unstented)
  AverageOpSepsis = 0.03;      // a typical series (Nevo 2.8 %, HES-era ~4 %, Bhojani 5 %)
  ORStent: array[TStentState] of Double = (1.0, 1.0, 4.2, 4.8, 8.3);       // Nevo 2017
  ORUrine: array[TUrine] of Double = (1.0, 3.56, 6.0, 1.5);                // Bhojani; 6, 1.5 assumed
  ORHistory: array[TStoneHistory] of Double = (1.0, 1.0, 1.0, 3.7, 5.0, 8.0);  // Michigan; 5, 8 assumed
  ORDiabetes = 2.04;           // Bhojani 2021
  ORIHD = 2.49;                // Bhojani 2021
  ORFemale = 1.85;             // Dai 2025 (CI 0.75-4.52); Nevo: significant
  ORAgePerDecade = 1.15;       // over 50; assumed
  OROver60Min = 2.0;           // Ozgor
  OROver90Min = 3.0;           // assumed
  ORStone20mm = 2.0;           // assumed (Dai: 8.3, confounded with operating time)
  ORObstructed = 1.5;          // assumed

  { --- how bad sepsis is, by ASA grade 1..4 --- }
  OpCCGivenSepsis: array[1..4] of Double = (0.10, 0.10, 0.20, 0.30);       // assumed
  OpDeathGivenSepsis: array[1..4] of Double = (0.02, 0.02, 0.05, 0.10);    // assumed
  ConsCCGivenSepsisASA: array[1..4] of Double = (0.15, 0.15, 0.25, 0.35);  // assumed
  ConsDeathGivenSepsisASA: array[1..4] of Double = (0.04, 0.04, 0.09, 0.15);   // Borofsky 8.8 % overall
  CCAfterICUSepsis = 0.40;     // critical care again, after sepsis that needed it; assumed

  { --- SORT (Protopapa 2014) --- }
  SortConstant = -7.366;
  SortASA: array[1..4] of Double = (0, 0, 1.411, 2.388);
  SortUrgency: array[TUrgency] of Double = (0, 1.236, 1.657);
  SortAge65 = 0.777;
  SortAge80 = 1.591;

  { --- Revised Cardiac Risk Index (Lee 1999), major cardiac events --- }
  RCRIRate: array[0..3] of Double = (0.004, 0.009, 0.066, 0.11);
  ORSevereAS = 2.0;            // Tashiro 2014: 18.8 % against 10.5 %

  { --- airway (NAP4): major event per 100,000 general anaesthetics --- }
  AirwayBase = 4.5;            // 1 in 22,000
  AirwayObese = 2.0;           // BMI 30-40
  AirwayMorbid = 4.0;          // BMI 40+

  { --- leaving the stone --- }
  SepsisPerYear: array[TStoneHistory] of Double = (0.005, 0.02, 0.03, 0.08, 0.20, 0.25);  // assumed
  EventPerYear: array[TStoneHistory] of Double = (0.07, 0.30, 0.50, 0.40, 0.50, 0.50);
                               // admission or intervention; 0.07 Lovegrove, rest assumed
  RateUreter = 3.0;            // an obstructing ureteric stone; assumed
  RateObstructed = 2.0;        // obstructed kidney; assumed
  RateDiabetes = 1.5;          // assumed
  RateStent = 1.5;             // stent left in; assumed
  MaxSepsisRate = 0.5;
  PassWindowYears = 0.115;     // six weeks' trial of passage

  EvidenceText: array[0..84] of string = (
    'THIS IS NOT A VALIDATED CLINICAL TOOL.',
    'It combines published figures and, where there are none, assumed round',
    'values (marked "assumed"). Every number is a constant at the top of',
    'ustoneriskmodel.pas and can be changed there.',
    '',
    'SEPSIS AFTER URETEROSCOPY',
    '  Baseline 1.0 % with no risk factor. Nevo et al, BJU Int 2017 (1,256',
    '  ureteroscopies): 1.2 % without a stent, 4.7 % with one, 2.8 % overall.',
    '  Stent dwell time: Nevo, 1 % up to 1 month, 4.9 % at 2, 5.5 % at 3 and',
    '  9.2 % beyond 3 months, as odds against the unstented 1.2 %:',
    '  1.0, 4.2, 4.8, 8.3.',
    '  Bhojani et al, J Endourol 2021 (meta-analysis; pooled urosepsis 5.0 %):',
    '  positive pre-operative urine culture 3.56, diabetes 2.04, ischaemic',
    '  heart disease 2.49 (pre-operative stent 3.94, not used: Nevo''s dwell',
    '  times replace it).',
    '  Dai et al, Front Surg 2025 (26 studies, 12,394 patients): positive',
    '  culture 4.95, diabetes 3.60, stent 3.71, history of UTI 5.96-7.90,',
    '  stone 20 mm or more 8.27 (2.1-32.5), female 1.85 (0.75-4.52). Used:',
    '  female 1.85. Stone 20 mm+ is set to 2.0 (assumed), since a large stone',
    '  also means a long operation, which is counted separately.',
    '  Operating time: over 60 minutes doubles infective complications',
    '  (Ozgor); over 90 minutes 3.0 is assumed.',
    '  Infection history: recurrent UTI 3.7 (Michigan collaborative, Cole et',
    '  al, BMC Urol 2020). Previous sepsis 5.0 and sepsis needing critical',
    '  care 8.0 are assumed. The evidence disagrees widely: 1 of 69 (Youssef',
    '  2014) and 1 of 76 (Pietropaolo 2018) had sepsis at planned',
    '  ureteroscopy after drainage, but US Medicare patients with a sepsis',
    '  history had 30.3 % sepsis against 2.2 % without (Urology 2025).',
    '  Untreated positive culture 6.0, culture not known 1.5, obstruction',
    '  1.5, age 1.15 per decade over 50: assumed.',
    '  Combining: the largest odds ratio in full, the next at half its log,',
    '  the next at a quarter, and so on (the factors overlap and most ratios',
    '  are unadjusted; multiplying all of them gives absurd totals). The',
    '  range uses a third and two thirds. This rule is an assumption.',
    '  A stent left after ureteroscopy is not given an effect on sepsis.',
    '  Stent insertion alone uses the same model, with no stone cleared.',
    '',
    'HOW SEVERE',
    '  Share of post-operative sepsis needing critical care (10 %, 20 % at',
    '  ASA 3, 30 % at ASA 4) and dying (2 %, 5 %, 10 %): assumed. For scale,',
    '  Medicare patients with a sepsis history: 2.5 % critical care at 30',
    '  days and 0.86 % dead at 90 days, against 0.80 % and 0.18 %.',
    '',
    'ANAESTHETIC AND GENERAL HEALTH',
    '  30-day mortality: SORT (Protopapa et al, Br J Surg 2014). logit =',
    '  -7.366 + 1.411 (ASA 3) or 2.388 (ASA 4) + 0.777 (age 65-79) or 1.591',
    '  (80+) + 1.236 (expedited) or 1.657 (urgent). Ureteroscopy is not a',
    '  high-risk specialty, Xmajor/complex, or cancer surgery.',
    '  SORT already includes an average share of sepsis deaths, so only',
    '  sepsis beyond a typical 3 % is added to it.',
    '  Cardiac: Revised Cardiac Risk Index (Lee et al, Circulation 1999):',
    '  ischaemic heart disease, heart failure, stroke or TIA, insulin,',
    '  creatinine over 177 umol/l. Events 0.4, 0.9, 6.6 and 11 % for 0, 1, 2',
    '  and 3+. These come from major surgery with a stay of 2 days or more;',
    '  ureteroscopy is low-risk surgery, so read them as upper limits.',
    '  Severe aortic stenosis doubles the odds (Tashiro et al, Eur Heart J',
    '  2014: 18.8 % against 10.5 %).',
    '  Airway: NAP4 (2011), a major airway event in 1 in 22,000 general',
    '  anaesthetics, twice that with BMI 30+ and four times with BMI 40+.',
    '  ASA implied: BMI 30-40, diabetes, mild or moderate valve disease or',
    '  CKD give 2; BMI 40+, ischaemic heart disease, heart failure or stroke',
    '  give 3; severe valve disease or a cardiac event within 3 months, 4',
    '  (after the ASA''s own examples).',
    '',
    'LEAVING THE STONE',
    '  Sepsis needing admission, per year with the stone in place, by the',
    '  worst episode so far: none 0.5 %, colic 2 %, repeated colic 3 %, UTI',
    '  8 %, sepsis 20 %, sepsis needing critical care 25 %. All assumed.',
    '  Times 3 for a ureteric stone, 2 for an obstructed kidney (neither',
    '  with a stent in, which drains it), 1.5 for diabetes, 1.5 for a stent',
    '  left in; at most 50 % a year. Assumed.',
    '  Admission or intervention: 7 % a year for a symptomless kidney stone',
    '  (Lovegrove et al, BJU Int 2022: 12-35 % over 2 years or more); the',
    '  others assumed.',
    '  A ureteric stone passes by itself in 68 % under 5 mm and 47 % at',
    '  5-10 mm (Preminger et al, AUA/EAU 2007); 10 % above that is assumed.',
    '  One that passes stops carrying the risk after six weeks. With a',
    '  stent in, none is taken to pass.',
    '  Sepsis from the stone: critical care 15 %, 25 % (ASA 3), 35 % (ASA 4),',
    '  40 % if it was needed before; death 4 %, 9 %, 15 %. Assumed, around',
    '  Borofsky et al, J Urol 2013: 8.8 % died with decompression of an',
    '  obstructed infected kidney, 19.2 % without.',
    '  Stone-free after one ureteroscopy: 90 % up to 10 mm, 80 % to 20 mm,',
    '  60 % above. Assumed. The yearly rate carries on for the rest.',
    '  Deaths from other causes are left out of both strategies.');

function AssessStone(const Inp: TStoneInput): TStoneResult;

{ Cumulative chance by T years. Kind: 0 sepsis, 1 sepsis needing critical
  care, 2 death. Surgery: True for the operation at time 0. }
function CumulativeRisk(const Inp: TStoneInput; const R: TStoneResult;
  Surgery: Boolean; Kind: Integer; T: Double): Double;

function ImpliedASA(const Inp: TStoneInput): Integer;

implementation

uses
  SysUtils, Math;

function OddsToP(Odds: Double): Double;
begin
  Result := Odds / (1.0 + Odds);
end;

function PToOdds(P: Double): Double;
begin
  Result := P / (1.0 - P);
end;

function ImpliedASA(const Inp: TStoneInput): Integer;
begin
  Result := 1;
  if (Inp.BMI >= 30) or (Inp.Diabetes <> dmNone) or (Inp.Valve = vdMildModerate)
     or Inp.CKD then
    Result := 2;
  if (Inp.BMI >= 40) or (Inp.IHD <> ihdNone) or Inp.HeartFailure or Inp.Stroke then
    Result := 3;
  if (Inp.Valve in [vdSevereOther, vdSevereAS]) or (Inp.IHD = ihdRecent) then
    Result := 4;
end;

function PassChanceOf(const Inp: TStoneInput): Double;
begin
  if (Inp.Site <> ssUreter) or (Inp.Stent <> stNone) then
    Result := 0
  else if Inp.SizeMM < 5 then
    Result := 0.68
  else if Inp.SizeMM <= 10 then
    Result := 0.47
  else
    Result := 0.10;
end;

{ Chance of sepsis from the stone itself by T years, at Rate a year: a
  stone that passes carries the risk only through the passage window. }
function StoneSepsis(Rate, Pass, T: Double): Double;
begin
  Result := 1.0 - (Pass * Exp(-Rate * Min(T, PassWindowYears))
                   + (1.0 - Pass) * Exp(-Rate * T));
end;

function CumulativeRisk(const Inp: TStoneInput; const R: TStoneResult;
  Surgery: Boolean; Kind: Integer; T: Double): Double;
var
  Later, Sev: Double;
begin
  case Kind of
    1: Sev := R.ConsCCGivenSepsis;
    2: Sev := R.ConsDeathGivenSepsis;
  else
    Sev := 1.0;
  end;
  if not Surgery then
  begin
    Result := Sev * StoneSepsis(R.SepsisRate, R.PassChance, T);
    Exit;
  end;
  { after the operation the stone's own rate carries on for those not
    stone-free; nothing passes by itself that the laser left }
  Later := Sev * (1.0 - Exp(-R.SepsisRate * (1.0 - R.StoneFree) * T));
  case Kind of
    0: Result := 1.0 - (1.0 - R.OpSepsis) * (1.0 - Later);
    1: Result := 1.0 - (1.0 - R.OpCriticalCare) * (1.0 - Later);
  else
    Result := 1.0 - (1.0 - R.OpDeath) * (1.0 - Later);
  end;
end;

function BreakEven(const Inp: TStoneInput; const R: TStoneResult; Kind: Integer): Double;
var
  i: Integer;
  T: Double;
begin
  Result := NaN;
  for i := 1 to 1000 do
  begin
    T := i * 0.01;
    if CumulativeRisk(Inp, R, False, Kind, T) >= CumulativeRisk(Inp, R, True, Kind, T) then
    begin
      Result := T;
      Exit;
    end;
  end;
end;

function AssessStone(const Inp: TStoneInput): TStoneResult;
var
  ASA: Integer;
  Res: TStoneResult;

  procedure AddFactor(const AName: string; AOR: Double);
  var
    n: Integer;
  begin
    if AOR <= 1.0001 then
      Exit;
    n := Length(Res.Factors);
    SetLength(Res.Factors, n + 1);
    Res.Factors[n].Name := AName;
    Res.Factors[n].OddsRatio := AOR;
    Res.Factors[n].Weight := OverlapWeight;
  end;

  procedure Warn(const S: string);
  begin
    SetLength(Res.Warnings, Length(Res.Warnings) + 1);
    Res.Warnings[High(Res.Warnings)] := S;
  end;

  function SepsisWith(W: Double): Double;
  var
    i: Integer;
    L: Double;
  begin
    L := Ln(PToOdds(BaseOpSepsis));
    for i := 0 to High(Res.Factors) do
      L := L + Power(W, i) * Ln(Res.Factors[i].OddsRatio);
    Result := OddsToP(Exp(L));
  end;

var
  i, j: Integer;
  Tmp: TRiskFactor;
  L, Rate, Excess, Minutes: Double;
begin
  Res := Default(TStoneResult);
  ASA := EnsureRange(Inp.ASA, 1, 4);

  { ---- sepsis after the operation ---- }
  case Inp.Stent of
    st1to2: AddFactor('stent in 1-2 months', ORStent[st1to2]);
    st2to3: AddFactor('stent in 2-3 months', ORStent[st2to3]);
    stOver3: AddFactor('stent in over 3 months', ORStent[stOver3]);
  end;
  case Inp.Urine of
    ucPositiveTreated: AddFactor('positive urine culture, treated', ORUrine[ucPositiveTreated]);
    ucPositiveUntreated: AddFactor('positive urine culture, untreated', ORUrine[ucPositiveUntreated]);
    ucUnknown: AddFactor('urine culture not known', ORUrine[ucUnknown]);
  end;
  case Inp.History of
    shUTI: AddFactor('urinary infection with the stone', ORHistory[shUTI]);
    shSepsisWard: AddFactor('previous urosepsis', ORHistory[shSepsisWard]);
    shSepsisICU: AddFactor('urosepsis needing critical care', ORHistory[shSepsisICU]);
  end;
  if Inp.Diabetes <> dmNone then
    AddFactor('diabetes', ORDiabetes);
  if Inp.IHD <> ihdNone then
    AddFactor('ischaemic heart disease', ORIHD);
  if Inp.Female then
    AddFactor('female', ORFemale);
  if Inp.Age > 50 then
    AddFactor(Format('age %d', [Inp.Age]), Power(ORAgePerDecade, (Inp.Age - 50) / 10.0));
  Minutes := Inp.OpMinutes;
  if Inp.Proc = prStentOnly then
    Minutes := Min(Minutes, 30);
  if Minutes > 90 then
    AddFactor('operating time over 90 min', OROver90Min)
  else if Minutes > 60 then
    AddFactor('operating time over 60 min', OROver60Min);
  if (Inp.SizeMM >= 20) and (Inp.Proc <> prStentOnly) then
    AddFactor('stone 20 mm or more', ORStone20mm);
  if Inp.Obstructed then
    AddFactor('obstructed system', ORObstructed);

  for i := 0 to High(Res.Factors) - 1 do          // largest first
    for j := i + 1 to High(Res.Factors) do
      if Res.Factors[j].OddsRatio > Res.Factors[i].OddsRatio then
      begin
        Tmp := Res.Factors[i];
        Res.Factors[i] := Res.Factors[j];
        Res.Factors[j] := Tmp;
      end;
  for i := 0 to High(Res.Factors) do
    Res.Factors[i].Weight := Power(OverlapWeight, i);

  Res.OpSepsis := SepsisWith(OverlapWeight);
  Res.OpSepsisLo := SepsisWith(0.33);
  Res.OpSepsisHi := SepsisWith(0.67);
  if Inp.History = shSepsisICU then
    Res.OpCriticalCare := Res.OpSepsis * Max(OpCCGivenSepsis[ASA], 0.30)
  else
    Res.OpCriticalCare := Res.OpSepsis * OpCCGivenSepsis[ASA];

  { ---- anaesthetic and general health ---- }
  L := SortConstant + SortASA[ASA] + SortUrgency[Inp.Urgency];
  if Inp.Age >= 80 then
    L := L + SortAge80
  else if Inp.Age >= 65 then
    L := L + SortAge65;
  Res.SortMortality := OddsToP(Exp(L));
  Excess := Max(0.0, Res.OpSepsis - AverageOpSepsis);
  Res.OpSepsisDeath := Excess * OpDeathGivenSepsis[ASA];
  Res.OpDeath := 1.0 - (1.0 - Res.SortMortality) * (1.0 - Res.OpSepsisDeath);

  Res.RCRI := 0;
  if Inp.IHD <> ihdNone then Inc(Res.RCRI);
  if Inp.HeartFailure then Inc(Res.RCRI);
  if Inp.Stroke then Inc(Res.RCRI);
  if Inp.Diabetes = dmInsulin then Inc(Res.RCRI);
  if Inp.CKD then Inc(Res.RCRI);
  Res.Mace := RCRIRate[Min(Res.RCRI, 3)];
  if Inp.Valve = vdSevereAS then
    Res.Mace := OddsToP(PToOdds(Res.Mace) * ORSevereAS);

  Res.AirwayPer100k := AirwayBase;
  if Inp.BMI >= 40 then
    Res.AirwayPer100k := AirwayBase * AirwayMorbid
  else if Inp.BMI >= 30 then
    Res.AirwayPer100k := AirwayBase * AirwayObese;

  Res.ImpliedASA := ImpliedASA(Inp);

  if Inp.Proc = prStentOnly then
    Res.StoneFree := 0.0
  else if Inp.SizeMM <= 10 then
    Res.StoneFree := 0.90
  else if Inp.SizeMM < 20 then
    Res.StoneFree := 0.80
  else
    Res.StoneFree := 0.60;

  { ---- leaving the stone ---- }
  Res.PassChance := PassChanceOf(Inp);
  Rate := SepsisPerYear[Inp.History];
  if Inp.Stent <> stNone then
    Rate := Rate * RateStent              // drained, but a foreign body
  else if Inp.Site = ssUreter then
    Rate := Rate * RateUreter
  else if Inp.Obstructed then
    Rate := Rate * RateObstructed;
  if Inp.Diabetes <> dmNone then
    Rate := Rate * RateDiabetes;
  Res.SepsisRate := Min(Rate, MaxSepsisRate);
  Res.ConsCCGivenSepsis := ConsCCGivenSepsisASA[ASA];
  if Inp.History = shSepsisICU then
    Res.ConsCCGivenSepsis := Max(Res.ConsCCGivenSepsis, CCAfterICUSepsis);
  Res.ConsDeathGivenSepsis := ConsDeathGivenSepsisASA[ASA];
  if Inp.Site = ssUreter then
    Res.InterventionAnyway := 1.0 - Res.PassChance
  else
    Res.InterventionAnyway := 1.0 - Exp(-EventPerYear[Inp.History] * Inp.HorizonYears);

  { ---- both strategies at the horizon ---- }
  Res.ConsSepsis := CumulativeRisk(Inp, Res, False, 0, Inp.HorizonYears);
  Res.ConsCriticalCare := CumulativeRisk(Inp, Res, False, 1, Inp.HorizonYears);
  Res.ConsDeath := CumulativeRisk(Inp, Res, False, 2, Inp.HorizonYears);
  Res.SurgSepsis := CumulativeRisk(Inp, Res, True, 0, Inp.HorizonYears);
  Res.SurgCriticalCare := CumulativeRisk(Inp, Res, True, 1, Inp.HorizonYears);
  Res.SurgDeath := CumulativeRisk(Inp, Res, True, 2, Inp.HorizonYears);
  Res.BreakEvenSepsis := BreakEven(Inp, Res, 0);
  Res.BreakEvenDeath := BreakEven(Inp, Res, 2);

  { ---- warnings ---- }
  if Inp.Urine = ucPositiveUntreated then
    Warn('Untreated positive urine culture: treat before an elective ureteroscopy.');
  if Inp.Urine = ucUnknown then
    Warn('No pre-operative urine culture: send one.');
  if Inp.Stent = stOver3 then
    Warn('Stent in for over 3 months: sepsis after ureteroscopy rose to 9.2 % (Nevo). '
       + 'It also has to be changed or removed.')
  else if Inp.Stent in [st1to2, st2to3] then
    Warn('Stent in for over a month: sepsis after ureteroscopy rose from 1 % to about 5 % (Nevo).');
  if (Inp.Stent <> stNone) then
    Warn('A stent is in, so leaving things as they are is not a lasting option.');
  if Inp.History = shSepsisICU then
    Warn('Previous urosepsis needed critical care: arrange a critical care bed and '
       + 'microbiology advice on prophylaxis.');
  if Inp.IHD = ihdRecent then
    Warn('Cardiac event or coronary stent within 3 months: defer elective surgery '
       + 'if the stone allows; the figures here do not allow for it.');
  if Inp.Valve = vdSevereAS then
    Warn('Severe aortic stenosis: recent echocardiogram and cardiology opinion; '
       + 'not in the Revised Cardiac Risk Index, odds doubled here.');
  if Inp.Valve = vdSevereOther then
    Warn('Severe valve disease: recent echocardiogram; not in the cardiac estimate.');
  if Inp.BMI >= 40 then
    Warn('BMI 40 or more: airway risk four times the average (NAP4); screen for sleep apnoea.');
  if Inp.Diabetes <> dmNone then
    Warn('Diabetes: check HbA1c (elective surgery is usually deferred above 69 mmol/mol).');
  if Res.ImpliedASA > Inp.ASA then
    Warn(Format('The conditions entered imply ASA %d or more, but ASA %d is chosen: '
       + 'mortality here uses ASA %d.', [Res.ImpliedASA, Inp.ASA, Inp.ASA]));
  if (Inp.Site = ssUreter) and (Inp.History in [shSepsisWard, shSepsisICU])
     and (Inp.Stent = stNone) and Inp.Obstructed then
    Warn('Obstructed ureter with a history of sepsis and no drainage: if infection '
       + 'is active now this is an emergency for decompression, not for laser.');
  if Minutes > 90 then
    Warn('Operating time over 90 minutes: consider staging.');
  Result := Res;
end;

end.
