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

unit uRLSControl;

{*******************************************************************************

    A self-tuning controller: recursive least squares identification of an
    ARX model of the plant (Bierman's U-D factorisation, after Wellstead
    and Zarrop, "Self-Tuning Systems", p168/p180) followed by a pole
    placement design solved afresh at every sample.

    Ported onto newVM from Dr H. Dent's Delphi units RLS.PAS (2 Jan 1993),
    POLYMATH.PAS and SIMEQSOL.PAS, as used by the PD_PK_Demo FireMonkey
    program. What changed in the port, and what deliberately did not:

    - The three units' globals (theta, the covariance factors, the y/u/r
      stores, the F, G and H polynomials) are the fields of one
      TRLSController object, so a simulation can be reset or two run side
      by side. EquationSolve is Update, RLSReset is Reset.
    - Theta, the data vector X, the Kalman gain L and the diagonal D are
      newVM column vectors and U a newVM matrix. In UDFactor f = U'x is a
      MatMult and g = D.f an elementwise product; the modelling error is
      y - x'theta by MatMult; theta := theta + L*epsilon by the operators.
      The Bierman update of U and D itself is a recurrence and stays a
      loop.
    - SIMEQSOL's hand-written LU solve of the pole-placement (Diophantine)
      equations is newVM's LinearSolve. SIMEQSOL gave up when a pivot fell
      below 1e-6, leaving the previous F, G and H in force; the same test
      is made here on the diagonal of the LU factor LinearSolve leaves in A.
    - POLYMATH's polynomials (a 13-element array with the degree in
      element 0) are a TQPoly: the degree and a newVM row vector of
      coefficients in q^-1, coefficient i at column i. Only what the
      controller used is kept: clip, multiply, evaluate at q = 1.
      PolyAdd's loop bug (i := 1 - 1) therefore never comes into it: the
      one live call had source and destination the same.
    - The model orders, the initial theta, the forgetting factor, the dead
      zone and the 0.2 gain threshold for the random walk are the
      original's. So is the arrangement of the Sylvester matrix, which
      puts B's coefficients one row lower than a textbook A.F + B.G = T
      would (it solves A.F + q^-1.B.G = T), with the regressor and the
      control law offset to match (but see AlignedTiming below).
    - RandWalk is kept as it ran, not as it reads. "for i := 1 to
      NumParams do d[1] := d[1] + walksize" adds NumParams*WalkSize (0.6)
      to the first covariance element only; d[i] was surely meant.
      Changing it would change the controller, so it is left, and flagged
      here. Set RandomWalkAll to try the other reading.
    - GainSign is new, and off unless asked for: see its declaration.
    - ScaledPivots is new too, and off unless asked for.
    - AlignedTiming is new and ON by default: it corrects the original's
      timing, and False gives the original's back. The original's
      arrangement is one sample out: the
      regressor pairs y(t) with u(t-2) and u(t-3) counting the rate that
      has just run as u(t), and the control law then works out "u(t)" from
      u(t-1), u(t-2) on the same count - but that rate has already been
      given, and the answer is used for the next cycle. The loop therefore
      has one more sample of delay than the design A F + q^-1 B G = T
      allows for. An estimator that begins from a rough guess learns its
      way round that; an accurate model put in from the start does not
      (the pump sat at its limit). AlignedTiming counts the rate about to
      be chosen as u(t), so the rate that has just run is u(t-1): the
      regressor and the law both move up one, and design and loop agree.
      What it does to the tracking, drug by drug, is in uPKPDSim.pas.

    - CancelTolerance is new, pole placement only, and off (0) unless
      asked for. The pole-placement equations are singular when A and B
      have a common factor and badly conditioned when they nearly have;
      the original, and this port until now, only noticed afterwards (the
      pivot test) and kept the previous design. B here has one zero, so
      there can be one common factor at most: with a tolerance set, a real
      root of A within it of B's zero, and inside the unit circle, is
      divided out of A and the zero dropped from B before the design, the
      controller being designed for what is left. An unstable common
      factor is never cancelled. What it did to the tracking is in
      uPKPDSim.pas.
    - ExtraDelay is new: the usual adjustment of pole placement for
      open-loop delay, the model's numerator multiplied by q^-n. The loop
      as it stands has two samples of delay and the model two (B starts at
      q^-1 and the design is for q^-1.B); ExtraDelay adds n to both laws.
      (MaxExtraDelay is 16: the monitor's 120 s at 90 years is 12.)
      PlausibleFactor, also new, is described at its declaration. Both
      are measured in uPKPDSim.pas.
    - FilteredEstimator is new and off unless asked for. The original fits
      A.y = B.u to the signals as measured, which has no place for a
      resting level: a BIS of 93 with the pump off can only be had by
      A(1) = 0, so the estimate is pulled about by the level as much as
      by the patient's response. With FilteredEstimator the same theta is
      fitted to A.dy = B.du, the increments of y and u after 1/C (the
      predictive law's filter, which keeps the differencing from handing
      the estimator nothing but noise). Measured in uPKPDSim.pas.
    - The predictive law (Law = clPredictive) is new. It was asked for as
      "GPP", Lelic and Zarrop's generalized pole placement (Int. J.
      Control 46, 1987), but that paper was not to hand and this is NOT a
      reproduction of it: it is a multi-step predictive law of the same
      family, written from first principles, and should be checked
      against the paper before being called GPP. What it does, at each
      sample, with the model in force
         A y(t) = (th5 q^-2 + th6 q^-3) u(t),  u(t) the rate about to run
      (the AlignedTiming count, whatever that switch says):
        1. The model is taken in incremental form, A.D y = B.D u + C e
           with D = 1 - q^-1, which is what gives integral action, and
           C = (1 - Pole q^-1)^PoleCount the observer polynomial: these
           are closed-loop poles, placed exactly. y and D u are filtered
           by 1/C (PredFilterUpdate).
        2. The free response f(j), j = 1..Horizon, is the filtered model
           run on with no further change of rate, multiplied back by C.
        3. s(j) is the response to one unit change of rate made now.
        4. The ControlHorizon changes of rate du are those minimising
             sum over j = 2..Horizon of (r(j) - f(j) - sum s(j-k) du(k))^2
               + rho . sum du(k)^2
           where r(j) = w - Pole^j (w - y(t)) runs from the measurement
           to the set point w at the pole (with ExtraDelay n it starts
           n samples on, from the free response there, and the sum runs
           from 2 + n to Horizon + n), and rho is ControlWeight times
           the mean diagonal of S'S, so that the weight means the same
           whatever the units. The first change is applied; the rate is
           never below 0.
      Nothing is solved that can be singular for want of A and B being
      coprime, so no pivot test. GainSign is honoured: an estimate whose
      gain has the wrong sign is not used and the last good one stays in
      force. Results against the pole placement law are in uPKPDSim.pas.

    The model identified is
       A(q^-1) y(t) = B(q^-1) u(t) + e(t)
       A = 1 - th1 q^-1 - .. - th4 q^-4,   B = th5 q^-1 + th6 q^-2
    and the control law  F u(t) = H r(t) - G y(t),  with F and G from
       A F + q^-1 B G = T,   T = 1 - Pole q^-1,   H = T(1)/B(1)
    so the closed loop has its pole at z = Pole (0.7 in the original) and
    unit gain from the set point r at steady state.

*******************************************************************************}

{$mode delphi}{$H+}

interface

uses
  SysUtils, Math, newVM;

const
  Na = 4;    // degree of the A polynomial
  Nb = 2;    // degree of the B polynomial
  Tau = 1;   // minimum delay, in samples
  // the original's Nd = -1 and Nc = 0 (no noise polynomial) leave
  // NumParams = Na+Nb-Tau+Nc+Nd+2
  NumParams = Na + Nb - Tau + 1;
  MaxStore = 24;
  MaxOrder = 26;
  PredHist = 24;       // samples of filtered history the predictive law keeps
  MaxHorizon = 360;    // an hour of pump cycles
  MaxControlHorizon = 6;
  MaxExtraDelay = 16;

type
  // The last MaxStore+1 values of a signal: Prev(0) is the newest.
  TStore = record
    Index: Integer;
    Line: array[0..MaxStore] of Double;
    procedure Init;
    procedure NewValue(V: Double);
    function Prev(d: Integer): Double;
  end;

  // A polynomial in q^-1: C[0,i] is the coefficient of q^-i, for i up to
  // Deg. Deg = -1 is the null polynomial.
  TQPoly = record
    Deg: Integer;
    C: TVMobj;      // 1 x (MaxOrder+1)
  end;

  { TRLSController }

  // The control law: the original's pole placement, or the multi-step
  // predictive law described in the header.
  TControlLaw = (clPolePlacement, clPredictive);
  TThetaArray = array[0..NumParams - 1] of Double;

  TRLSController = class
  private
    FYf, FDuf: array[0..PredHist - 1] of Double;   // filtered y and delta-u, newest first
    FPredReady: Boolean;
    FGoodTheta: array[0..NumParams - 1] of Double;
    FHaveGood: Boolean;
    FCancelCount: Integer;
    FY, FU, FR, FE: TStore;
    FTheta, FX, FL, FD: TVMobj;   // NumParams x 1
    FUMat: TVMobj;                // NumParams x NumParams, strictly upper
    FF, FG, FH: TQPoly;
    FNumSamples: Integer;
    FEpsilon, FModelOutput, FTrace: Double;
    FTuned, FSolved: Boolean;
    procedure UDFactor;
    function Identify: Double;
    procedure AssignPolys(out A, B, C: TQPoly);
    procedure PolySynthesis(const R, S, C, Ct: TQPoly);
    function ControlOutput: Double;
    procedure RandWalk;
    function GetTheta(i: Integer): Double;
    function UShift: Integer;
    function XDelay: Integer;
    function ThetaArray: TThetaArray;
    function CancelCommonFactor(var A, B: TQPoly): Boolean;
    procedure PredFilterUpdate;
    function PredictiveOutput: Double;
    procedure PredPolys(out c: array of Double; out nc: Integer);
  public
    // settings: change them before Reset or between samples
    Lambda: Double;        // forgetting factor (0.999)
    DeadZone: Double;      // no update while DeadZone*|epsilon| < y (200)
    Pole: Double;          // closed-loop pole, T = 1 - Pole q^-1 (0.7)
    // Not in the original: T = (1 - Pole q^-1)^PoleCount. 1 (the default)
    // is the original's T, which leaves every other closed-loop pole at
    // the origin; more of them at Pole make a gentler controller. Limited
    // at each design to one less than the order of the closed loop, the
    // most the pole-placement equations as arranged here can take.
    PoleCount: Integer;
    // Not in the original: pole placement only. When B's zero lies within
    // CancelTolerance of a real root of A inside the unit circle, the pair
    // is taken out of both before the design (see the header). 0 (the
    // default) never cancels.
    CancelTolerance: Double;
    // Not in the original: whole samples of delay in the plant beyond the
    // two the loop itself has (a slow monitor, say). The numerator of the
    // model is moved back by that many samples - in the regressor, in the
    // pole-placement design (B gains that many leading zeros, and F as
    // many more terms) and in the predictive law (its first output
    // reached moves out). 0 to MaxExtraDelay; 0 by default.
    ExtraDelay: Integer;
    // Predictive law only. Above 1, an estimate is used only if its
    // response to a change of rate, at the end of the horizon, is within
    // this factor either way of the response of InitialTheta - for when
    // InitialTheta is a model worth trusting (uPKPDSim sets it with the
    // model-derived start). Otherwise the last estimate that passed stays
    // in force. 0 (the default): no such test.
    PlausibleFactor: Double;
    // Not in the original. True: the model is fitted to the increments of
    // y and u after both have been through 1/C, the predictive law's
    // filter - A.dy = B.du, which is the model that law predicts with,
    // and in which a resting level of y (a BIS of 93 with the pump off)
    // and slow drift do not appear. False (the default): the original's
    // fit of A.y = B.u to the signals as measured. See the header.
    FilteredEstimator: Boolean;
    // With FilteredEstimator: no update while the (filtered) error is
    // inside +-DeadBand, in place of the original's relative dead zone.
    DeadBand: Double;
    // D at Reset for the two b's is InitialCovariance times this (1).
    CovarianceBScale: Double;
    // No update of the estimate for this many samples after Reset (0):
    // for an induction dose, whose effect on the BIS is far from the
    // small-signal response the model describes.
    HoldSamples: Integer;
    // The predictive law's settings (see the header)
    Law: TControlLaw;          // clPolePlacement
    Horizon: Integer;          // N2, samples ahead the cost runs to (12)
    ControlHorizon: Integer;   // NU, future moves the pump is allowed (1)
    ControlWeight: Double;     // weight on the moves, relative to the plant (0.03)
    InitialCovariance: Double;   // D at Reset (1)
    RandomWalkAll: Boolean;      // see the RandWalk note in the header
    // Not in the original: +1 or -1 says which way the plant is known to
    // respond (its steady-state gain B(1)/A(1)), and a design from a model
    // with the other sign is not adopted - the last good F, G and H stay
    // in force. 0 (the default) is the original's behaviour. See the note
    // in uPKPDSim.pas on why effect-site control needs it.
    GainSign: Integer;
    // Not in the original either: True divides B's columns of the
    // pole-placement matrix by B's largest coefficient before the solve,
    // so the 1e-6 pivot test does not depend on the units of the input.
    // False (the default) is the original's test.
    ScaledPivots: Boolean;
    // True (the default): the rate that has just run is u(t-1), not u(t)
    // - see the header. False is the original's arrangement.
    AlignedTiming: Boolean;
    InitialTheta: array[0..NumParams - 1] of Double;
    constructor Create;
    procedure Reset;
    // One sample. yt: the measured output now; ut: the input that has just
    // been applied; rt: the set point. Returns the next input (never < 0).
    function Update(yt, ut, rt: Double): Double;
    property Epsilon: Double read FEpsilon;          // modelling error
    property ModelOutput: Double read FModelOutput;  // the model's y
    property Tuned: Boolean read FTuned;             // inside the dead zone
    property Solved: Boolean read FSolved;   // last pole placement solved
    property Trace: Double read FTrace;              // sum of D
    property Theta[i: Integer]: Double read GetTheta;
    property NumSamples: Integer read FNumSamples;
    // designs so far in which a common factor was cancelled
    property CancelCount: Integer read FCancelCount;
  end;

implementation

{ TStore }

procedure TStore.Init;
var
  i: Integer;
begin
  Index := 0;
  for i := 0 to MaxStore do Line[i] := 0;
end;

procedure TStore.NewValue(V: Double);
begin
  Line[Index] := V;
  Index := (Index + 1) mod (MaxStore + 1);
end;

function TStore.Prev(d: Integer): Double;
begin
  result := Line[(Index + MaxStore - d) mod (MaxStore + 1)];
end;

{ polynomials in q^-1 }

function PolyNull: TQPoly;
begin
  result.Deg := -1;
  result.C := TVMobj.Create(1, MaxOrder + 1);
end;

// The Euclidean norm of the coefficients (0 for the null polynomial).
function PolyNorm(const P: TQPoly): Double;
begin
  if P.Deg < 0 then result := 0
  else result := Norm(SubMatrix(P.C, 0, 0, 1, P.Deg + 1));
end;

// POLYMATH's PolyClip: a coefficient a thousand times smaller than the
// norm becomes zero, and the degree falls while the last one is zero.
procedure PolyClip(var P: TQPoly);
const
  Threshold = 1000;
var
  Size: Double;
  i: Integer;
begin
  if P.Deg = 0 then Size := 1e-6 else Size := PolyNorm(P);
  for i := P.Deg downto 0 do
    if Abs(P.C[0, i]) * Threshold <= Size then begin
      P.C[0, i] := 0;
      if i = P.Deg then Dec(P.Deg);
    end;
end;

function PolyMul(const A, B: TQPoly): TQPoly;
var
  i, j: Integer;
begin
  result := PolyNull;
  if (A.Deg < 0) or (B.Deg < 0) then Exit;
  assert(A.Deg + B.Deg <= MaxOrder, 'uRLSControl PolyMul : product exceeds MaxOrder');
  result.Deg := A.Deg + B.Deg;
  for i := 0 to A.Deg do
    for j := 0 to B.Deg do
      result.C[0, i + j] := result.C[0, i + j] + A.C[0, i] * B.C[0, j];
end;

// The value at q = 1 (zero frequency): the sum of the coefficients.
function PolyAtOne(const P: TQPoly): Double;
var
  i: Integer;
begin
  result := 0;
  for i := 0 to P.Deg do result := result + P.C[0, i];
end;

{ TRLSController }

constructor TRLSController.Create;
const
  Theta0: array[0..NumParams - 1] of Double = (0.4, 0.08, -0.45, 0.33, -0.001, 0);
var
  i: Integer;
begin
  inherited Create;
  Lambda := 0.999;
  DeadZone := 200;
  Pole := 0.7;
  PoleCount := 1;
  CancelTolerance := 0;
  ExtraDelay := 0;
  PlausibleFactor := 0;
  FilteredEstimator := False;
  DeadBand := 0;
  CovarianceBScale := 1;
  HoldSamples := 0;
  Law := clPolePlacement;
  Horizon := 12;
  ControlHorizon := 1;
  ControlWeight := 0.03;
  InitialCovariance := 1;
  RandomWalkAll := False;
  GainSign := 0;
  ScaledPivots := False;
  AlignedTiming := True;
  for i := 0 to NumParams - 1 do InitialTheta[i] := Theta0[i];
  Reset;
end;

procedure TRLSController.Reset;
var
  i: Integer;
begin
  FY.Init; FU.Init; FR.Init; FE.Init;
  FNumSamples := 0;
  // The original set U's diagonal to 5 at reset, but the Bierman update
  // never reads or writes the diagonal (U is unit upper triangular by
  // definition), so here it is simply left zero and U holds the strictly
  // upper part - which is what lets f = x + U'x be one MatMult.
  FUMat := TVMobj.Create(NumParams, NumParams);
  FD := TVMobj.Create(NumParams, 1);
  FL := TVMobj.Create(NumParams, 1);
  FX := TVMobj.Create(NumParams, 1);
  FTheta := TVMobj.Create(NumParams, 1);
  for i := 0 to NumParams - 1 do begin
    FD[i, 0] := InitialCovariance;
    if i >= Na then FD[i, 0] := InitialCovariance * CovarianceBScale;
    FTheta[i, 0] := InitialTheta[i];
  end;
  FF := PolyNull; FG := PolyNull; FH := PolyNull;
  FEpsilon := 0; FModelOutput := 0; FTrace := 0;
  FTuned := False; FSolved := False;
  FPredReady := False;
  FHaveGood := False;
  FCancelCount := 0;
end;

// B = b1 q^-1 + b2 q^-2 has one zero, z0 = -b2/b1. If A has a real root r
// within CancelTolerance of it and inside the unit circle, divides
// (1 - r q^-1) out of A and the zero out of B (B becomes b1 q^-1: the pair
// is replaced by 1, its value away from zero frequency) and returns True.
function TRLSController.CancelCommonFactor(var A, B: TQPoly): Boolean;
var
  z0, r, p, dp, step: Double;
  i, n, it, d: Integer;
  Reduced: TQPoly;
begin
  result := False;
  n := A.Deg;
  d := XDelay;
  if (CancelTolerance <= 0) or (B.Deg <> 2 + d) or (n < 2) or (B.C[0, 1 + d] = 0) then Exit;
  z0 := -B.C[0, 2 + d] / B.C[0, 1 + d];
  // Newton from z0 on p(z) = z^n A(1/z) = sum A[i] z^(n-i)
  r := z0;
  for it := 1 to 30 do begin
    p := 0; dp := 0;
    for i := 0 to n do begin
      dp := dp * r + p;
      p := p * r + A.C[0, i];
    end;
    if dp = 0 then Exit;
    step := p / dp;
    r := r - step;
    if Abs(r - z0) > CancelTolerance then Exit;   // no root that near
    if Abs(step) < 1e-12 then Break;
  end;
  if Abs(step) >= 1e-12 then Exit;
  if Abs(r) >= 1 then Exit;       // an unstable pair must not be cancelled
  Reduced := PolyNull;
  Reduced.Deg := n - 1;
  Reduced.C[0, 0] := 1;
  for i := 1 to n - 1 do Reduced.C[0, i] := A.C[0, i] + r * Reduced.C[0, i - 1];
  A := Reduced;
  B.C[0, 2 + d] := 0;
  B.Deg := 1 + d;
  Inc(FCancelCount);
  result := True;
end;

// The predictive law's filter polynomial (1 - Pole q^-1)^PoleCount, at
// most the fifth power.
procedure TRLSController.PredPolys(out c: array of Double; out nc: Integer);
var
  i, j: Integer;
begin
  nc := EnsureRange(PoleCount, 1, 5);
  c[0] := 1;
  for i := 1 to 5 do c[i] := 0;
  for i := 1 to nc do
    for j := i downto 1 do c[j] := c[j] - Pole * c[j - 1];
end;

// Moves the filtered histories on one sample: yf = y/C at time t and
// duf = (u(t-1) - u(t-2))/C. Run at every sample whichever law is in
// force, so the laws can be changed over in mid-run.
procedure TRLSController.PredFilterUpdate;
var
  c: array[0..5] of Double;
  nc, i: Integer;
  C1, v: Double;
begin
  PredPolys(c, nc);
  if not FPredReady then begin
    // as if the first measurement had been there for ever, the pump off
    C1 := 0;
    for i := 0 to nc do C1 := C1 + c[i];
    for i := 0 to PredHist - 1 do begin
      FYf[i] := FY.Prev(0) / C1;
      FDuf[i] := 0;
    end;
    // ... until the rate that has just run, which is a move from nothing
    // (an induction dose starts with the run; without this its start was
    // never seen and its end looked like a fall from a steady rate)
    FDuf[0] := FU.Prev(0);
    FPredReady := True;
    Exit;
  end;
  for i := PredHist - 1 downto 1 do begin
    FYf[i] := FYf[i - 1];
    FDuf[i] := FDuf[i - 1];
  end;
  v := FY.Prev(0);
  for i := 1 to nc do v := v - c[i] * FYf[i];
  FYf[0] := v;
  v := FU.Prev(0) - FU.Prev(1);
  for i := 1 to nc do v := v - c[i] * FDuf[i];
  FDuf[0] := v;
end;

// The predictive law: see the header. Returns the rate for the cycle
// about to start.
function TRLSController.PredictiveOutput: Double;
var
  N1: Integer;   // the first output the move about to be made can reach
  c: array[0..5] of Double;
  at: array[0..Na + 1] of Double;       // A.(1 - q^-1)
  yf, duf, s: array[-PredHist..MaxHorizon] of Double;
  f: array[1..MaxHorizon] of Double;
  G, M, V, E: TVMobj;
  nc, i, j, k, N2, NU, Rows, d: Integer;
  b0, b1, ASum, BSum, w, Alpha, r, Tr, Start, SEst, SRef: Double;
  Good: Boolean;

  // the response N samples after a unit change of rate, for a theta
  function StepAt(const Th: array of Double; N: Integer): Double;
  var
    a2: array[0..Na + 1] of Double;
    x: array[-PredHist..MaxHorizon] of Double;
    ii, jj: Integer;
  begin
    a2[0] := 1;
    for ii := 1 to Na do a2[ii] := -Th[ii - 1];
    a2[Na + 1] := 0;
    for ii := Na + 1 downto 1 do a2[ii] := a2[ii] - a2[ii - 1];
    for jj := -PredHist to -1 do x[jj] := 0;
    for jj := 0 to N do begin
      x[jj] := 0;
      if jj = 2 + XDelay then x[jj] := Th[Na];
      if jj = 3 + XDelay then x[jj] := Th[Na + 1];
      for ii := 1 to Na + 1 do x[jj] := x[jj] - a2[ii] * x[jj - ii];
    end;
    result := x[N];
  end;

begin
  result := FU.Prev(0);
  // the model in force: the newest estimate unless it has the wrong sign
  ASum := 1;
  for i := 0 to Na - 1 do ASum := ASum - FTheta[i, 0];
  BSum := FTheta[Na, 0] + FTheta[Na + 1, 0];
  Good := (BSum <> 0) and ((GainSign = 0) or (Sign(BSum * ASum) = Sign(GainSign)));
  if Good and (PlausibleFactor > 1) then begin
    k := EnsureRange(Horizon + XDelay, 2 + XDelay, MaxHorizon);
    SEst := StepAt(ThetaArray, k);
    SRef := StepAt(InitialTheta, k);
    Good := (SRef <> 0) and (SEst / SRef > 1 / PlausibleFactor) and
      (SEst / SRef < PlausibleFactor);
  end;
  if Good then begin
    for i := 0 to NumParams - 1 do FGoodTheta[i] := FTheta[i, 0];
    FHaveGood := True;
  end;
  FSolved := False;
  if not FHaveGood then Exit;

  PredPolys(c, nc);
  at[0] := 1;
  for i := 1 to Na do at[i] := -FGoodTheta[i - 1];
  at[Na + 1] := 0;
  for i := Na + 1 downto 1 do at[i] := at[i] - at[i - 1];
  b0 := FGoodTheta[Na];
  b1 := FGoodTheta[Na + 1];
  d := XDelay;
  N1 := 2 + d;
  N2 := EnsureRange(Horizon + d, N1, MaxHorizon);
  NU := EnsureRange(ControlHorizon, 1, Min(MaxControlHorizon, N2 - N1 + 1));

  // free response: the filtered model run on with no further moves
  for k := 0 to PredHist - 1 do yf[-k] := FYf[k];
  for k := 0 to PredHist - 2 do duf[-1 - k] := FDuf[k];
  duf[-PredHist] := 0;
  for j := 0 to N2 do begin
    duf[j] := 0;
    for i := 1 to nc do duf[j] := duf[j] - c[i] * duf[j - i];
  end;
  for j := 1 to N2 do begin
    yf[j] := b0 * duf[j - 2 - d] + b1 * duf[j - 3 - d];
    for i := 1 to Na + 1 do yf[j] := yf[j] - at[i] * yf[j - i];
    f[j] := 0;
    for i := 0 to nc do f[j] := f[j] + c[i] * yf[j - i];
  end;
  // response to one unit move made now
  for j := -PredHist to -1 do s[j] := 0;
  for j := 0 to N2 do begin
    s[j] := 0;
    if j = 2 + d then s[j] := b0;
    if j = 3 + d then s[j] := b1;
    for i := 1 to Na + 1 do s[j] := s[j] - at[i] * s[j - i];
  end;

  Rows := N2 - N1 + 1;
  G := TVMobj.Create(Rows, NU);
  E := TVMobj.Create(Rows, 1);
  w := FR.Prev(0);
  Alpha := 1;
  if d = 0 then Start := FY.Prev(0) else Start := f[d];
  for j := d + 1 to N2 do begin
    Alpha := Alpha * Pole;
    if j >= N1 then begin
      // the reference: to the set point at Pole, from the measurement
      // or, with extra delay, from where the output will be when the
      // move about to be made can first reach it
      r := w - Alpha * (w - Start);
      E[j - N1, 0] := r - f[j];
      for k := 0 to NU - 1 do
        if j - k >= 0 then G[j - N1, k] := s[j - k];
    end;
  end;
  M := MatMult(G.Transpose, G);
  Tr := 0;
  for k := 0 to NU - 1 do Tr := Tr + M[k, k];
  if Tr <= 0 then Exit;
  for k := 0 to NU - 1 do M[k, k] := M[k, k] + ControlWeight * Tr / NU;
  V := MatMult(G.Transpose, E);
  if LinearSolve(M, V) <> 0 then Exit;
  FSolved := True;
  result := FU.Prev(0) + V[0, 0];
  if result < 0 then result := 0;
end;

function TRLSController.ThetaArray: TThetaArray;
var
  i: Integer;
begin
  for i := 0 to NumParams - 1 do result[i] := FTheta[i, 0];
end;

function TRLSController.XDelay: Integer;
begin
  result := EnsureRange(ExtraDelay, 0, MaxExtraDelay);
end;

function TRLSController.UShift: Integer;
begin
  if AlignedTiming then result := 1 else result := 0;
end;

function TRLSController.GetTheta(i: Integer): Double;
begin
  result := FTheta[i, 0];
end;

// Bierman's U-D factorised covariance update for the data vector FX, with
// forgetting factor Lambda. Leaves the Kalman gain in FL.
procedure TRLSController.UDFactor;
var
  f, g: TVMobj;
  beta, mu: array[0..NumParams - 1] of Double;
  i, j: Integer;
  UOld: Double;
begin
  f := FX + MatMult(FUMat.Transpose, FX);   // f = U'x, U unit upper
  g := FD * f;                              // g = D f (elementwise)

  beta[0] := Lambda + f[0, 0] * g[0, 0];
  FD[0, 0] := FD[0, 0] / beta[0];
  mu[0] := -f[0, 0] / beta[0];
  for j := 1 to NumParams - 1 do begin
    beta[j] := beta[j - 1] + f[j, 0] * g[j, 0];
    FD[j, 0] := FD[j, 0] * beta[j - 1] / (beta[j] * Lambda);
    mu[j] := -f[j, 0] / beta[j - 1];
    for i := 0 to j - 1 do begin
      UOld := FUMat[i, j];
      FUMat[i, j] := UOld + g[i, 0] * mu[j];
      g[i, 0] := g[i, 0] + UOld * g[j, 0];
    end;
  end;
  FL := g / beta[NumParams - 1];
end;

// Forms the data vector from the stores, finds the modelling error and,
// outside the dead zone, updates theta. Returns the model's output.
function TRLSController.Identify: Double;
var
  i: Integer;
begin
  if FilteredEstimator then begin
    for i := 1 to Na do FX[i - 1, 0] := FYf[i] - FYf[i + 1];
    for i := 1 to Nb - Tau + 1 do FX[Na + i - 1, 0] := FDuf[i + Tau - UShift + XDelay];
    FEpsilon := FYf[0] - FYf[1] - MatMult(FX.Transpose, FTheta)[0, 0];
    FE.NewValue(FEpsilon);
    FTuned := (Abs(FEpsilon) < DeadBand) or (FNumSamples <= HoldSamples);
  end else begin
    for i := 1 to Na do FX[i - 1, 0] := FY.Prev(i);
    for i := 1 to Nb - Tau + 1 do FX[Na + i - 1, 0] := FU.Prev(i + Tau - UShift + XDelay);

    FEpsilon := FY.Prev(0) - MatMult(FX.Transpose, FTheta)[0, 0];
    FE.NewValue(FEpsilon);

    // tuned while the error is under 1/DeadZone of the output (0.5 %)
    FTuned := (DeadZone * Abs(FEpsilon) < FY.Prev(0)) or (FNumSamples <= HoldSamples);
  end;
  if not FTuned then begin
    FTrace := 0;
    for i := 0 to NumParams - 1 do FTrace := FTrace + FD[i, 0];
    UDFactor;
    FTheta := FTheta + FL * FEpsilon;
  end;
  if FilteredEstimator then result := FY.Prev(0) - FEpsilon
  else result := MatMult(FX.Transpose, FTheta)[0, 0];
end;

// A, B and C (the noise polynomial, 1 here) from theta, clipped.
procedure TRLSController.AssignPolys(out A, B, C: TQPoly);
var
  i: Integer;
begin
  A := PolyNull; B := PolyNull; C := PolyNull;
  A.Deg := Na;
  A.C[0, 0] := 1;
  for i := 1 to Na do A.C[0, i] := -FTheta[i - 1, 0];
  B.Deg := Nb + XDelay;
  for i := Tau to Nb do B.C[0, i + XDelay] := FTheta[Na + i - Tau, 0];   // B[0..Tau-1+XDelay] = 0
  C.Deg := 0;
  C.C[0, 0] := 1;
  PolyClip(A); PolyClip(B); PolyClip(C);
end;

// Pole placement. Called as the original was, with R = B and S = A: solves
// for F (monic, degree of R) and G (degree of S less one) and sets
// H = C.T(1)/R(1). F, G and H are left as they were if the equations are
// singular or nearly so.
procedure TRLSController.PolySynthesis(const R, S, C, Ct: TQPoly);
var
  i, j, Shift, Order, FDegree, GDegree, Row: Integer;
  M, Rhs: TVMobj;
  R1, Gain, MinPivot, RScale: Double;
begin
  FSolved := False;
  FDegree := R.Deg;
  GDegree := S.Deg - 1;
  Order := S.Deg + R.Deg;
  // B clipped away to nothing: the original's matrix was then singular
  if (FDegree < 1) or (GDegree < 0) or (Order < Ct.Deg) then Exit;
  R1 := PolyAtOne(R);
  if R1 = 0 then Exit;
  if (GainSign <> 0) and (Sign(R1 * PolyAtOne(S)) <> Sign(GainSign)) then Exit;

  RScale := 1;
  if ScaledPivots then begin
    RScale := 0;
    for i := 0 to R.Deg do RScale := Max(RScale, Abs(R.C[0, i]));
    if RScale = 0 then Exit;
  end;

  M := TVMobj.Create(Order, Order);
  Rhs := TVMobj.Create(Order, 1);
  // F's columns: S shifted down one row per column
  for j := 0 to FDegree - 1 do
    for i := 0 to Order - 1 do begin
      Row := i + j;
      if Row <= Order - 1 then M[Row, j] := S.C[0, i];
    end;
  // G's columns: R likewise
  Shift := 0;
  for j := FDegree to Order - 1 do begin
    for i := 0 to Order - 1 do begin
      Row := i + Shift;
      if Row <= Order - 1 then M[Row, j] := R.C[0, i] / RScale;
    end;
    Inc(Shift);
  end;
  // right-hand side: Ct - S, from q^-1 on; the last row's is 0
  for i := 1 to Order - 1 do Rhs[i - 1, 0] := Ct.C[0, i] - S.C[0, i];

  if LinearSolve(M, Rhs) <> 0 then Exit;
  MinPivot := Abs(M[0, 0]);
  for i := 1 to Order - 1 do MinPivot := Min(MinPivot, Abs(M[i, i]));
  if MinPivot < 1e-6 then Exit;

  FF := PolyNull;
  FF.Deg := FDegree;
  FF.C[0, 0] := 1;
  for i := 1 to FDegree do FF.C[0, i] := Rhs[i - 1, 0];
  FG := PolyNull;
  FG.Deg := GDegree;
  for i := 0 to GDegree do FG.C[0, i] := Rhs[FDegree + i, 0] / RScale;
  Gain := PolyAtOne(Ct) / PolyAtOne(C) / R1;   // T(1)/R(1): Ct = T.C
  FH := PolyNull;
  FH.Deg := C.Deg;
  for i := 0 to C.Deg do FH.C[0, i] := C.C[0, i] * Gain;
  FSolved := True;
end;

// F u = H r - G y, for the newest u.
function TRLSController.ControlOutput: Double;
var
  i: Integer;
begin
  result := 0;
  for i := 1 to FF.Deg do result := result - FF.C[0, i] * FU.Prev(i - UShift);
  for i := 0 to FH.Deg do result := result + FH.C[0, i] * FR.Prev(i);
  for i := 0 to FG.Deg do result := result - FG.C[0, i] * FY.Prev(i);
  if result < 0 then result := 0;
end;

// A random walk in the covariance estimate, to keep the estimator awake.
// See the header for why the default adds everything to D[0].
procedure TRLSController.RandWalk;
const
  WalkSize = 0.1;
var
  i: Integer;
begin
  if RandomWalkAll then
    for i := 0 to NumParams - 1 do FD[i, 0] := FD[i, 0] + WalkSize
  else
    FD[0, 0] := FD[0, 0] + NumParams * WalkSize;
end;

function TRLSController.Update(yt, ut, rt: Double): Double;
var
  A, B, C, T, T1, Ct: TQPoly;
  i: Integer;
begin
  Inc(FNumSamples);
  FY.NewValue(yt);
  FR.NewValue(rt);
  FU.NewValue(ut);

  if FilteredEstimator then begin
    PredFilterUpdate;
    if FNumSamples > Na + 2 then FModelOutput := Identify;
  end else begin
    if FNumSamples > Na then FModelOutput := Identify;
    PredFilterUpdate;
  end;
  if Law = clPredictive then begin
    if Abs(FL[0, 0]) > 0.2 then RandWalk;
    result := PredictiveOutput;
    Exit;
  end;
  AssignPolys(A, B, C);
  CancelCommonFactor(A, B);
  T1 := PolyNull;
  T1.Deg := 1;
  T1.C[0, 0] := 1;
  T1.C[0, 1] := -Pole;
  T := T1;
  for i := 2 to Min(PoleCount, A.Deg + B.Deg - 1) do T := PolyMul(T, T1);
  Ct := PolyMul(T, C);
  PolySynthesis(B, A, C, Ct);
  if Abs(FL[0, 0]) > 0.2 then RandWalk;
  result := ControlOutput;
end;

end.
