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
      control law offset to match.
    - RandWalk is kept as it ran, not as it reads. "for i := 1 to
      NumParams do d[1] := d[1] + walksize" adds NumParams*WalkSize (0.6)
      to the first covariance element only; d[i] was surely meant.
      Changing it would change the controller, so it is left, and flagged
      here. Set RandomWalkAll to try the other reading.
    - GainSign is new, and off unless asked for: see its declaration.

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
  MaxStore = 10;
  MaxOrder = 12;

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

  TRLSController = class
  private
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
  public
    // settings: change them before Reset or between samples
    Lambda: Double;        // forgetting factor (0.999)
    DeadZone: Double;      // no update while DeadZone*|epsilon| < y (200)
    Pole: Double;          // closed-loop pole, T = 1 - Pole q^-1 (0.7)
    InitialCovariance: Double;   // D at Reset (1)
    RandomWalkAll: Boolean;      // see the RandWalk note in the header
    // Not in the original: +1 or -1 says which way the plant is known to
    // respond (its steady-state gain B(1)/A(1)), and a design from a model
    // with the other sign is not adopted - the last good F, G and H stay
    // in force. 0 (the default) is the original's behaviour. See the note
    // in uPKPDSim.pas on why effect-site control needs it.
    GainSign: Integer;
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
  InitialCovariance := 1;
  RandomWalkAll := False;
  GainSign := 0;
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
    FTheta[i, 0] := InitialTheta[i];
  end;
  FF := PolyNull; FG := PolyNull; FH := PolyNull;
  FEpsilon := 0; FModelOutput := 0; FTrace := 0;
  FTuned := False; FSolved := False;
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
  for i := 1 to Na do FX[i - 1, 0] := FY.Prev(i);
  for i := 1 to Nb - Tau + 1 do FX[Na + i - 1, 0] := FU.Prev(i + Tau);

  FEpsilon := FY.Prev(0) - MatMult(FX.Transpose, FTheta)[0, 0];
  FE.NewValue(FEpsilon);

  // tuned while the error is under 1/DeadZone of the output (0.5 %)
  FTuned := DeadZone * Abs(FEpsilon) < FY.Prev(0);
  if not FTuned then begin
    FTrace := 0;
    for i := 0 to NumParams - 1 do FTrace := FTrace + FD[i, 0];
    UDFactor;
    FTheta := FTheta + FL * FEpsilon;
  end;
  result := MatMult(FX.Transpose, FTheta)[0, 0];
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
  B.Deg := Nb;
  for i := Tau to Nb do B.C[0, i] := FTheta[Na + i - Tau, 0];   // B[0..Tau-1] = 0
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
  R1, Gain, MinPivot: Double;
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
      if Row <= Order - 1 then M[Row, j] := R.C[0, i];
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
  for i := 0 to GDegree do FG.C[0, i] := Rhs[FDegree + i, 0];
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
  for i := 1 to FF.Deg do result := result - FF.C[0, i] * FU.Prev(i);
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
  A, B, C, T, Ct: TQPoly;
begin
  Inc(FNumSamples);
  FY.NewValue(yt);
  FR.NewValue(rt);
  FU.NewValue(ut);

  if FNumSamples > Na then FModelOutput := Identify;
  AssignPolys(A, B, C);
  T := PolyNull;
  T.Deg := 1;
  T.C[0, 0] := 1;
  T.C[0, 1] := -Pole;
  Ct := PolyMul(T, C);
  PolySynthesis(B, A, C, Ct);
  if Abs(FL[0, 0]) > 0.2 then RandWalk;
  result := ControlOutput;
end;

end.
