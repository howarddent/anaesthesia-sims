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

unit uModel3Comp;

{*******************************************************************************

    Implements various anaesthetic drug 3-compartment models, allowing
    calculation of plasma/effect-site drug concentrations for propofol,
    remifentanil, and seven other agents under various infusion regimens.

    Uses newVM.pas's TVMobj for the linear algebra (eigendecomposition,
    matrix exponentials via eigenvalues, LU-based linear solves), newVM's
    newVMode.pas for the integration (RK4Step, the adaptive RK45, and
    Rosenbrock - the Kaps-Rentrop stiff method - as a third option), and
    LMath's Bisect (ubisect.pas) for the effect-site-peak root find.
    Until 2026-12-12 the adaptive method was LMath's RKF45 (urkf.pas) and
    the stiff one this project's own uKapsRentrop.pas; RK45 is
    Dormand-Prince where RKF45 was Fehlberg, so results differ within the
    tolerances.

    Uses the Pharmacokinetic data from Stanpump DRUGS.C module
    https://github.com/StevenLShafer/stanpumpR/blob/master/Original%20Stanpump/DRUGS.C

    Ported from Anaesthetics/PK-PD/uModel3Comp.pas (Delphi/MtxVec) onto
    newVM for the Anaesthetics/PK-PD_FPC demo. Original: Dr Howard Dent,
    started 24/07/2022.

    Porting note - LMath's callback types are plain (non-method) procedural
    types (LMath/UGenMath/types.inc: TFunc has no "of object"). Bisect
    (ubisect.pas) has a context-pointer overload (TParamFunc, taking an
    extra untyped Params: Pointer alongside X), so find_TPeak passes the
    instance through that. newVMode's callbacks are methods and need no
    bridge.

    Porting note - a real bug fixed, not carried forward: the original's
    RK4/RK45/Analytic bolus and constant-target solve methods (and
    Arbitrary_Infusion/Pump_Arbitrary_Infusion) all pre-seed column 0 with
    the t=0 state, then loop "step := 1 to NumSteps-1" (or, for the two
    Infusion methods, re-write column 0 from inside a "step := 0 to
    NumSteps-1" loop) - either way, only NumSteps-1 genuine integration
    advances happen despite NumSteps being sized from the caller's own
    TotalTime/Interval, so the returned data silently falls one interval
    short of the requested TotalTime; the time row is also recorded
    *before* each step advances (CurrentT, not the post-advance time),
    mislabelling every column after the first. kaps_init_bolus_solve
    (Kaps-Rentrop) doesn't share either defect - the integrator's own boundary
    clamp integrates to the exact requested end time. Caught by
    uPKPDTests.pas's TestKapsRentropVsRK45Agree disagreeing by a full
    interval's worth of decay. Fixed uniformly here: every solve method
    below allocates NumSteps+1 columns (t=0 plus NumSteps genuine advances,
    reaching TotalTime exactly) and records each column's time label
    *after* advancing.

*******************************************************************************}

{$mode delphi}{$H+}

interface
uses
  ubisect, Math, utypes, DateUtils, Sysutils, newVM, newVMComplex,
  newVMode, uBodyStats;

const
  T_Pump = 10; // Pump cycle time = 10 seconds

Type
  TCompartments = (V1=0,V2=1,V3=2);
  TDrugs = (Propofol=0,Fentanyl=1,Alfentanil=2,
    Remifentanil=3,Thiopentone=4,Midazolam=5,Dexmedetomidine=6,Ketamine=7,
    Etomidate=8);
  TModels =(Marsh=0,Schafer=1,Scott=2,Schneider=3,Minto=4,
    Maitre=5,Geller=6,Paedfusor=7,Eleveld=8,Dyck=9,Hannivoort=10,Domino=11,
    Arden=12);
  TModelParams = Record
    DrugName : String;
    ModelName : String;
    ValidModels : set of TModels;
    Plasma_Units,Compartment_Units :String;
    Inf_Rate,Concentration : Double;
    V1,V2,V3,Eff,K,k10,k12,k13,k21,k31,ke0,TTPE,Cl1,Cl2,Cl3,Ce50,BIS : Double;
    C_LOC,C_Rec : Double; // Effect compartment concentration for LOC and recovery
    DiffMatrix : TVMobj;      // 4x4 system matrix (was Matrix)
    EigenVecs : TVMobj;       // 4x4, real part of DiffMatrix's eigenvectors
    Eigenvals : TVMobj;       // 4x1, real part of DiffMatrix's eigenvalues
    I,W,X,A_inv,P_inv : TVMobj;
  End;


  TM3Comp = class(TObject)
    fdrug : Tdrugs;
    fmodel :Tmodels;
    fModelParams : TModelParams; // used to create differential function
  private
    FStepOut : TVMobj;  // kaps_init_bolus_solve's columns, one a step
    function diffY(t: Double; const y: TVMobj): TVMobj;
    function bolus_df(t: Double; const y: TVMobj): TVMobj;
    procedure bolus_jac(t: Double; const y: TVMobj; out dfdt, dfdy: TVMobj);
    procedure kaps_step(t: Double; const y: TVMobj; var Stop: Boolean);
    function RK45_advance(const Y0: TVMobj; t0, t1, RelErr, AbsErr: Double;
      var hNext: Double): TVMobj;
   function read_Ce50:double;
  Public
    FHeight, fWeight, fIBW,fBMI, fAdj_BW : Double;
    fAgeYears : Double;   // the age the Eleveld model was built with
    fOpiates : Boolean;   // and whether with opioids
    fAge : Tage;
    fSex : TSex;
    // AgeYears, when given, is the age as a fraction of a year for the
    // Eleveld model (0 = term neonate, 0.5 = six months); Age, in whole
    // years, serves the other models and the Eleveld one when it is not.
    // Opiates is the Eleveld model's "with opioids" covariate (clearance
    // and V3 fall with age when an opioid is given alongside); the other
    // models ignore it.
    Constructor Create(Drug: TDrugs; Model:Tmodels;Actual_Weight:Double;Height:double;Age:TAge;Sex:TSex;
      AgeYears: Double = -1; Opiates: Boolean = False);
    function Analytic_initBolus_solve(Bolus : Double; totalTime,Interval:Double): TVMobj;
    function RK4_init_bolus_solve(Bolus, totalTime, Interval: Double): TVMobj;
    function RK45_init_bolus_solve(Bolus, totalTime, Interval: Double): TVMobj;
    function RK4_const_plasma_solve(Plasma_Target, totalTime,StopTime,
      Interval: Double): TVMobj;
    function RK45_const_effect_solve(Extra_Bolus, Effect_Target, totalTime, StopTime,
      Interval: Double): TVMobj;
    function RK45_const_plasma_solve(Extra_Bolus,Plasma_Target, totalTime, StopTime,
      Interval: Double): TVMobj;
    function RK45_bolus_infusion_solve(Bolus, InfRate, totalTime, StopTime,
      Interval: Double): TVMobj;
    function Arbitrary_Infusion(Rate : TVMobj;Bolus, TotalTime, Interval : Double;
      ExtraBolus: Double = 0): TVMobj;
    function Pump_Arbitrary_Infusion(Rate : TVMobj;Bolus, TotalTime: Double): TVMobj;
    function Analytic_Single_Step(Yinit : TVMobj; Infusion_Rate, Tstart,Tend : Double):TVMobj;
    function kaps_init_bolus_solve(Bolus, totalTime, Interval: Double): TVMobj;
    function y_Strang(bolus,t :double):TVMobj;
    function dy_strang(bolus,t : double):TVMobj;
    function y_eff(t  :float):float; // for bisection root finder
    function find_TPeak:Double;
    function calc_eff_init_bolus(target : double):Double;
    function Bristol_10_8_6_Infusion(weight: Double;TotalTime, Interval : Double;
      ExtraBolus: Double = 0): TVMobj;
    function Bristol_12_9_6_Infusion(weight : double; TotalTime, Interval : Double;
      ExtraBolus: Double = 0): TVMobj;
    function BIS(Ce :Double):Double;
    procedure BuildMatrices;
    procedure ScaleParameters(const F: array of Double);
  published
    property pCe50 : Double read read_Ce50;
  end;

const
  DrugNameStrings: Array [TDrugs] of string =('Propofol','Fentanyl','Alfentanil','Remifentanil',
    'Thiopentone','Midazolam','Dexmedetomidine','Ketamine','Etomidate');
  ModelNameStrings : Array [TModels] of String =('Marsh','Schafer','Scott','Schneider','Minto',
    'Maitre','Geller','Paedfusor','Eleveld','Dyck','Hannivoort','Domino','Arden');

implementation

// --- small local helpers -----------------------------------------------
// newVM has no GetRow/SetCol (confirmed absent - see plan), so these two
// are local to this unit.

function VMGetRow(const A: TVMobj; r: Integer): TVMobj;
begin
  result := SubMatrix(A, r, 0, 1, A.Cols);
end;

procedure VMSetCol(var A: TVMobj; const v: TVMobj; c: Integer);
var
  i : Integer;
begin
  for i := 0 to A.Rows-1 do
    if v.Cols = 1 then A[i,c] := v[i,0] else A[i,c] := v[0,i];
end;

// --- LMath callback bridge (see unit header comment) -------------------

function GlobalYEffParam(t: Float; Params: Pointer): Float;
begin
  result := TM3Comp(Params).y_eff(t);
end;

{ TM3Comp }

function TM3Comp.y_Strang(bolus,t :double):TVMobj;
// Compute compartment concentrations at time T y(t)=P.exp(D.t).Pinv.y(0)
var
 v_inv, D, C : TVMobj;
 begin
  with fModelParams do begin
    C := TVMobj.Create(4,1,[bolus/V1,0,0,0]);
    v_inv := Invert(EigenVecs);
    D := Diag(Exp(Eigenvals*t));
    result := MatMult(MatMult(Eigenvecs,MatMult(D,v_inv)),C);
  end;
end;

function TM3Comp.dy_strang(bolus,t : double):TVMobj;
//compute derivatives of y(t) = A.y
begin
  with fModelParams do begin
    result := MatMult(DiffMatrix,y_strang(Bolus,t));
  end;
end;

function TM3Comp.y_eff(t  :float):float; // for bisection root finder
const
  Bolus = 100;
begin
  y_eff := dy_strang(Bolus,t)[3,0];
end;

function TM3Comp.find_TPeak:Double;
// Find effect compartment peak as root of derivative using bisection method
var
  x,y,root: Double;
begin
  x := 0;
  y:= 20;
  Bisect(GlobalYEffParam, Self, x, y, 1000, 1e-6, root);
  find_Tpeak := x;
end;

function TM3Comp.calc_eff_init_bolus(target : double):Double;
var
  Tau : Double;
  v_inv,D : TVMobj;
begin
  Tau := Find_TPeak;
  with fmodelParams do begin
    v_inv := Invert(EigenVecs);
    D := Diag(Exp(Eigenvals*Tau));
    calc_eff_Init_bolus := V1*target/(MatMult(Eigenvecs,MatMult(D,v_inv))[3,0]);
  end;
end;


function TM3Comp.Analytic_initBolus_solve(Bolus : Double; totalTime, Interval:Double): TVMobj;
//finds Analytic solution for initial bolus delivered into central compartment
//sim time in minutes and interval in seconds
var
  N: Integer;
  M,P,Y,Z,time,EigVecsScratch : TVMobj;
  C,Coeff : TVMobj;
begin
  // N-1 intervals of Interval seconds span TotalTime minutes exactly (N points,
  // t=0..TotalTime inclusive) - see the "off-by-one" note in this unit's
  // header comment; every solve method in this class uses this same convention.
  N := Round(TotalTime*60.0 / Interval) + 1;
  time := TVMobj.Create(1,N);
  time.linspace(0,interval/60);
  C := TVMobj.Create(4,1,[bolus/fmodelParams.V1,0,0,0]);
  EigVecsScratch := CopyObj(fmodelParams.EigenVecs);
  Coeff := CopyObj(C);
  LinearSolve(EigVecsScratch,Coeff); //Solve for Initial conditions
  M := Diag(Coeff);
  P := MatMult(fmodelParams.EigenVecs,M);
  Y := Exp(MatMult(fmodelparams.Eigenvals,time));
  Z := MatMult(P,Y);
  result := MergeUD(time,Z);  //Put Time values in first row
end;

// State vector convention (set by DiffMatrix in Create, and shared by every
// solve method in this unit): y = (A1/V1, A2/V1, A3/V1, Ce), i.e. each
// compartment's drug AMOUNT divided by the CENTRAL volume V1 - not each
// compartment's own concentration. y[0] is therefore the true plasma
// concentration, but y[1]/y[2] are not the peripheral concentrations
// A2/V2 and A3/V3: recovering an amount from either of them means
// multiplying by V1, never by V2/V3. (Confirmed by DiffMatrix's own rows:
// dy1/dt = -K*y1 + k21*y2 + k31*y3 is the amount-balance equation scaled
// throughout by V1; the concentration form would carry V2/V1 and V3/V1
// factors on those two off-diagonal terms, and k21 rather than k12 on
// row 2.) See the maintenance-rate comment in RK45_const_plasma_solve.
function TM3Comp.diffY(t: Double; const y: TVMobj): TVMobj;
  var
    v : TVMobj;
  begin
    with fmodelParams do begin
    v := MatMult(DiffMatrix,y);
    v[0,0] := v[0,0]+inf_rate*concentration/V1;
    result := v;
    end;
  end;

function TM3Comp.RK45_advance(const Y0: TVMobj; t0, t1, RelErr, AbsErr: Double;
  var hNext: Double): TVMobj;
// One output interval by newVMode's RK45 (Dormand-Prince). hNext carries
// the step size from one interval to the next (0 on the first call).
var
  Opt : TODEOptions;
  St : TODEStats;
  Status : TODEStatus;
begin
  result := CopyObj(Y0);
  Opt := ODEOptions(RelErr, AbsErr);
  Opt.FirstStep := hNext;
  Status := RK45(diffY, result, t0, t1, Opt, St);
  if Status <> odeOK then
    raise Exception.Create('RK45 status = '+IntToStr(Ord(Status)));
  hNext := St.NextStep;
end;

function TM3Comp.RK4_init_bolus_solve(Bolus,totalTime, Interval : Double):TVMobj;
var
  NumSteps, step : Integer;
  tt : Double;
  currentT : Double;
  M,res,t,output : TVMobj;
begin
  NumSteps:= Round(TotalTime * 60 / interval);
  output := TVMobj.Create(4,NumSteps+1);
  t := TVMobj.Create(1,NumSteps+1);
  t[0,0]:=0;
  CurrentT:= 0;
  Step:=1;
  M := TVMobj.Create(4,1,[Bolus / fmodelParams.V1,0,0,0]); //   set T=0 vector to initial conditions
  VMSetCol(output,M,0);
  while step <=NumSteps do begin
    res := CopyObj(M);
    tt := CurrentT;
    RK4Step(diffY, tt, res, Interval/60);
    VMSetCol(output,res,step);
    currentT:= CurrentT+interval/60;
    t[0,step]:= CurrentT;
    M := CopyObj(res);
    step:=step+1;
  end;
  result := MergeUD(t,output);
end;

function TM3Comp.RK45_init_bolus_solve(Bolus, totalTime,
  Interval: Double): TVMobj;
var
  NumSteps, step : Integer;
  currentT,nextT: Double;
  M,res,t,output : TVMobj;
  hNext : Double;

begin
  NumSteps:= Round(TotalTime * 60 / interval);
  output := TVMobj.Create(4,NumSteps+1);
  t := TVMobj.Create(1,NumSteps+1);
  t[0,0]:=0;
  CurrentT:= 0;
  Step:=1;
  hNext := 0;
  M := TVMobj.Create(4,1,[Bolus / fmodelParams.V1,0,0,0]); //   set T=0 vector to initial conditions
  VMSetCol(output,M,0);
  while step <=NumSteps do begin
    nextT:= currentT+interval/60;
    res := RK45_advance(M, currentT, nextT, 1.0e-6, 1.0e-6, hNext);
    VMSetCol(output,res,step);
    currentT:=nextT;
    t[0,step]:= CurrentT;
    M := CopyObj(res);
    step:=step+1;
  end;
  result := MergeUD(t,output);
end;

function TM3Comp.Bristol_10_8_6_Infusion(Weight, TotalTime, Interval : Double;
  ExtraBolus: Double = 0): TVMobj;
var
  NumSteps,Step :Integer;
  inf : TVMobj;
  currentT: Double;
  Bolus : Double;
begin
  Bolus := Weight *0.2;  //   mls
  NumSteps:= Round(TotalTime * 60 / interval);
  inf := TVMobj.Create(1,NumSteps);
  CurrentT:= 0;
  Step:=0;
  while step <=NumSteps-1 do begin
    if currentT < 10 then inf[0,step]:=1*weight
    else if ((currentT>=10) and (currentT<20)) then inf[0,step]:= 0.8*weight
    else inf[0,step] := 0.6*weight;
    step := step+1;
    currentT:= currentT+interval/60;
  end;
  result :=  Arbitrary_Infusion(inf,Bolus, TotalTime, Interval, ExtraBolus);
end;

function TM3Comp.Bristol_12_9_6_Infusion(Weight, TotalTime, Interval : Double;
  ExtraBolus: Double = 0): TVMobj;
var
  NumSteps,Step :Integer;
  inf : TVMobj;
  currentT: Double;
  Bolus : Double;
begin
  Bolus := Weight *0.2;
  NumSteps:= Round(TotalTime * 60 / interval);
  inf := TVMobj.Create(1,NumSteps);
  CurrentT:= 0;
  Step:=0;
  while step <=NumSteps-1 do begin
    if currentT < 10 then inf[0,step]:=1.2*weight
    else if ((currentT>=10) and (currentT<20)) then inf[0,step]:= 0.9*weight
    else inf[0,step] := 0.6*weight;
    step := step+1;
    currentT:= currentT+interval/60;
  end;
  result :=  Arbitrary_Infusion(inf,Bolus, TotalTime, Interval, ExtraBolus);
end;

function TM3Comp.kaps_init_bolus_solve(Bolus, totalTime,
  Interval: Double): TVMobj;
// newVMode's Rosenbrock (Kaps-Rentrop) method. The result has one column
// for each step the integrator took, not one an Interval: rows 0-3 the
// state and row 4 the time. Interval only sets the first step tried.
const
  err = 1e-5;
var
  M : TVMobj;
  Opt : TODEOptions;
  St : TODEStats;
begin
  M := TVMobj.Create(4,1,[Bolus / fmodelParams.V1,0,0,0]); //   set T=0 vector to initial conditions
  FStepOut := MergeUD(M, TVMobj.Create(1,1,[0]));  // append t=0 as the 5th row
  Opt := ODEOptions(err, err * 1e-30);
  Opt.FirstStep := Interval/60;
  Opt.OnStep := kaps_step;
  case Rosenbrock(bolus_df, bolus_jac, M, 0, TotalTime, Opt, St) of
    odeTooManySteps: raise exception.Create('Too Many Steps');
    odeStepTooSmall: raise exception.Create('Cannot achieve error '
       +FloatToStr(err));
  end;
  result := FStepOut;
end;

function TM3Comp.RK4_const_plasma_solve(Plasma_Target,totalTime, StopTime,
          Interval : Double):TVMobj;
var
  NumSteps, step : Integer;
  tt : Double;
  currentT,InitBolus : Double;
  M,res,t,output : TVMobj;
begin
  NumSteps:= Round(TotalTime * 60 / interval);
  output := TVMobj.Create(4,NumSteps+1);
  t := TVMobj.Create(2,NumSteps+1);
  t[0,0]:=0;
  t[1,0]:=0;
  CurrentT:= 0;
  Step:=1;
  InitBolus := Plasma_target * fmodelParams.V1;
  M := TVMobj.Create(4,1,[InitBolus / fmodelParams.V1,0,0,0]); //   set T=0 vector to initial conditions
  VMSetCol(output,M,0);
  while step <=NumSteps do begin
    with fmodelParams do begin
       // Same mass-balance maintenance rate as RK45_const_plasma_solve - see
       // the comment there for the V1 (not V2/V3) scaling of M[1,0]/M[2,0].
       if CurrentT<Stoptime then
         Inf_Rate:= ((K*Plasma_Target) -(k21*M[1,0]+k31*M[2,0]))*V1/Concentration
       else
         Inf_Rate:=0;
      t[1,step]:=Inf_rate*60;
    end;
    res := CopyObj(M);
    tt := CurrentT;
    RK4Step(diffY, tt, res, Interval/60);
    VMSetCol(output,res,step);
    currentT:= CurrentT+interval/60;
    t[0,step]:= CurrentT;
    M := CopyObj(res);
    step:=step+1;
  end;
  result := MergeUD(t,output);
end;

function TM3Comp.RK45_const_plasma_solve(Extra_Bolus,Plasma_Target, totalTime, StopTime,
  Interval: Double): TVMobj;
Const
  Err = 10e-4;
var
  NumSteps, step : Integer;
  currentT,nextT,Initbolus: Double;
  M,res,t,output : TVMobj;
  hNext : Double;

begin
  NumSteps:= Round(TotalTime * 60 / interval);
  output := TVMobj.Create(4,NumSteps+1);
  t := TVMobj.Create(2,NumSteps+1);
  t[0,0]:=0;
  t[1,0]:=0;
  CurrentT:= 0;
  Step:=1;
  hNext := 0;
  InitBolus := (Plasma_target * fmodelParams.V1)+Extra_Bolus;
  M := TVMobj.Create(4,1,[InitBolus / fmodelParams.V1,0,0,0]); //   set T=0 vector to initial conditions
  VMSetCol(output,M,0);
  while step <=NumSteps do begin
      with fmodelParams do begin
       // Maintenance rate: the mass-balance infusion that holds dA1/dt = 0,
       // Inf(mass/min) = K*Ct*V1 - k21*A2 - k31*A3, divided by Concentration
       // to give mL/min. A2/A3 come from the state as M[1,0]*V1 and
       // M[2,0]*V1 (see the state-vector note above diffY) - NOT M[1,0]*V2
       // and M[2,0]*V3, which over-subtracts the return flow by V2/V1 and
       // V3/V1 (about 2x and 13x for Marsh propofol) and lets the plasma
       // level sag well below target as the peripheral compartments fill.
       // Using the *target* rather than the current plasma level in the
       // first term is deliberate: it makes the residual dCp/dt = K*(Ct-Cp),
       // so any drift back towards target is self-correcting.
       if CurrentT<Stoptime then
         Inf_Rate:= ((K*Plasma_Target) -(k21*M[1,0]+k31*M[2,0]))*V1/Concentration
       else
         Inf_Rate:=0;
       t[1,step]:=Inf_rate*60;
    end;
    nextT:= currentT+interval/60;
    res := RK45_advance(M, currentT, nextT, Err, Err, hNext);
    VMSetCol(output,res,step);
    currentT:=nextT;
    t[0,step]:= CurrentT;
    M := CopyObj(res);
    step:=step+1;
  end;
  result := MergeUD(t,output);
end;

function TM3Comp.RK45_bolus_infusion_solve(Bolus, InfRate, totalTime, StopTime,
  Interval: Double): TVMobj;
// Backs the UI's "Constant Infusion Rate" regimen: a constant-rate infusion
// (InfRate, mL/hr, active while CurrentT<StopTime then 0 - same StopTime
// convention as RK45_const_plasma_solve/RK45_const_effect_solve) via the
// same fmodelParams.Inf_Rate/diffY term those methods already drive the
// infusion contribution through, with Bolus (a direct mg/mcg dose, NOT the
// mL-of-stock-solution convention Arbitrary_Infusion/Bristol_*_Infusion use -
// same Bolus/V1 initial condition as RK45_init_bolus_solve) layered on top
// as a t=0 loading dose whenever the UI's Bolus field is non-zero - this is
// the general "the Bolus box is added to whatever regimen is selected"
// behaviour, not a separate dropdown entry (see uPKPDMain.pas's
// RunCurrentRegimen, which threads the same Bolus field into every
// infusion-type regimen's own Extra_Bolus/ExtraBolus parameter).
Const
  Err = 10e-4;
var
  NumSteps, step : Integer;
  currentT,nextT: Double;
  M,res,t,output : TVMobj;
  hNext : Double;
begin
  NumSteps:= Round(TotalTime * 60 / interval);
  output := TVMobj.Create(4,NumSteps+1);
  t := TVMobj.Create(2,NumSteps+1);
  t[0,0]:=0;
  t[1,0]:=0;
  CurrentT:= 0;
  Step:=1;
  hNext := 0;
  M := TVMobj.Create(4,1,[Bolus / fmodelParams.V1,0,0,0]); //   bolus delivered at t=0
  VMSetCol(output,M,0);
  while step <=NumSteps do begin
    with fmodelParams do begin
      if CurrentT < StopTime then Inf_Rate := InfRate/60
      else Inf_Rate := 0;
      t[1,step] := Inf_Rate*60;
    end;
    nextT:= currentT+interval/60;
    res := RK45_advance(M, currentT, nextT, Err, Err, hNext);
    VMSetCol(output,res,step);
    currentT:=nextT;
    t[0,step]:= CurrentT;
    M := CopyObj(res);
    step:=step+1;
  end;
  result := MergeUD(t,output);
end;

function TM3Comp.RK45_const_effect_solve(Extra_Bolus, Effect_Target, totalTime, StopTime,
  Interval: Double): TVMobj;
Const
  Err = 10e-4;
var
  NumSteps, step : Integer;
  currentT,nextT,Initbolus,Tau: Double;
  M,res,t,output : TVMobj;
  hNext : Double;

begin
  NumSteps:= Round(TotalTime * 60 / interval);
  output := TVMobj.Create(4,NumSteps+1);
  t := TVMobj.Create(2,NumSteps+1);
  t[0,0]:=0;
  CurrentT:= 0;
  Step:=1;
  hNext := 0;
  Tau := find_TPeak;
  InitBolus := calc_eff_init_bolus(Effect_target) + Extra_Bolus;
  M := TVMobj.Create(4,1,[InitBolus / fmodelParams.V1,0,0,0]); //   set T=0 vector to initial conditions
  VMSetCol(output,M,0);
  while step <=NumSteps do begin
      with fmodelParams do begin
       // Same mass-balance maintenance rate as RK45_const_plasma_solve (see
       // the comment there for the V1 scaling of M[1,0]/M[2,0]), just aimed
       // at Effect_Target and held off until the effect site has peaked.
       if CurrentT<Stoptime then begin
         if currentT < Tau then Inf_rate := 0
           else Inf_Rate:= ((K*Effect_Target) -(k21*M[1,0]+k31*M[2,0]))*V1/Concentration
       end
       else
         Inf_Rate:=0;
       t[1,step]:=Inf_rate*60;
    end;
    nextT:= currentT+interval/60;
    res := RK45_advance(M, currentT, nextT, Err, Err, hNext);
    VMSetCol(output,res,step);
    currentT:=nextT;
    t[0,step]:= CurrentT;
    M := CopyObj(res);
    step:=step+1;
  end;
  result := MergeUD(t,output);
end;

function TM3Comp.Arbitrary_Infusion(Rate : TVMobj; Bolus, TotalTime, Interval : Double;
  ExtraBolus: Double = 0):TVMobj;
var
  NumSteps, step : Integer;
  currentT,nextT: Double;
  M,res,t,output : TVMobj;
  hNext : Double;
  ABolus : Double;

begin
  // Rate has one entry per interval (indices 0..NumSteps-1); output/t have
  // one extra column for the t=0 initial condition (see this unit's header
  // comment), so interval index i (Rate[0,i]) drives the advance into
  // column i+1.
  // Bolus is in mL of stock solution (this method's own convention - see
  // Bristol_10_8_6_Infusion/Bristol_12_9_6_Infusion, which each compute
  // their own protocol-fixed Bolus this way); ExtraBolus, by contrast, is
  // an already-in-mg/mcg dose in the same direct Bolus/V1 convention every
  // other solve method in this unit uses (RK4/RK45/kaps/Analytic
  // _init_bolus_solve, RK45_const_plasma/effect_solve's own Extra_Bolus) -
  // so it's added directly to ABolus (mg) rather than scaled by
  // Concentration, letting a caller layer a UI "Bolus" field's value on top
  // of whatever mL-based dose this regimen already computes internally.
  NumSteps:= Round(TotalTime * 60 / interval);
  output := TVMobj.Create(4,NumSteps+1);
  t := TVMobj.Create(2,NumSteps+1);
  t[0,0]:=0;
  t[1,0]:=0;
  CurrentT:= 0;
  Step:=1;
  hNext := 0;
  ABolus := Bolus*fModelParams.Concentration + ExtraBolus;
  M := TVMobj.Create(4,1,[ABolus / fmodelParams.V1,0,0,0]); //   set T=0 vector to initial conditions
  VMSetCol(output,M,0);
  while step <=NumSteps do begin
    with fmodelParams do begin
      Inf_Rate:=Rate[0,step-1]/60;
      t[1,step]:= Rate[0,step-1];  //  Infusion rate in mls/hr, active over this interval
    end;
    nextT:= currentT+interval/60;
    res := RK45_advance(M, currentT, nextT, 1.0e-5, 1.0e-6, hNext);
    VMSetCol(output,res,step);
    currentT:=nextT;
    t[0,step]:= CurrentT;
    M := CopyObj(res);
    step:=step+1;
  end;
  result := MergeUD(t,output);
end;

function TM3Comp.Pump_Arbitrary_Infusion(Rate : TVMobj; Bolus, TotalTime : Double):TVMobj;
var
  NumSteps, step : Integer;
  currentT,nextT: Double;
  YCurrent, YNext,v,t,output : TVMobj;
  ABolus : Double;

begin
  NumSteps:= Round(TotalTime * 60/T_Pump);
  output := TVMobj.Create(4,NumSteps+1);
  t := TVMobj.Create(2,NumSteps+1);
  t[0,0]:=0;
  t[1,0]:=0;
  CurrentT:= 0;
  Step:=1;
  ABolus := Bolus*fModelParams.Concentration;
  YCurrent := TVMobj.Create(4,1,[ABolus / fmodelParams.V1,0,0,0]); //   set T=0 vector to initial conditions
  VMSetCol(output,YCurrent,0);
  while step <=NumSteps do begin
    with fmodelParams do begin
      Inf_Rate:=Rate[0,step-1]/60*FmodelParams.Concentration;
      t[1,step]:= Rate[0,step-1];  //  Infusion rate in mls/min, active over this pump cycle
      v:=TVMobj.Create(4,1,[Inf_Rate/V1,0,0,0]);// 10 seconds worth
      YNext := MatMult(X,YCurrent);
      YNext := YNext+MatMult(W,v);
    end;
    nextT:= currentT+T_Pump/60;
    VMSetCol(output,YNext,step);
    currentT:=nextT;
    t[0,step]:= CurrentT;
    YCurrent := CopyObj(YNext);
    step:=step+1;
  end;
  result := MergeUD(t,output);
end;

function TM3Comp.Analytic_Single_Step(Yinit : TVMobj; Infusion_Rate, Tstart,Tend : Double):TVMobj;
//
// Uses Strang Analytic method for constant infusion rate
//
var
  YNext,v : TVMobj;
  Interval : Double;
begin
  with fmodelParams do begin
    Interval := Tend-Tstart;
    v:=TVMobj.Create(4,1,[Infusion_Rate*Interval/V1,0,0,0]);// 1 Interval's Worth
    YNext := MatMult(X,YInit);
    YNext := YNext+MatMult(W,v);
    result := YNext;
  end;
end;


function TM3Comp.read_Ce50:double;
begin
  if fdrug <> Propofol then begin
    raise exception.Create('Ce50 Only defined for propofol');
    read_Ce50 := 0;
  end
  else
    read_Ce50 := fmodelParams.Ce50;
end;

function TM3Comp.BIS(Ce:Double):Double;
begin
    if fdrug <> Propofol then begin
    raise exception.Create('Ce50 Only defined for propofol');
    BIS := 0;
  end
  else
    BIS:= calc_BIS(Ce,pCe50);
end;

function TM3Comp.bolus_df(t: Double; const y: TVMobj): TVMobj;
// the system with no infusion, for kaps_init_bolus_solve
begin
  result := MatMult(fmodelparams.DiffMatrix,y);
end;

procedure TM3Comp.bolus_jac(t: Double; const y: TVMobj; out dfdt, dfdy: TVMobj);
begin
  dfdt := TVMobj.Create(4,1,[0,0,0,0]);
  dfdy := CopyObj(fmodelParams.DiffMatrix);
end;

procedure TM3Comp.kaps_step(t: Double; const y: TVMobj; var Stop: Boolean);
begin
  FStepOut := MergeLR(FStepOut, MergeUD(CopyObj(y), TVMobj.Create(1,1,[t])));
end;


constructor TM3Comp.Create(Drug: TDrugs; Model: Tmodels; Actual_Weight:Double; Height:Double;
  Age: TAge; Sex: TSex; AgeYears: Double = -1; Opiates: Boolean = False);
var
  AgeD : Double;
begin
   if AgeYears >= 0 then AgeD := AgeYears else AgeD := Age;
   fAgeYears := AgeD;
   fOpiates := Opiates;
   fDrug := Drug;
   fmodel := Model;
   fWeight := Actual_weight;
   fHeight := Height;
   fAge := Age;
   fSex := Sex;
   fBMI := BMI(fWeight,fHeight);
   fIBW := IBW(fHeight,fSex);
   fAdj_BW := ABM(fIBW,fWeight);

   case drug of
     Propofol: begin
       fmodelParams.ValidModels := [Marsh,Schneider,Paedfusor,Eleveld];
       if not (Model in FmodelParams.ValidModels) then
         raise exception.Create(modelNameStrings[Model]+'model Not applicable to propofol') ;
       case Model  of
         Marsh: begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mg/ml';
             Compartment_Units:= 'mcg/ml';
             k10 := 0.119;
             k12 := 0.112;
             k13:=0.0419;
             k21:= 0.055;
             k31:= 0.0033;
             ke0 := 0.6;
             V1 := 0.228*Actual_Weight;
             V2 :=0.464*Actual_Weight;
             V3 :=2.89*Actual_Weight;
             Inf_Rate:=0; //mls/minute
             Concentration:=10; // mg/ml
           end; {with}
         end;  {marsh  }
         Schneider: begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mg/ml';
             Compartment_Units:= 'mcg/ml';
             V1 := 4.27;
             V2 :=18.9-0.391*(age-53);
             V3 :=238;
             Cl1 := 1.89+0.0456*(Actual_Weight-77)-0.0681*(lbw(Actual_Weight,Height,Sex,James)-59)
                  +0.0264*(height*100-177);
             Cl2 := 1.29-0.024*(age-53);
             Cl3 := 0.836;
             k10 := cl1 / V1;
             k12 := cl2 / V1;
             k13:=cl3 / V1;
             k21:= cl2 / V2;
             k31:= cl3 / V3;
             ke0 :=0.42;
             Inf_Rate:=0;
             Concentration:=10; // mg/ml
           end; {with}
         end ; {Schneider}
         Paedfusor: begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mg/ml';
             Compartment_Units:= 'mcg/ml';
             case age of
               0:  raise exception.Create('Paedifusor model not validated for children under 1') ;
               1..12:begin V1:= 0.458*Actual_weight;k10:=0.1527*power(actual_weight,0.3);end;
               13:   begin V1:= 0.4*Actual_weight; k10 := 0.0678; end;
               14:   begin V1 := 0.342*Actual_Weight; k10 := 0.0792; end;
               15:   begin V1 := 0.284*Actual_Weight; k10 := 0.0945; end;
               else
                 begin V1 := 0.22857*Actual_Weight; k10 := 0.119; end;
             end;
             k12 := 0.114;
             k13:=0.0419;
             k21:= 0.055;
             k31:= 0.0033;
             ke0 :=0.26;
             V2 :=V1*k12/k21;
             V3 :=V1*k13/k31;
             Inf_Rate:=0;
             Concentration:=10; // mg/ml
           end; {with}
         end ; {Paedfusor}
         Eleveld: begin  // Eleveld functions in uBodyStats
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mg/ml';
             Compartment_Units:= 'mcg/ml';
             V1 :=calc_v1_art(Actual_weight);
             V2 :=calc_v2(AgeD,Actual_weight);
             V3 :=calc_v3(AgeD,sex,Actual_weight,Height,Opiates);
             Cl1 := calc_Cl(AgeD,sex,AgeD*52+40,Actual_weight,Opiates);
             Cl2 := calc_q2_art(AgeD,Actual_weight);
             Cl3 := calc_q3(AgeD,sex,Actual_weight,Height,Opiates);
             k10 := cl1 / V1;
             k12 := cl2 / V1;
             k13:=cl3 / V1;
             k21:= cl2 / V2;
             k31:= cl3 / V3;
             ke0 := calc_ke0_art(Actual_weight);
             Inf_Rate:=0;
             Concentration:=10; // mg/ml
           end; {with}
         end ; {Eleveld}
       end; {case model}
     end; {propofol models}

     Fentanyl:begin
       fmodelParams.ValidModels:=[Schafer];
       if not (Model in FmodelParams.ValidModels) then
         raise exception.Create(modelNameStrings[Model]+'model Not applicable to Fentanyl') ;
       case model of
         Schafer: begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mcg/ml';
             Compartment_Units:= 'ng/ml';
             k10 := 0.0827;
             k12 := 0.471;
             k13:=0.225;
             k21:= 0.102;
             k31:= 0.00600;
             ke0 :=0.147;  // Calculated from Anaesthesiology 2019
             V1 :=6.09;
             V2 :=k12*V1/k21;
             V3 :=k13*V1/k31;
             Cl1 := 0;
             Cl2 := 0;
             Cl3 := 0;
             Inf_Rate:=0;
             Concentration:=50; // neat mcg/ml
           end; {with}
         end;
       end;{Models}
     end;{fentanyl models}

     Alfentanil:begin
       fmodelParams.ValidModels:=[Scott];
       if not (Model in FmodelParams.ValidModels) then
         raise exception.Create(modelNameStrings[Model]+'model Not applicable to Alfentanil') ;
       case model of
       scott: begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mcg/ml';
             Compartment_Units:= 'ng/ml';
             k10 := 0.091;
             k12 := 0.656;
             k13:=0.113;
             k21:= 0.214;
             k31:= 0.017;
             ke0 :=0.77;  // Calculated from Anaesthesiology 2019
             V1 :=(2.1853 / 70.0) * Actual_Weight;
             V2 :=k12*V1/k21;
             V3 :=k13*V1/k31;
             Cl1 := 0;
             Cl2 := 0;
             Cl3 := 0;
             Inf_Rate:=0;
             // Alfentanil is dosed in mcg, so Concentration stays in mcg/ml
             // for the mass balance: 500 mcg/ml = the 0.5 mg/ml presentation.
             // This is the default for an alfentanil infusion on its own; a
             // propofol/alfentanil mix uses the UI's own 20 mcg/ml default.
             Concentration:=500; // mcg/ml (0.5 mg/ml)
           end; {with}
         end;
       end;{Models}
     end;{alfentanil models}


     Remifentanil: begin
       fmodelParams.ValidModels:=[Minto];
       if not (Model in FmodelParams.ValidModels) then
         raise exception.Create(modelNameStrings[Model]+'model Not applicable to Remifentanil') ;
       case model of
         Minto: begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mcg/ml';
             Compartment_Units:= 'ng/ml';
             V1 := 5.1-0.0201*(age-40)+0.072*((lbw(Actual_Weight,Height,Sex,James)-55));
             V2 :=9.82-0.0811*(age-40)+0.108*((lbw(Actual_Weight,Height,Sex,James)-55));
             V3 :=5.42;
             Cl1 := 2.6-0.0162*(age-40)+0.0191*(lbw(Actual_Weight,Height,Sex,James)-55);
             Cl2 := 2.05-0.0301*(age-40);
             Cl3 := 0.076-0.00113*(age-40);
             k10 := cl1 / V1;
             k12 := cl2 / V1;
             k13:=cl3 / V1;
             k21:= cl2 / V2;
             k31:= cl3 / V3;
             ke0 :=0.595-0.007*(age-40);
             Inf_Rate:=0;
             Concentration:= 40; // mcg/ml
           end; {with}
         end; {case model}
       end; {Remifentanil models}
     end; {case drug}

     Thiopentone: begin
     fmodelParams.ValidModels:=[Maitre];
       if not (Model in FmodelParams.ValidModels) then
         raise exception.Create(modelNameStrings[Model]+'model Not applicable to Thiopentone') ;
       case model of
         Maitre: begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mg/ml';
             Compartment_Units:= 'mcg/ml';
             V1 := 0.079 * Actual_Weight;
             if age <= 35 then V2:=(0.48*V1/0.0787) else
                   V2 :=(0.48-0.00288*(age - 35))*V1/0.0787;
             V3 :=V1*0.107/0.00389;
             Cl1 := 0.00307*Actual_Weight;
             Cl2 :=0.0787*V2 ;
             Cl3 := 0.00389*V3;
             k10 := cl1 / V1;
             k12 := cl2 / V1;
             k13:=cl3 / V1;
             k21:= cl2 / V2;
             k31:= cl3 / V3;
             ke0 :=0.693 / 1.17;
             Inf_Rate:=0;
             Concentration:=25; // mg/ml
           end; {with}
         end; {case model}
       end; {Thiopentonel models}
     end; {case drug}

     Midazolam: begin
       fmodelParams.ValidModels:=[Geller];
       if not (Model in FmodelParams.ValidModels) then
         raise exception.Create(modelNameStrings[Model]+'model Not applicable to Midazolam') ;
       case model of
         Geller: begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mg/ml';
             Compartment_Units:= 'mcg/ml';
             V1 :=  33;
             V2 :=3.32+32.1*bsa(Actual_Weight,Height);
             V3 :=365;
             Cl1 := 0.0889+0.151*bsa(Actual_Weight,Height);
             Cl2 := 0.622;
             Cl3 := 0.264;
             k10 := cl1 / V1;
             k12 := cl2 / V1;
             k13:=cl3 / V1;
             k21:= cl2 / V2;
             k31:= cl3 / V3;
             ke0 :=0.693 / 4.0;
             Inf_Rate:=0;
             Concentration:=1; // mg/ml
           end; {with}
         end; {case model}
       end; {Midazolam models}
     end; {case drug}

     Dexmedetomidine: begin
       fmodelParams.ValidModels:=[Dyck,Hannivoort];
       if not (Model in FmodelParams.ValidModels) then
         raise exception.Create(modelNameStrings[Model]+'model Not applicable to Dexmedetomidine') ;
       case model of
         Dyck: begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='ng/ml';
             Compartment_Units:= 'ng/ml';
             V1 :=  7.99;
             V2 :=13.8;
             V3 :=187;
             Cl1 := -0.927 + 0.791 * Height;
             Cl2 := 2.26;
             Cl3 := 1.99;
             k10 := cl1 / V1;
             k12 := cl2 / V1;
             k13:=cl3 / V1;
             k21:= cl2 / V2;
             k31:= cl3 / V3;
             ke0 :=0.36;
             Inf_Rate:=0;
             Concentration:=4; // mcg/ml
           end; {with}
         end;
         Hannivoort : begin
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='ng/ml';
             Compartment_Units:= 'ng/ml';
             V1 :=  1.83*Actual_Weight/70;
             V2 :=27.8*Actual_Weight/70;
             V3 :=54.4*Actual_Weight/70;
             Cl1 := 0.695*power(actual_weight/70,0.75);
             Cl2 := 3.25*power(actual_weight/70,0.75);
             Cl3 := 0.689*power(actual_weight/70,0.75);
             k10 := cl1 / V1;
             k12 := cl2 / V1;
             k13:=cl3 / V1;
             k21:= cl2 / V2;
             k31:= cl3 / V3;
             ke0 :=0.36;
             Inf_Rate:=0;
             Concentration:=4; // mcg/ml
           end; {with}
         end; {case model}

       end; {Dexmedetomidine model}
     end; {case drug}

     Ketamine: begin
       fmodelParams.ValidModels:=[Domino];
       if not (Model in FmodelParams.ValidModels) then
         raise exception.Create(modelNameStrings[Model]+'model Not applicable to Ketamine') ;
       case model of
         Domino: begin
           // Domino, Domino, Kollef & Kilpatrick, Clin Pharmacol Ther
           // 36:645-653, 1984 - the "human" kinetic set from Stanpump's own
           // DRUGS.C (ketamine(), kinetic_set=1; see Anaesthetics/PK-PD_FPC/
           // DRUGS.C), not the horse set also offered there. Checked against
           // the paper: these rate constants give half-lives of 24 s, 4.6 min
           // and 1.9 h, vs the published 24.1 s, 4.68 min and 2.17 h.
           // DRUGS.C has no real effect-site data for ketamine (effect_data=0)
           // and sets k41 (=ke0 here) to 10/min with the comment "no idea" -
           // a ~4 s equilibration half-time that makes Ce track (and briefly
           // overshoot) Cp. Replaced with the EEG slow-wave effect-site
           // equilibration half-time of 23 s measured in volunteers (BJA
           // 2019;123:479, PMC6871266): ke0 = ln2/(23/60) = 1.81/min.
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mcg/ml';
             Compartment_Units:= 'mcg/ml';
             V1 := 0.063*Actual_Weight;
             k10 := 0.438;
             k12 := 0.592;
             k13 := 0.590;
             k21 := 0.247;
             k31 := 0.0146;
             V2 := V1*k12/k21;
             V3 := V1*k13/k31;
             ke0 := 0.693/(23/60); // 1.81/min, t1/2ke0 23 s - see above
             Inf_Rate:=0;
             // mg/ml, like the other mg-dosed hypnotics: infusion code converts
             // mL -> mass via Concentration and V1 is in L, so mg/L = mcg/ml.
             // (Was 100000, which made every ketamine infusion 1000x too big.)
             // 10 mg/ml, a typical diluted ketamine infusion, not the 100 mg/ml
             // neat stock - this is the default the UI's infusate box offers.
             Concentration:=10; // mg/ml (diluted ketamine infusion)
           end; {with}
         end; {case model}
       end; {Ketamine models}
     end; {case drug}

     Etomidate: begin
       fmodelParams.ValidModels:=[Arden];
       if not (Model in FmodelParams.ValidModels) then
         raise exception.Create(modelNameStrings[Model]+'model Not applicable to Etomidate') ;
       case model of
         Arden: begin
           // Arden, Holley & Stanski, Anesthesiology 65:19-27, 1986 - the
           // only kinetic set in Stanpump's DRUGS.C (etomidate(),
           // kinetic_set=1; see Anaesthetics/PK-PD_FPC/DRUGS.C), weight-scaled
           // central volume and fixed rate constants. DRUGS.C's k41 (= ke0
           // here) is 0.693/1.6 per minute, an effect-site equilibration
           // half-time of 1.6 min, from the same paper. For 70 kg these give
           // V1 6.3 l, Vss 4.2 l/kg, clearance 18 ml/kg/min and half-lives
           // of 0.9 min, 9.5 min and 5.0 h. Dosed in mg, plasma in mcg/ml
           // (DRUGS.C: infused "mg", concentration "ug" per ml), like the
           // other mg-dosed hypnotics.
           with fmodelParams do begin
             DrugName:=DrugNameStrings[Drug];
             ModelName:=ModelNameStrings[Model];
             Plasma_units:='mcg/ml';
             Compartment_Units:= 'mcg/ml';
             V1 := 0.090*Actual_Weight;
             k10 := 0.205;
             k12 := 0.284;
             k13 := 0.209;
             k21 := 0.131;
             k31 := 0.00479;
             V2 := V1*k12/k21;
             V3 := V1*k13/k31;
             ke0 := 0.693/1.6;
             Inf_Rate:=0;
             Concentration:=2; // mg/ml, the standard 2 mg/ml preparation (DRUGS.C's default)
           end; {with}
         end; {case model}
       end; {Etomidate models}
     end; {case drug}
   end;
   fmodelParams.Ce50 := calc_Ce50(AgeD);
   BuildMatrices;
end;

// The matrix of first differentials, its eigen-decomposition and the
// one-pump-cycle transition matrices, from the rate constants as they
// stand. Called by Create, and again by ScaleParameters.
procedure TM3Comp.BuildMatrices;
var
  EigValsZ, EigVecsZ : TVMobjZ;
  Ones4R : TVMobj;
begin
// Create Matrix for evaluation of first differentials. Can be used by
// either analytic or numerical methods to solve system.
   with fmodelParams do begin
       K := k10+k12+k13;
       DiffMatrix := TVMobj.Create(4,4,[-K,   k21, k31,   0,
                                          k12,-k21, 0,     0,
                                          k13,   0,-k31,   0,
                                          ke0,   0,   0,-ke0]);

// Compute eigenvalues and eigenvectors of matrix for analytic solution.
// EigDecompose (newVMComplex.pas) always returns complex results (a real
// nonsymmetric matrix can have complex eigenvalues in general); this
// system's eigenvalues are physically real, so only the real part is kept -
// same as the original's own Real(...) calls right after MtxVec's .Eig.
       EigDecompose(DiffMatrix, EigValsZ, EigVecsZ);
       Eigenvals := GetRealPart(EigValsZ);
       EigenVecs := GetRealPart(EigVecsZ);
//  Now create W and X, the matrix-exponential-based transition matrices
//  used by Pump_Arbitrary_Infusion/Analytic_Single_Step for one pump-cycle
//  (T_Pump seconds) steps: X = exp(A*T_Pump/60), W = (X-I)*A^-1.
       P_Inv := Invert(EigenVecs);
       A_Inv := Invert(DiffMatrix);
       Ones4R := TVMobj.Create(4,1,[1,1,1,1]);
       I := Diag(Ones4R);                       // 4x4 identity
       X := Diag(Exp(Eigenvals*(T_Pump/60)));   // Gamma: exp(D*T_Pump/60) in eigenbasis
       W := MatMult(EigenVecs,MatMult(X,P_Inv)); // X is now the true matrix exponential
       X := CopyObj(W);
       W := MatMult((X-I),A_inv);
   end;
end;

// Makes this an individual rather than the typical patient: multiplies
// V1, V2, V3, the elimination clearance, the two inter-compartmental
// clearances, ke0 and Ce50 by the eight factors given, in that order,
// and rebuilds the matrices. (Done on the rate constants, so it serves
// the models that are given as rate constants too.)
procedure TM3Comp.ScaleParameters(const F: array of Double);
begin
  if Length(F) <> 8 then raise Exception.Create('ScaleParameters wants 8 factors');
  with fmodelParams do begin
    k10 := k10 * F[3] / F[0];
    k12 := k12 * F[4] / F[0];
    k21 := k21 * F[4] / F[1];
    k13 := k13 * F[5] / F[0];
    k31 := k31 * F[5] / F[2];
    V1 := V1 * F[0];
    V2 := V2 * F[1];
    V3 := V3 * F[2];
    Cl1 := Cl1 * F[3];
    Cl2 := Cl2 * F[4];
    Cl3 := Cl3 * F[5];
    ke0 := ke0 * F[6];
    Ce50 := Ce50 * F[7];
  end;
  BuildMatrices;
end;


end.
