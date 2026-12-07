program hfjvrun;

{ HFJV in a supine adult: the steady ventilator cycle against rate, with
  the abdomen as a fluid (FEM, uAbdomenFluid) or lumped.

  Prints:
    1. the jet, from JetVent's bench data;
    2. the respiratory system's impedance below the jet, Zrs = Rrs + i Xrs
       (lower airways, lung, chest wall, abdomen), and with the upper
       airway added - the second is what forced oscillation at the mouth
       measures, for comparison with the literature;
    3. a sweep of rate at the chosen pressure and I:E: tidal volume, how
       much of it the diaphragm carries, mean and peak alveolar pressure,
       mean tracheal pressure, jet and entrained volumes per cycle, VT/VD,
       f VT^2, the effective alveolar ventilation and the steady PaCO2
       (uThorax's AlveolarVentHFV: Krogh, then Venegas 1986 below
       VT = 1.2 VD; PaCO2HFV, on the share not lost to alveolar dead
       space);
    4. at the chosen rate, the anterior abdominal wall's motion at the
       fundamental along the midline from diaphragm to pelvis -
       amplitude and phase, which show the gravity-tension waves and
       their reflection from the pelvis.

  Options: --dp=<bar> (2), --rate=<per min> (200), --ie=<I:E as E/I> (1),
           --cannula=<0..5> (2, Biro: Lindholm, Cook, Biro, 14G, 16G, 18G),
           --calculated (Crane flow instead of the bench), --nopump (the
           jet's pressure rise held at the stall pressure, the earlier
           model, rather than falling to 0 at the bench's open-air
           entrainment), --lumped,
           --vfile=<file> (only write the cycle every 20 /min, 40-900, as
           CSV for plot_ventilation.py; 20 harmonics unless --harm;
           --vmin, --vmax and --vstep change the rates),
           --zfile=<file> (only write the impedance, 0.25-20 Hz, as CSV
           for plot_impedance.py),
           --anim=<file> (only write one cycle of the wall's motion for
           anim_wall.py, nothing else),
           --eigdump=<prefix> (only write E and A as triplets to
           <prefix>.txt, and the dofs and surface weights eig_modes.py
           needs to <prefix>_dofs.txt; with --eig=<Hz>, also a
           shift-invert Krylov basis about i 2 pi <Hz> for eig_modes.py,
           --krylov=<m> vectors (80), to <prefix>_kry<Hz>.bin),
           --eigvm=<Hz> (only print the modes up to 2 x <Hz>, found in
           Pascal by newVM alone: real shift-invert Arnoldi about
           -2 pi <Hz> and EigDecompose on the Hessenberg matrix; no files,
           no Python; --krylov as above),
           --freq=<file> (only write the frequency analysis HFJVView's
           second tab shows, up to --fmax=<per min> (600): the impedance
           of the thorax's rib cage, of the abdomen, of the chest wall and
           of the respiratory system every 10 /min, where each reactance
           crosses zero, the thorax's and the abdomen's own modes (the
           pleural pressure held) and the coupled system's, both from
           shift-invert Arnoldi about one real and four imaginary shifts;
           --allmodes prints every own mode found; --krylov as above; see
           FreqFile),
           --rua=<cmH2O/(L/s)> (1.0) and --kua=<cmH2O/(L/s)^2> (1.0), the
           upper airway's laminar and turbulent loss (--kua=0 --rua=2 is
           the earlier linear model), --glottis=<cm2> (0.8, the
           glottis's aperture; 0 leaves it out),
           --etal=<eta> and --etacw=<eta> (0.15 each), the lung's and
           the chest wall's tissue hysteresivity (constant-phase tissue;
           0 is the earlier constant tissue resistance),
           --cwall=<Pa s/m> (0) and --cdia=<Pa s/m> (0), extra viscous
           damping on the anterior wall and the FEM diaphragm,
           --eab=<cmH2O/L> (8, the lumped E_di), the abdominal contents'
           viscoelastic elastance at 0.25 Hz, as a constant-phase
           foundation under both walls (0 leaves it out), --veeta=<eta>
           (0.15) its hysteresivity, --wallx=<factor> and --diax=<factor>
           (1 each) scaling that foundation under the anterior wall and
           under the diaphragm separately,
           --twall=<N/m> (100) and --tdia=<N/m> (50), the resting tension
           of the anterior wall's and the diaphragm's membranes,
           --gas=<mL> (150), bowel gas, compressed adiabatically,
           --abfat=<%> (20), fat as a percentage of the anterior wall
           (20 mm of muscle plus fat) and of the contents (density, and
           a softer foundation: fat taken as 0.3 x the lean stiffness),
           --nochest (keep the 70 kg chest at any --weight; by default the
           lung, FRC, lower airway, rib cage and abdominal load follow
           the torso's BMI, see ObeseBMI), --el --frc --raw --erc --irc
           (override those: cmH2O/L, L, cmH2O/(L/s), cmH2O/L, cmH2O s2/L),
           --alpha=<1/s>, the abdominal drag; by default it follows
           --abfat (DragForFat: 70 /s at 20 % fat or less, overdamping the
           abdominal mode as measured in slim patients, falling
           log-linearly to 6.5 /s at 33 %, zeta ~0.18, the fit to three
           obese patients, and held there above), --steps (also time-step the
           chosen rate as a check), --harm=<n> (30, harmonics per cycle;
           VT within ~1 % of 60).
           --vco2=<mL/min> (200), CO2 production, for the PaCO2 column,
           --falv=<fraction> (0.15), alveolar dead space as a fraction of
           alveolar ventilation (VDalv/VTalv; PaCO2HFV),
           --vd=<mL>, the anatomical dead space below the jet, which only
           VT/VD, VA, PaCO2 and the files' dead space column use; by default from
           --height (uThorax's DeadSpaceBelowJet: Hart 1963's height
           equation less 72 mL extrathoracic, 79 mL at 1.75 m),
           --tilt=<degrees> (0), head up: gravity turns towards the feet
           in the torso's abdomen (g cos on the anterior wall, g sin on
           the diaphragm, in the surfaces' gravity term). With --tiltlung
           the lung follows too: the tilt's change of hydrostatic pressure
           on the diaphragm and wall, applied as a static load (TiltFRC),
           gives the rise in FRC, and the lung's elastance and the airway's
           resistance follow FRC as they do across BMI (TiltLung).
  Abdomen: the gmsh torso (uTorsoAbdomen, Defibrillation's trunk) by
           default, --height=<m> (1.75), --weight=<kg> (70), --size=<mm>
           (12, mesh size); or --box for the 300 x 260 x 140 mm box.

  Build (from this folder; the FEM4 paths are for the torso's gmsh reader):
    fpc -O2 -FUlib -Fu../../../newVM -Fi../../../newVM -Fu../../../demos/JetVent
        -Fu../Defibrillation -Fu../ThermEx1 -Fu../../../Anaesthetics/PK-PD_FPC
        -Fu../../../newVM/Graphs -Fu"../../../newVM/Delphi OOFEM/FEM4/Development/Source/<dir>"
        (one -Fu for each <dir> of Algebra Analytical Applications Assembly
        Elements Expression Imposer Mesh System) hfjvrun.lpr }

{$mode delphi}{$H+}

uses
  {$IFDEF UNIX}cthreads,{$ENDIF}
  SysUtils, StrUtils, Math, cblas, OneAPI, newVM, newVMComplex, newVMsparse, uDescriptor, uAbdomenFluid,
  uAbdomenBox, uTorsoAbdomen, uThorax, uHFJVSolve, uJetCalcVM;

function Opt(const Name : String; Def : Double) : Double;
var
  i : Integer;
  s : String;
begin
  Result := Def;
  for i := 1 to ParamCount do
  begin
    s := ParamStr(i);
    if Pos('--' + Name + '=', s) = 1 then
      Result := StrToFloat(Copy(s, Length(Name) + 4, MaxInt));
  end;
end;

function StrOpt(const Name : String) : String;
var
  i : Integer;
begin
  Result := '';
  for i := 1 to ParamCount do
    if Pos('--' + Name + '=', ParamStr(i)) = 1 then
      Result := Copy(ParamStr(i), Length(Name) + 4, MaxInt);
end;

function Flag(const Name : String) : Boolean;
var
  i : Integer;
begin
  Result := False;
  for i := 1 to ParamCount do
    if ParamStr(i) = '--' + Name then Result := True;
end;

var
  Lumped, UseBox : Boolean;
  Alpha, CWall, CDia, EAb, VEEta, GasML, AbFat, BMI, Tilt, TiltDV, WallX, DiaX, TWall, TDia : Double;
  // the abdomen as built, for the report
  WallFat, WallMass, ContentsRho, KFound, AreaWall, AreaDia : Double;
  NHarm : Integer;
  Box : TAbdomenBox;
  Torso : TTorsoAbdomen;
  F : TAbdomenFluid;
  Sys : TDescriptorSystem;
  Th : TThorax;
  P0 : TThoraxParams;

const
  RhoFat = 900; RhoLean = 1060;  // kg/m3
  WallMuscle = 0.020;            // m of lean tissue in the anterior wall
  FatSoftness = 0.3;             // fat's stiffness / lean tissue's (assumed)
  FatRef = 0.20;                 // the fat fraction EAb is calibrated at
  // the drag's calibration (measured: overdamped when slim; obese, 180-220
  // /min with zeta 0.2-0.5). From the abdominal mode's eigenvalues on the
  // 1.80 m 120 kg torso at 40 % fat: alpha 5/10/20/40 /s gives zeta
  // 0.17/0.27/0.45/0.79, f_n 3.6-4.2 Hz; and on 1.75 m 67 kg at 10 %:
  // 0.18/0.48/0.83 at 5/20/40, 0.96 at 50, overdamped at 70. Body size and
  // fat as otherwise modelled barely move zeta, so the drag carries it.
  // The obese end point is one patient (2026-12-01): 103 kg, 1.76 m, 33 %
  // body fat, abdominal resonance 239 /min with zeta 0.184. At --abfat=33
  // the exact modes give zeta 0.185 (f_n 3.90 Hz, f_d 230 /min) at 6.3 /s;
  // it was 15 /s at 40 % fat, which gave this man zeta 0.52.
  DragLean = 70;  FatLean = 0.20;   // 1/s, at and below this fat fraction
  // Checked 2026-12-07 against three patients, the coupled abdominal mode's
  // zeta against the measured one (--eigvm=3.5 at --alpha 3.5 and 6.5, with
  // AbdomenLoad's stiffness; zeta is linear in the drag, 0.018-0.023 per /s):
  //   103 kg, 1.76 m, M, 33 % fat: zeta 0.184 -> 6.2 /s
  //   113 kg, 1.69 m, M, 39 % fat: zeta 0.134 -> 2.8 /s (a poor fit, r2 0.76)
  //   131 kg, 1.70 m, F, 52 % fat: zeta 0.217 -> 6.5 /s
  // At 6.5 /s the model gives 0.189, 0.215 and 0.216. Least squares over the
  // three would be 5.1 /s (0.162, 0.183, 0.182); 6.5 is kept because the two
  // well-fitted decays agree on it.
  DragObese = 6.5;  FatObese = 0.33;  // 1/s, zeta ~0.18; at and above

  // The chest at a high BMI, as obese over normal-weight ratios in
  // anaesthetised, paralysed supine adults. They apply in full at
  // ObeseBMI, the 150 kg, 1.75 m man and about the BMI of the morbidly
  // obese groups measured, and exponentially in BMI between (Pelosi 1998
  // found FRC and lung compliance exponential in BMI).
  RefBMI = 70 / (1.75 * 1.75);
  ObeseBMI = 150 / (1.75 * 1.75);
  LungERatio = 106.6 / 55.3;     // static lung compliance, Pelosi 1996 (Behazin 2010: 84/43)
  FRCRatio = 0.665 / 1.691;      // helium dilution, Pelosi 1996
  RawObese = 4.7;                // cmH2O/(L/s), Rmin,L in Pelosi 1996's obese group
  ChestWallRatio = 0.223 / 0.195; // chest wall compliance before surgery, Behazin 2010
  // The contents' stiffness (before the fat's softening) that gives the
  // 150 kg man's chest wall, rib cage in parallel with the FEM diaphragm
  // and abdomen, ChestWallRatio x the 70 kg man's at 0.25 Hz; from --zfile runs
  AbdomenRatio = 2.015;

function DragForFat(f : Double) : Double;
// log-linear in the fat fraction between the two calibration points
begin
  f := EnsureRange(f, FatLean, FatObese);
  Result := DragLean * Power(DragObese / DragLean, (f - FatLean) / (FatObese - FatLean));
end;

function BMIPower(Ratio, BMI : Double) : Double;
// Ratio at ObeseBMI, 1 at or below RefBMI, exponential in BMI
begin
  if BMI <= RefBMI + 1e-6 then Result := 1
  else Result := Power(Ratio, (BMI - RefBMI) / (ObeseBMI - RefBMI));
end;

function AbdomenLoad(ERef, BMI : Double) : Double;
// The abdominal contents' elastance at 0.25 Hz, cmH2O/L (before the fat's
// softening), from the 70 kg man's ERef. Up to about BMI 33 it rises with
// BMI by AbdomenRatio (Behazin's chest wall). Above that it follows three
// patients' measured abdominal resonance (2026-12-07): the elastance that
// puts the coupled abdominal mode's f_n (--eigvm=3.5, drag 6.5 /s) on the
// measured frequency is
//   103 kg, 1.76 m, BMI 33.3, 239 /min: 11.5 cmH2O/L (AbdomenRatio's 10.6)
//   113 kg, 1.69 m, BMI 39.6, 187 /min:  2.35        (12.5)
//   131 kg, 1.70 m, BMI 45.3, 177 /min:  1.1         (14.6)
// and the least-squares line through ln E against BMI is
// ln E = SoftLnE - SoftSlope (BMI - SoftBMI): 10.3, 3.0 and 0.98 cmH2O/L,
// f_n 232, 192 and 176 /min. The two rules cross at BMI 33.1 (10.5 cmH2O/L)
// and the lower one is taken. So above BMI 33 the foundation fades and the
// mode falls towards gravity's and the wall tension's own (about 169 /min).
// That the contents of the very obese are this soft is what three patients'
// frequencies ask of this model, not a measured stiffness, and it leaves the
// chest wall at 0.25 Hz softer than Behazin's above BMI 33.
const
  SoftLnE = 1.135; SoftSlope = 0.195; SoftBMI = 39.38;
begin
  Result := Min(ERef * BMIPower(AbdomenRatio, BMI),
    Exp(SoftLnE - SoftSlope * (BMI - SoftBMI)));
end;

function WallMassOf(Fat : Double) : Double;
// kg/m2: WallMuscle of lean tissue with fat making the fraction Fat of it
begin
  Result := RhoLean * WallMuscle + RhoFat * WallMuscle * Fat / (1 - Fat);
end;

procedure BuildModel(const P : TThoraxParams);
var
  X, Y, Z : TDoubleArray;
  Tets : TIntegerArray;
begin
  FreeAndNil(Th); FreeAndNil(Sys); FreeAndNil(F);
  Sys := TDescriptorSystem.Create;
  Th := TThorax.Create;
  Th.P := P;
  if Lumped then
  begin
    Th.AddToSystem(Sys, nil, 0);
    Exit;
  end;
  F := TAbdomenFluid.Create;
  // fat and lean soft tissue at 37 C, AbFat % fat by volume
  ContentsRho := AbFat * RhoFat + (1 - AbFat) * RhoLean;
  F.Rho := ContentsRho;
  F.Alpha := Alpha;
  F.VEEta := VEEta;
  F.GasVolume := GasML * 1e-6;
  // the wall: WallMuscle of lean tissue and fat making AbFat of it
  WallFat := WallMuscle * AbFat / (1 - AbFat);
  WallMass := RhoLean * WallMuscle + RhoFat * WallFat;
  // supine, anterior wall up: +z in the box, +y in the torso
  // head up by Tilt, gravity gains a part towards the feet (-z in the torso)
  if UseBox then F.G := Vec3(0, 0, -9.81)
  else F.G := Vec3(0, -9.81 * Cos(DegToRad(Tilt)), -9.81 * Sin(DegToRad(Tilt)));
  SetLength(F.Surfaces, 3);
  with F.Surfaces[SurfWall] do
  begin
    Moving := True; Tension := TWall; Damping := CWall; Clamp := True;
    Mass := WallMass;
  end;
  with F.Surfaces[SurfDiaphragm] do
  begin
    Moving := True; Mass := 4; Tension := TDia; Damping := CDia; Clamp := True;
  end;
  if UseBox then
  begin
    BuildBox(20, 18, 10, Box.L, Box.W, Box.H, X, Y, Z, Tets);
    F.SetMesh(X, Y, Z, Tets);
    F.FindBoundary(Box.Classify);
  end
  else
  begin
    Torso.BuildMesh(X, Y, Z, Tets);
    F.SetMesh(X, Y, Z, Tets);
    F.FindBoundary(Torso.Classify);
  end;
  // the foundation's stiffness: alone, it gives the contents the
  // elastance EAb at FRef for a volume pushed in at the diaphragm and out
  // at the wall (the two in series), softened by the fat
  AreaWall := F.SurfaceArea(SurfWall);
  AreaDia := F.SurfaceArea(SurfDiaphragm);
  KFound := EAb * EUnit / (1 / AreaDia + 1 / AreaWall)
    * ((1 - AbFat) + FatSoftness * AbFat) / ((1 - FatRef) + FatSoftness * FatRef);
  // --wallx and --diax scale it under each surface: the two are in series
  // through the incompressible contents, so the contents' elastance becomes
  // KFound (WallX / AreaWall + DiaX / AreaDia)
  F.Surfaces[SurfWall].VEStiff := WallX * KFound;
  F.Surfaces[SurfDiaphragm].VEStiff := DiaX * KFound;
  F.AddToSystem(Sys);
  Th.AddToSystem(Sys, F, SurfDiaphragm);
end;

function TiltFRC : Double;
// The rise in lung volume (L) that tilting the supine torso head up by Tilt
// gives. The contents' hydrostatic pressure changes by rho dg . x, dg the
// change of the gravity vector; on the diaphragm and the wall that is a
// load, and the model's answer to it at FRef (0.25 Hz, where its
// elastances are calibrated; inertia is nothing there) is the static
// shift. A uniform part of the pressure does no work (incompressible).
// Only the abdomen's gravity is in this: not the rib cage's own weight.
var
  B, Zr, Xr, Xi : TVMobj;
  ww, wd : TDoubleArray;
  q, nd : Integer;
  dgy, dgz : Double;
begin
  dgy := -9.81 * (Cos(DegToRad(Tilt)) - 1);
  dgz := -9.81 * Sin(DegToRad(Tilt));
  ww := F.SurfaceWeights(SurfWall);
  wd := F.SurfaceWeights(SurfDiaphragm);
  B := TVMobj.Create(Sys.N, 1);
  Zr := TVMobj.Create(Sys.N, 1);
  for q := 0 to F.NbMovingDofs - 1 do
    if not F.Clamped[q] then
    begin
      nd := F.MovNode[q];
      B.DataPtr[F.VBase + q] := (ww[q] + wd[q]) * F.Rho * (dgy * F.Y[nd] + dgz * F.Z[nd]);
    end;
  Sys.SolveFrequency(2 * Pi * 0.25, B, Zr, Xr, Xi);
  Result := Th.VL(Xr) / Litre;
end;

procedure TiltLung(var P : TThoraxParams; dV : Double);
// The lung at the higher FRC: its elastance and the lower airway's
// resistance move with FRC as they do between the normal and the obese
// (the BMI ratios above, as powers of the FRC ratio). An assumption: that
// a lung reinflated by posture is like a less obese one at the same FRC.
var
  r : Double;
begin
  r := (P.VFRC + dV) / P.VFRC;
  P.EL := P.EL * Power(r, Ln(LungERatio) / Ln(FRCRatio));
  P.Raw := P.Raw * Power(r, Ln(RawObese / DefaultThoraxParams.Raw) / Ln(FRCRatio));
  P.VFRC := P.VFRC + dV;
end;

procedure ImpedanceAt(f : Double; out Rrs, Xrs : Double);
// Zrs below the jet: a unit pressure source in the lower airway with no
// jet flow drives Q_aw = 1/(Zua + Zrs)
var
  w, q2 : Double;
  B, Zr, Xr, Xi : TVMobj;
begin
  w := 2 * Pi * f;
  B := TVMobj.Create(Sys.N, 1);
  Zr := TVMobj.Create(Sys.N, 1);
  B.DataPtr[Th.iQaw] := 1;
  Sys.SolveFrequency(w, B, Zr, Xr, Xi);
  q2 := Sqr(Xr.DataPtr[Th.iQaw]) + Sqr(Xi.DataPtr[Th.iQaw]);
  Rrs := Xr.DataPtr[Th.iQaw] / q2 - Th.P.Rua * RUnit;
  Xrs := -Xi.DataPtr[Th.iQaw] / q2 - w * Th.IuaSI;
end;

procedure Impedance;
const
  Fs : array[0..9] of Double = (1, 2, 3, 4, 5, 6, 8, 10, 15, 20);
var
  i : Integer;
  w, Rrs, Xrs : Double;
begin
  WriteLn('Impedance below the jet (and at the mouth, + upper airway at zero flow), cmH2O/(L/s):');
  WriteLn('    f Hz      Rrs      Xrs    |   Rmouth   Xmouth');
  for i := 0 to High(Fs) do
  begin
    w := 2 * Pi * Fs[i];
    ImpedanceAt(Fs[i], Rrs, Xrs);
    WriteLn(Format('  %6.1f  %7.2f  %7.2f    |  %7.2f  %7.2f',
      [Fs[i], Rrs / RUnit, Xrs / RUnit, (Rrs + Th.P.Rua * RUnit) / RUnit,
       (Xrs + w * Th.IuaSI) / RUnit]));
  end;
  WriteLn;
end;

procedure ImpedanceFile(const Fn : String);
// 0.25 to 20 Hz in 0.25 Hz steps, for plot_impedance.py
var
  i : Integer;
  f, Rrs, Xrs : Double;
  Fo : TextFile;
begin
  AssignFile(Fo, Fn);
  ReWrite(Fo);
  WriteLn(Fo, 'f_Hz,Rrs,Xrs,Rmouth,Xmouth');
  for i := 1 to 80 do
  begin
    f := 0.25 * i;
    ImpedanceAt(f, Rrs, Xrs);
    WriteLn(Fo, Format('%.2f,%.4f,%.4f,%.4f,%.4f', [f, Rrs / RUnit, Xrs / RUnit,
      (Rrs + Th.P.Rua * RUnit) / RUnit, (Xrs + 2 * Pi * f * Th.IuaSI) / RUnit]));
    Write(#13'  ', i, ' of 80');
  end;
  WriteLn;
  CloseFile(Fo);
  WriteLn('Wrote ', Fn);
end;

procedure Sweep;
const
  Rates : array[0..9] of Integer = (60, 100, 150, 200, 250, 300, 400, 500, 600, 800);
var
  i : Integer;
  P : TThoraxParams;
  C : TCycle;
  S : TCycleSummary;
  Cache : TResponseCache;
begin
  // the forcing pattern doesn't change with rate, so each frequency is
  // solved once however many rates share it as a harmonic
  Cache := TResponseCache.Create;
  WriteLn(Format('Sweep of rate at %.1f bar, I:E 1:%.2g (Ti %.2f):', [P0.DrivingP, (1 - P0.Ti) / P0.Ti, P0.Ti]));
  WriteLn(' rate/min   VT mL  dia %  PAmean PAmax PAmin  Ptmean  jet mL entr mL  VT/VD  fVT2 L2/s  VA L/min PaCO2 kPa');
  for i := 0 to High(Rates) do
  begin
    P := P0;
    P.Freq := Rates[i] / 60;
    Th.P := P;   // only the forcing changes with rate: no rebuild needed
    C := CycleByHarmonics(Sys, Th, NHarm, 600, Cache);
    S := Summarise(C, Th);
    WriteLn(Format('  %5d   %7.1f  %5.0f  %6.2f %5.2f %5.2f  %6.2f  %6.1f  %6.1f  %5.2f   %7.4f  %7.2f  %7.2f',
      [Rates[i], 1000 * S.VT, 100 * S.VTdi / S.VT, S.PAmean, S.PAmax, S.PAmin, S.Ptmean,
       1000 * S.JetVol, 1000 * S.EntrainVol, S.VTVD, S.FVT2, S.VA, S.PaCO2]));
  end;
  Th.P := P0;
  Cache.Free;
  WriteLn;
end;

procedure WallWaves;
const
  NX = 9;
var
  Xr, Xi, Ur, Ui : TVMobj;
  i, k, best : Integer;
  w, x, d, bd, amp, ph, hn, z0, z1, zk, yk, ar, ai, br, bi, yr, yi, S0 : Double;
  Sr, Si : TDoubleArray;
  nd : Integer;
begin
  w := 2 * Pi * P0.Freq;
  // the fundamental: 2 c_1 times the jet's response, plus the upper
  // airway's turbulent loss's first harmonic times its own
  UpperAirwaySource(Sys, Th, NHarm, nil, S0, Sr, Si);
  HarmonicResponses(Sys, Th, w, Xr, Xi, Ur, Ui);
  ar := 2 * Sin(2 * Pi * P0.Ti) / (2 * Pi);
  ai := -2 * (1 - Cos(2 * Pi * P0.Ti)) / (2 * Pi);
  br := 2 * Sr[1];
  bi := 2 * Si[1];
  for k := 0 to Sys.N - 1 do
  begin
    yr := ar * Xr.DataPtr[k] - ai * Xi.DataPtr[k] + br * Ur.DataPtr[k] - bi * Ui.DataPtr[k];
    yi := ai * Xr.DataPtr[k] + ar * Xi.DataPtr[k] + bi * Ur.DataPtr[k] + br * Ui.DataPtr[k];
    Xr.DataPtr[k] := yr;
    Xi.DataPtr[k] := yi;
  end;
  hn := 1;
  WriteLn(Format('Anterior wall at the fundamental (%.2f Hz), midline, diaphragm to pelvis:', [P0.Freq]));
  if UseBox then
    WriteLn('    x mm   |eta| um   phase deg')
  else
  begin
    // the torso's wall runs from the pubis to the xiphoid
    z0 := Torso.LowZ(Pi / 2); z1 := Torso.CostalZ(Pi / 2);
    WriteLn('    z mm   |eta| um   phase deg   (z above the perineum: pubis ',
      Round(1000 * z0), ', xiphoid ', Round(1000 * z1), ')');
  end;
  for i := 0 to NX - 1 do
  begin
    best := -1; bd := 1e30;
    if UseBox then
    begin
      x := Box.L * i / (NX - 1);
      for k := 0 to F.NbMovingDofs - 1 do
        if Abs(F.Z[F.MovNode[k]] - Box.H) < 1e-9 then
        begin
          d := Sqr(F.X[F.MovNode[k]] - x) + Sqr(F.Y[F.MovNode[k]] - Box.W / 2);
          if d < bd then begin bd := d; best := k; end;
        end;
    end
    else
    begin
      // from the xiphoid down to the pubis, the wall node nearest the
      // front midline (x = 0, highest y) at each height
      x := z1 + (z0 - z1) * i / (NX - 1);
      for k := 0 to F.NbMovingDofs - 1 do
      begin
        nd := F.MovNode[k];
        yk := F.Y[nd]; zk := F.Z[nd];
        if Abs(zk - x) > 0.6 * Torso.MeshSize then Continue;
        if yk < Torso.Body.Cy then Continue;
        // wall nodes only: below the diaphragm's rim at the front
        if zk > Torso.RimZ(Pi / 2) - 0.002 then Continue;
        d := Sqr(F.X[nd]) + 0.25 * Sqr(zk - x);
        if d < bd then begin bd := d; best := k; end;
      end;
    end;
    if best < 0 then Continue;
    amp := hn * Sqrt(Sqr(Xr.DataPtr[F.EtaBase + best]) + Sqr(Xi.DataPtr[F.EtaBase + best]));
    ph := RadToDeg(ArcTan2(Xi.DataPtr[F.EtaBase + best], Xr.DataPtr[F.EtaBase + best]));
    if UseBox then x := F.X[F.MovNode[best]] else x := F.Z[F.MovNode[best]];
    WriteLn(Format('  %6.0f  %9.1f   %8.1f%s', [1000 * x, 1e6 * amp, ph,
      StrUtils.IfThen(F.Clamped[best], '  (clamped edge)', '')]));
  end;
  WriteLn;
end;

procedure VentFile(const Fn : String);
// the steady cycle every 20 /min from 40 to 900 /min (--vmin, --vmax,
// --vstep), as CSV for plot_ventilation.py; 20 harmonics unless --harm is
// given. Rates on a common step share harmonics, each solved once.
var
  r, nh, r1, dr : Integer;
  P : TThoraxParams;
  C : TCycle;
  S : TCycleSummary;
  Cache : TResponseCache;
  Fo : TextFile;
begin
  nh := Round(Opt('harm', 20));
  Cache := TResponseCache.Create;
  AssignFile(Fo, Fn);
  ReWrite(Fo);
  WriteLn(Fo, 'rate_min,VT_mL,VTdi_mL,VD_mL,PAmean,PAmax,jet_mL,entrained_mL,Ptmean,Ptmax,VA_Lmin,FAlv,VCO2_mLmin,PaCO2_kPa');
  r := Round(Opt('vmin', 40));
  r1 := Round(Opt('vmax', 900));
  dr := Max(1, Round(Opt('vstep', 20)));
  while r <= r1 do
  begin
    P := P0;
    P.Freq := r / 60;
    Th.P := P;
    C := CycleByHarmonics(Sys, Th, nh, 600, Cache);
    S := Summarise(C, Th);
    WriteLn(Fo, Format('%d,%.3f,%.3f,%.1f,%.4f,%.4f,%.3f,%.3f,%.4f,%.4f,%.4f,%.3f,%.0f,%.4f',
      [r, 1000 * S.VT, 1000 * S.VTdi, 1000 * P.VD, S.PAmean, S.PAmax,
       1000 * S.JetVol, 1000 * S.EntrainVol, S.Ptmean, S.Ptmax, S.VA, P.FAlv, P.VCO2, S.PaCO2]));
    Write(#13'  ', r, ' /min');
    Inc(r, dr);
  end;
  WriteLn;
  Th.P := P0;
  Cache.Free;
  CloseFile(Fo);
  WriteLn('Wrote ', Fn);
end;

procedure AnimFile(const Fn : String);
// one steady cycle of every moving node's displacement (the mean taken
// out), summed over harmonics 1..NHarm, plus the lung volume, for an
// animation: see anim_wall.py
const
  NS = 48;
var
  Xr, Xi, Ur, Ui : TVMobj;
  n, k, j, a, it : Integer;
  w, th_, ar, ai, br, bi, yr, yi, t, Per, S0 : Double;
  Sr, Si : TDoubleArray;
  Eta : array of array of Double;
  VLt : array[0..NS - 1] of Double;
  tri : TIntegerArray;
  Fo : TextFile;
begin
  Per := 1 / P0.Freq;
  SetLength(Eta, F.NbMovingDofs, NS);
  for j := 0 to NS - 1 do VLt[j] := 0;
  // the upper airway's turbulent loss over the cycle, as harmonics of a
  // forcing on its row (nothing when K_ua = 0)
  it := UpperAirwaySource(Sys, Th, NHarm, nil, S0, Sr, Si);
  if it > 0 then
    WriteLn('  upper airway balanced in ', it, ' Newton iterations');
  for n := 1 to NHarm do
  begin
    w := 2 * Pi * P0.Freq * n;
    th_ := 2 * Pi * n * P0.Ti;
    ar := 2 * Sin(th_) / (2 * Pi * n);
    ai := -2 * (1 - Cos(th_)) / (2 * Pi * n);
    br := 2 * Sr[n];
    bi := 2 * Si[n];
    // X := (ar + i ai) X_jet + (br + i bi) X_ua
    HarmonicResponses(Sys, Th, w, Xr, Xi, Ur, Ui);
    for k := 0 to Sys.N - 1 do
    begin
      yr := ar * Xr.DataPtr[k] - ai * Xi.DataPtr[k] + br * Ur.DataPtr[k] - bi * Ui.DataPtr[k];
      yi := ai * Xr.DataPtr[k] + ar * Xi.DataPtr[k] + bi * Ur.DataPtr[k] + br * Ui.DataPtr[k];
      Xr.DataPtr[k] := yr;
      Xi.DataPtr[k] := yi;
    end;
    ar := 1;
    ai := 0;
    for j := 0 to NS - 1 do
    begin
      t := Per * j / NS;
      for k := 0 to F.NbMovingDofs - 1 do
      begin
        yr := ar * Xr.DataPtr[F.EtaBase + k] - ai * Xi.DataPtr[F.EtaBase + k];
        yi := ai * Xr.DataPtr[F.EtaBase + k] + ar * Xi.DataPtr[F.EtaBase + k];
        Eta[k][j] := Eta[k][j] + yr * Cos(w * t) - yi * Sin(w * t);
      end;
      yr := ar * Th.VL(Xr) - ai * Th.VL(Xi);
      yi := ai * Th.VL(Xr) + ar * Th.VL(Xi);
      VLt[j] := VLt[j] + yr * Cos(w * t) - yi * Sin(w * t);
    end;
    Write(#13'  harmonic ', n, ' of ', NHarm);
  end;
  WriteLn;
  tri := F.TriNodes;
  AssignFile(Fo, Fn);
  ReWrite(Fo);
  WriteLn(Fo, 'rate ', 60 * P0.Freq:0:1, ' ti ', P0.Ti:0:3, ' dp ', P0.DrivingP:0:2, ' frames ', NS,
    ' period ', Per:0:6, ' box ', Ord(UseBox));
  WriteLn(Fo, 'nodes ', F.NbNodes);
  for k := 0 to F.NbNodes - 1 do
    WriteLn(Fo, F.X[k]:0:6, ' ', F.Y[k]:0:6, ' ', F.Z[k]:0:6);
  WriteLn(Fo, 'tris ', Length(F.TriSurf));
  for k := 0 to High(F.TriSurf) do
    WriteLn(Fo, tri[3 * k], ' ', tri[3 * k + 1], ' ', tri[3 * k + 2], ' ', F.TriSurf[k]);
  WriteLn(Fo, 'moving ', F.NbMovingDofs);
  for k := 0 to F.NbMovingDofs - 1 do
  begin
    a := F.MovNode[k];
    Write(Fo, a, ' ', Ord(F.Clamped[k]));
    for j := 0 to NS - 1 do Write(Fo, ' ', 1e6 * Eta[k][j]:0:2);   // um
    WriteLn(Fo);
  end;
  Write(Fo, 'vl');
  for j := 0 to NS - 1 do Write(Fo, ' ', 1e6 * VLt[j]:0:3);   // mL
  WriteLn(Fo);
  CloseFile(Fo);
  WriteLn('Wrote ', Fn);
end;

procedure EigDump(const Prefix : String);
// E, A and what labels a mode: the thorax's dofs, and per moving dof its
// node and its volume weight on the wall and on the diaphragm
var
  Fo : TextFile;
  ww, wd : TDoubleArray;
  k : Integer;
begin
  Sys.WriteTriplets(Prefix + '.txt');
  ww := F.SurfaceWeights(SurfWall);
  wd := F.SurfaceWeights(SurfDiaphragm);
  AssignFile(Fo, Prefix + '_dofs.txt');
  ReWrite(Fo);
  WriteLn(Fo, 'iQua ', Th.iQua, ' iPt ', Th.iPt, ' iQaw ', Th.iQaw, ' iPA ', Th.iPA,
    ' iPpl ', Th.iPpl, ' iVrc ', Th.iVrc, ' iQrc ', Th.iQrc, ' iVdi ', Th.iVdi, ' iQdi ', Th.iQdi);
  WriteLn(Fo, 'etabase ', F.EtaBase, ' moving ', F.NbMovingDofs);
  for k := 0 to F.NbMovingDofs - 1 do
    WriteLn(Fo, Format('%d %d %.10e %.10e %.6f %.6f %.6f', [F.MovNode[k], Ord(F.Clamped[k]),
      ww[k], wd[k], F.X[F.MovNode[k]], F.Y[F.MovNode[k]], F.Z[F.MovNode[k]]]));
  CloseFile(Fo);
  WriteLn('Wrote ', Prefix, '.txt and ', Prefix, '_dofs.txt (', Sys.N, ' unknowns)');
end;

procedure KrylovFile(const Fn : String; f0 : Double; m : Integer);
// Arnoldi on OP = (i w0 E - A)^-1 E, complex, with full
// reorthogonalisation: OP V_m = V_(m+1) H. OP's eigenvalues nu give the
// system's lambda = i w0 + 1/nu nearest the shift. Writes N, m, H and
// V (complex doubles, column by column) for eig_modes.py.
var
  LU : TPardisoFactor;
  N, j, i, k, pass : Integer;
  Vr, Vi : array of TDoubleArray;
  Hr, Hi : array of array of Double;
  B, X, Er, Ei, Tr, Ti : TVMobj;
  wr, wi : TDoubleArray;
  cr, ci, nrm : Double;
  Fo : File;
  w0 : Double;
  procedure ApplyOp(const xr, xi : TDoubleArray; var yr, yi : TDoubleArray);
  var q : Integer;
  begin
    Tr := TVMobj.Create(N, 1); Ti := TVMobj.Create(N, 1);
    Move(xr[0], Tr.DataPtr[0], N * SizeOf(Double));
    Move(xi[0], Ti.DataPtr[0], N * SizeOf(Double));
    Er := Sys.MulE(Tr); Ei := Sys.MulE(Ti);
    B := TVMobj.Create(2 * N, 1);
    Move(Er.DataPtr[0], B.DataPtr[0], N * SizeOf(Double));
    Move(Ei.DataPtr[0], B.DataPtr[N], N * SizeOf(Double));
    X := LU.Solve(B);
    SetLength(yr, N); SetLength(yi, N);
    for q := 0 to N - 1 do
    begin
      yr[q] := X.DataPtr[q]; yi[q] := X.DataPtr[N + q];
    end;
  end;
  function Norm2(const ar, ai : TDoubleArray) : Double;
  var q : Integer;
  begin
    Result := 0;
    for q := 0 to N - 1 do Result := Result + Sqr(ar[q]) + Sqr(ai[q]);
    Result := Sqrt(Result);
  end;
begin
  N := Sys.N;
  w0 := 2 * Pi * f0;
  WriteLn(Format('Shift-invert Arnoldi about %.3f Hz, %d vectors', [f0, m]));
  LU := Sys.FactorFrequency(w0);
  try
    SetLength(Vr, m + 1); SetLength(Vi, m + 1);
    SetLength(Hr, m + 1, m); SetLength(Hi, m + 1, m);
    // start: OP applied to a fixed pseudo-random vector, which removes
    // the algebraic (infinite-eigenvalue) part
    RandSeed := 777;
    SetLength(wr, N); SetLength(wi, N);
    for k := 0 to N - 1 do begin wr[k] := Random - 0.5; wi[k] := Random - 0.5; end;
    ApplyOp(wr, wi, Vr[0], Vi[0]);
    nrm := Norm2(Vr[0], Vi[0]);
    for k := 0 to N - 1 do begin Vr[0][k] := Vr[0][k] / nrm; Vi[0][k] := Vi[0][k] / nrm; end;
    for j := 0 to m - 1 do
    begin
      ApplyOp(Vr[j], Vi[j], wr, wi);
      for pass := 1 to 2 do
        for i := 0 to j do
        begin
          // c = V_i^H w
          cr := 0; ci := 0;
          for k := 0 to N - 1 do
          begin
            cr := cr + Vr[i][k] * wr[k] + Vi[i][k] * wi[k];
            ci := ci + Vr[i][k] * wi[k] - Vi[i][k] * wr[k];
          end;
          for k := 0 to N - 1 do
          begin
            wr[k] := wr[k] - (cr * Vr[i][k] - ci * Vi[i][k]);
            wi[k] := wi[k] - (cr * Vi[i][k] + ci * Vr[i][k]);
          end;
          Hr[i][j] := Hr[i][j] + cr; Hi[i][j] := Hi[i][j] + ci;
        end;
      nrm := Norm2(wr, wi);
      Hr[j + 1][j] := nrm; Hi[j + 1][j] := 0;
      SetLength(Vr[j + 1], N); SetLength(Vi[j + 1], N);
      for k := 0 to N - 1 do begin Vr[j + 1][k] := wr[k] / nrm; Vi[j + 1][k] := wi[k] / nrm; end;
      Write(#13'  vector ', j + 1, ' of ', m);
    end;
    WriteLn;
  finally
    LU.Free;
  end;
  AssignFile(Fo, Fn);
  ReWrite(Fo, 1);
  BlockWrite(Fo, N, SizeOf(Integer));
  BlockWrite(Fo, m, SizeOf(Integer));
  BlockWrite(Fo, f0, SizeOf(Double));
  for i := 0 to m do
    for j := 0 to m - 1 do
    begin
      BlockWrite(Fo, Hr[i][j], SizeOf(Double));
      BlockWrite(Fo, Hi[i][j], SizeOf(Double));
    end;
  for j := 0 to m - 1 do
  begin
    BlockWrite(Fo, Vr[j][0], N * SizeOf(Double));
    BlockWrite(Fo, Vi[j][0], N * SizeOf(Double));
  end;
  CloseFile(Fo);
  WriteLn('Wrote ', Fn);
end;

procedure EigVM(HzShift : Double; m : Integer);
// The modes near a real shift Sigma = -2 pi HzShift, with newVM alone:
// real Arnoldi on OP = (Sigma E - A)^-1 E (PARDISO, factorised once) gives
// a real m x m Hessenberg H; EigDecompose (LAPACKE_dgeev) gives its Ritz
// values nu and vectors y, so lambda = Sigma - 1/nu and x = V y (MatMult).
// A real shift sits on the decaying axis, among the heavily damped
// abdominal modes; each mode is checked by |A x - lambda E x| / |A x|.
type
  TModeRow = record
    fn, fd, zeta, res, Vw, Vd, share, VL : Double;
  end;
var
  LU : TPardisoFactor;
  N, j, i, k, pass, q, nm, eb, NRow : Integer;
  V : array of TDoubleArray;
  w : TDoubleArray;
  Hm, Vm, Yr, Yi, Xr, Xi, xc, yc, Axr, Axi, Exr, Exi : TVMobj;
  Ev, Evec : TVMobjZ;
  nu : TComplex16;
  c, nrm, Sigma, d, lr, li, rr, ri, ra, smax, a2, aw, er, ei : Double;
  vwr, vwi, vdr, vdi, vlr, vli, fmax : Double;
  ww, wd : TDoubleArray;
  Rows : array of TModeRow;
  Tmp : TModeRow;
  procedure ApplyOp(const x : TDoubleArray; var y : TDoubleArray);
  var T, Ex, Xs : TVMobj;
  begin
    T := TVMobj.Create(N, 1);
    Move(x[0], T.DataPtr[0], N * SizeOf(Double));
    Ex := Sys.MulE(T);
    Xs := LU.Solve(Ex);
    SetLength(y, N);
    Move(Xs.DataPtr[0], y[0], N * SizeOf(Double));
  end;
  function Col(const M : TVMobj; kc : Integer) : TVMobj;
  var r : Integer;
  begin
    Result := TVMobj.Create(M.Rows, 1);
    for r := 0 to M.Rows - 1 do Result.DataPtr[r] := M.DataPtr[r * M.Cols + kc];
  end;
begin
  N := Sys.N;
  Sigma := -2 * Pi * HzShift;
  WriteLn(Format('newVM shift-invert Arnoldi about the real shift %.2f /s (-2 pi x %.2f Hz), %d vectors',
    [Sigma, HzShift, m]));
  LU := Sys.FactorShift(Sigma);
  Hm := TVMobj.Create(m, m);
  SetLength(V, m + 1);
  try
    RandSeed := 777;
    SetLength(w, N);
    for k := 0 to N - 1 do w[k] := Random - 0.5;
    ApplyOp(w, V[0]);     // removes the algebraic (infinite) part
    nrm := 0;
    for k := 0 to N - 1 do nrm := nrm + Sqr(V[0][k]);
    nrm := Sqrt(nrm);
    for k := 0 to N - 1 do V[0][k] := V[0][k] / nrm;
    for j := 0 to m - 1 do
    begin
      ApplyOp(V[j], w);
      for pass := 1 to 2 do
        for i := 0 to j do
        begin
          c := 0;
          for k := 0 to N - 1 do c := c + V[i][k] * w[k];
          for k := 0 to N - 1 do w[k] := w[k] - c * V[i][k];
          Hm[i, j] := Hm[i, j] + c;
        end;
      nrm := 0;
      for k := 0 to N - 1 do nrm := nrm + Sqr(w[k]);
      nrm := Sqrt(nrm);
      if j + 1 < m then Hm[j + 1, j] := nrm;
      SetLength(V[j + 1], N);
      for k := 0 to N - 1 do V[j + 1][k] := w[k] / nrm;
      Write(#13'  vector ', j + 1, ' of ', m);
    end;
    WriteLn;
  finally
    LU.Free;
  end;

  // the m x m eigenproblem: newVM's EigDecompose
  EigDecompose(Hm, Ev, Evec);
  Vm := TVMobj.Create(N, m);
  for k := 0 to N - 1 do
    for j := 0 to m - 1 do Vm.DataPtr[k * m + j] := V[j][k];
  Yr := GetRealPart(Evec);
  Yi := GetImagPart(Evec);
  Xr := MatMult(Vm, Yr);     // Ritz vectors x = V y, real and imaginary parts
  Xi := MatMult(Vm, Yi);

  ww := F.SurfaceWeights(SurfWall);
  wd := F.SurfaceWeights(SurfDiaphragm);
  eb := F.EtaBase;
  nm := F.NbMovingDofs;
  fmax := 2 * HzShift;
  NRow := 0;
  SetLength(Rows, m);
  for k := 0 to m - 1 do
  begin
    nu := Ev[k, 0];
    d := Sqr(nu.re) + Sqr(nu.im);
    if d = 0 then Continue;
    lr := Sigma - nu.re / d;          // lambda = Sigma - 1/nu
    li := nu.im / d;
    if (li < -1e-9) or (Sqrt(lr * lr + li * li) / (2 * Pi) > fmax) then Continue;
    xc := Col(Xr, k); yc := Col(Xi, k);
    Axr := Sys.MulA(xc); Axi := Sys.MulA(yc);
    Exr := Sys.MulE(xc); Exi := Sys.MulE(yc);
    rr := 0; ra := 0;
    for q := 0 to N - 1 do
    begin
      er := Axr.DataPtr[q] - (lr * Exr.DataPtr[q] - li * Exi.DataPtr[q]);
      ei := Axi.DataPtr[q] - (lr * Exi.DataPtr[q] + li * Exr.DataPtr[q]);
      rr := rr + er * er + ei * ei;
      ra := ra + Sqr(Axr.DataPtr[q]) + Sqr(Axi.DataPtr[q]);
    end;
    // scale to 1 mm of peak surface displacement
    smax := 0; a2 := 0; aw := 0;
    vwr := 0; vwi := 0; vdr := 0; vdi := 0;
    for q := 0 to nm - 1 do
    begin
      er := xc.DataPtr[eb + q]; ei := yc.DataPtr[eb + q];
      ri := er * er + ei * ei;
      smax := Max(smax, Sqrt(ri));
      a2 := a2 + ri;
      if ww[q] <> 0 then aw := aw + ri;
      vwr := vwr + ww[q] * er; vwi := vwi + ww[q] * ei;
      vdr := vdr + wd[q] * er; vdi := vdi + wd[q] * ei;
    end;
    smax := smax * 1e3;
    vlr := xc.DataPtr[Th.iVrc] + vdr; vli := yc.DataPtr[Th.iVrc] + vdi;
    with Rows[NRow] do
    begin
      fn := Sqrt(lr * lr + li * li) / (2 * Pi);
      fd := li / (2 * Pi);
      zeta := -lr / Sqrt(lr * lr + li * li);
      res := Sqrt(rr / ra);
      Vw := 1e6 * Sqrt(vwr * vwr + vwi * vwi) / smax;
      Vd := 1e6 * Sqrt(vdr * vdr + vdi * vdi) / smax;
      share := 100 * aw / a2;
      VL := 1e6 * Sqrt(vlr * vlr + vli * vli) / smax;
    end;
    Inc(NRow);
  end;
  for i := 1 to NRow - 1 do      // sort by f_n
  begin
    Tmp := Rows[i]; j := i - 1;
    while (j >= 0) and (Rows[j].fn > Tmp.fn) do begin Rows[j + 1] := Rows[j]; Dec(j); end;
    Rows[j + 1] := Tmp;
  end;
  WriteLn('Volumes per mm of peak surface displacement; wall share of the surfaces'' displacement');
  WriteLn('   f_n Hz   f_d Hz    zeta       Q     resid   V_wall mL  V_dia mL  wall %  V_lung mL');
  for i := 0 to NRow - 1 do
    with Rows[i] do
      WriteLn(Format('%8.3f %8.3f %8.4f %7.2f  %8.1e  %9.2f %9.2f %6.0f %10.2f%s',
        [fn, fd, zeta, IfThen(zeta > 0, 1 / (2 * zeta), Infinity), res, Vw, Vd, share, VL,
         IfThen(res < 1e-6, '', '  (not converged)')]));
end;

{ ---- Frequency analysis of the thorax and the abdomen (--freq) ---- }

type
  TFreqMode = record
    lr, li : Double;                 // the eigenvalue, 1/s
    fn, fd, zeta, res : Double;
    Vw, Vd, Vrc, share : Double;     // mL per mm of peak surface displacement; wall %
    part : Integer;                  // what moves most: 0 the rib cage, 1 the abdomen, 2 neither
  end;

var
  FreqModes : array of TFreqMode;
  NFreqModes : Integer;

procedure AddFreqMode(const M : TFreqMode);
// one entry per eigenvalue: a mode found from two shifts keeps the better residual
var
  i : Integer;
  d : Double;
begin
  for i := 0 to NFreqModes - 1 do
  begin
    d := Sqrt(Sqr(FreqModes[i].lr - M.lr) + Sqr(FreqModes[i].li - M.li));
    if d <= 1e-5 * Max(1, Sqrt(Sqr(M.lr) + Sqr(M.li))) then
    begin
      if M.res < FreqModes[i].res then FreqModes[i] := M;
      Exit;
    end;
  end;
  if NFreqModes >= Length(FreqModes) then SetLength(FreqModes, 2 * NFreqModes + 64);
  FreqModes[NFreqModes] := M;
  Inc(NFreqModes);
end;

procedure ShiftModes(Sys : TDescriptorSystem; Sigma, W0 : Double; m : Integer; fmax : Double);
// The modes of Sys, E x' = A x, nearest the shift s = Sigma (real, W0 = 0) or
// s = i W0 (Sigma = 0), by shift-invert Arnoldi on OP = (s E - A)^-1 E with
// newVMsparse's PARDISO factorisation, as EigVM and KrylovFile do. OP's Ritz
// values nu give lambda = s - 1/nu. The small eigenproblem is newVM's
// EigDecompose: on the real m x m Hessenberg matrix for a real shift, and for
// a complex one on the real 2m x 2m form [[Hr, -Hi], [Hi, Hr]], whose
// eigenvectors (a; b) with b = -i a are H's (the others are conj(H)'s).
// Converged modes (residual below 1e-6) up to fmax go to FreqModes. Those
// that leave the abdomen's surfaces still are kept too (the rib cage's own
// mode, when the pleural pressure is clamped), with no volumes per mm.
var
  Cplx : Boolean;
  LU : TPardisoFactor;
  N, j, i, k, pass, q, nm, eb, nsel, c : Integer;
  Vr, Vi : array of TDoubleArray;
  wr, wi : TDoubleArray;
  Hr, Hi, Hbig, Vmr, Vmi, Yr, Yi, Xr, Xi, xc, yc, Axr, Axi, Exr, Exi : TVMobj;
  Ev, Evec : TVMobjZ;
  Sel : TIntegerArray;
  nu, za, zb : TComplex16;
  cr, ci, nrm, d, lr, li, rr, ra, smax, a2, aw, er, ei, ri, na, nb : Double;
  vwr, vwi, vdr, vdi, vrib, sab : Double;
  ww, wd : TDoubleArray;
  Md : TFreqMode;
  procedure ApplyOp(const xr_, xi_ : TDoubleArray; var yr_, yi_ : TDoubleArray);
  var
    T, Ex, Ey, B, Xs : TVMobj;
    p : Integer;
  begin
    SetLength(yr_, N); SetLength(yi_, N);
    T := TVMobj.Create(N, 1);
    Move(xr_[0], T.DataPtr[0], N * SizeOf(Double));
    Ex := Sys.MulE(T);
    if not Cplx then
    begin
      Xs := LU.Solve(Ex);
      Move(Xs.DataPtr[0], yr_[0], N * SizeOf(Double));
      for p := 0 to N - 1 do yi_[p] := 0;
      Exit;
    end;
    T := TVMobj.Create(N, 1);
    Move(xi_[0], T.DataPtr[0], N * SizeOf(Double));
    Ey := Sys.MulE(T);
    B := TVMobj.Create(2 * N, 1);
    Move(Ex.DataPtr[0], B.DataPtr[0], N * SizeOf(Double));
    Move(Ey.DataPtr[0], B.DataPtr[N], N * SizeOf(Double));
    Xs := LU.Solve(B);
    Move(Xs.DataPtr[0], yr_[0], N * SizeOf(Double));
    Move(Xs.DataPtr[N], yi_[0], N * SizeOf(Double));
  end;
  function Norm2(const ar_, ai_ : TDoubleArray) : Double;
  var p : Integer;
  begin
    Result := 0;
    for p := 0 to N - 1 do Result := Result + Sqr(ar_[p]) + Sqr(ai_[p]);
    Result := Sqrt(Result);
  end;
  function Col(const M : TVMobj; kc : Integer) : TVMobj;
  var r : Integer;
  begin
    Result := TVMobj.Create(M.Rows, 1);
    for r := 0 to M.Rows - 1 do Result.DataPtr[r] := M.DataPtr[r * M.Cols + kc];
  end;
begin
  N := Sys.N;
  Cplx := W0 <> 0;
  if Cplx then
  begin
    WriteLn(Format('Modes about %.2f Hz (%.0f /min), %d vectors', [W0 / (2 * Pi), 60 * W0 / (2 * Pi), m]));
    LU := Sys.FactorFrequency(W0);
  end
  else
  begin
    WriteLn(Format('Modes about the decay rate %.1f /s, %d vectors', [-Sigma, m]));
    LU := Sys.FactorShift(Sigma);
  end;
  Hr := TVMobj.Create(m, m);
  Hi := TVMobj.Create(m, m);
  SetLength(Vr, m + 1); SetLength(Vi, m + 1);
  try
    RandSeed := 777;
    SetLength(wr, N); SetLength(wi, N);
    for k := 0 to N - 1 do
    begin
      wr[k] := Random - 0.5;
      if Cplx then wi[k] := Random - 0.5 else wi[k] := 0;
    end;
    ApplyOp(wr, wi, Vr[0], Vi[0]);     // removes the algebraic (infinite) part
    nrm := Norm2(Vr[0], Vi[0]);
    for k := 0 to N - 1 do begin Vr[0][k] := Vr[0][k] / nrm; Vi[0][k] := Vi[0][k] / nrm; end;
    for j := 0 to m - 1 do
    begin
      ApplyOp(Vr[j], Vi[j], wr, wi);
      for pass := 1 to 2 do
        for i := 0 to j do
        begin
          cr := 0; ci := 0;             // c = V_i^H w
          for k := 0 to N - 1 do
          begin
            cr := cr + Vr[i][k] * wr[k] + Vi[i][k] * wi[k];
            ci := ci + Vr[i][k] * wi[k] - Vi[i][k] * wr[k];
          end;
          for k := 0 to N - 1 do
          begin
            wr[k] := wr[k] - (cr * Vr[i][k] - ci * Vi[i][k]);
            wi[k] := wi[k] - (cr * Vi[i][k] + ci * Vr[i][k]);
          end;
          Hr[i, j] := Hr[i, j] + cr; Hi[i, j] := Hi[i, j] + ci;
        end;
      nrm := Norm2(wr, wi);
      if j + 1 < m then Hr[j + 1, j] := nrm;
      SetLength(Vr[j + 1], N); SetLength(Vi[j + 1], N);
      for k := 0 to N - 1 do begin Vr[j + 1][k] := wr[k] / nrm; Vi[j + 1][k] := wi[k] / nrm; end;
      Write(#13'  vector ', j + 1, ' of ', m);
    end;
    WriteLn;
  finally
    LU.Free;
  end;

  // the small eigenproblem, and which of its vectors are H's
  SetLength(Sel, 2 * m);
  nsel := 0;
  if Cplx then
  begin
    Hbig := TVMobj.Create(2 * m, 2 * m);
    for i := 0 to m - 1 do
      for j := 0 to m - 1 do
      begin
        Hbig[i, j] := Hr[i, j];         Hbig[i, m + j] := -Hi[i, j];
        Hbig[m + i, j] := Hi[i, j];     Hbig[m + i, m + j] := Hr[i, j];
      end;
    EigDecompose(Hbig, Ev, Evec);
    for k := 0 to 2 * m - 1 do
    begin
      na := 0; nb := 0;
      for i := 0 to m - 1 do
      begin
        za := Evec[i, k]; zb := Evec[m + i, k];
        na := na + Sqr(za.re) + Sqr(za.im);
        nb := nb + Sqr(zb.re - za.im) + Sqr(zb.im + za.re);   // |b + i a|^2
      end;
      if nb <= 1e-12 * na then begin Sel[nsel] := k; Inc(nsel); end;
    end;
  end
  else
  begin
    EigDecompose(Hr, Ev, Evec);
    for k := 0 to m - 1 do Sel[k] := k;
    nsel := m;
  end;
  if nsel = 0 then Exit;
  Yr := TVMobj.Create(m, nsel);
  Yi := TVMobj.Create(m, nsel);
  for c := 0 to nsel - 1 do
    for i := 0 to m - 1 do
    begin
      za := Evec[i, Sel[c]];
      Yr[i, c] := za.re; Yi[i, c] := za.im;
    end;
  // Ritz vectors x = V y
  Vmr := TVMobj.Create(N, m);
  for k := 0 to N - 1 do
    for j := 0 to m - 1 do Vmr.DataPtr[k * m + j] := Vr[j][k];
  Xr := MatMult(Vmr, Yr);
  Xi := MatMult(Vmr, Yi);
  if Cplx then
  begin
    Vmi := TVMobj.Create(N, m);
    for k := 0 to N - 1 do
      for j := 0 to m - 1 do Vmi.DataPtr[k * m + j] := Vi[j][k];
    Xr := Xr - MatMult(Vmi, Yi);
    Xi := Xi + MatMult(Vmi, Yr);
  end;

  ww := F.SurfaceWeights(SurfWall);
  wd := F.SurfaceWeights(SurfDiaphragm);
  eb := F.EtaBase;
  nm := F.NbMovingDofs;
  for c := 0 to nsel - 1 do
  begin
    nu := Ev[Sel[c], 0];
    d := Sqr(nu.re) + Sqr(nu.im);
    if d = 0 then Continue;
    lr := Sigma - nu.re / d;          // lambda = s - 1/nu
    li := W0 + nu.im / d;
    if (li < -1e-9) or (Sqrt(lr * lr + li * li) / (2 * Pi) > fmax) then Continue;
    xc := Col(Xr, c); yc := Col(Xi, c);
    Axr := Sys.MulA(xc); Axi := Sys.MulA(yc);
    Exr := Sys.MulE(xc); Exi := Sys.MulE(yc);
    rr := 0; ra := 0;
    for q := 0 to N - 1 do
    begin
      er := Axr.DataPtr[q] - (lr * Exr.DataPtr[q] - li * Exi.DataPtr[q]);
      ei := Axi.DataPtr[q] - (lr * Exi.DataPtr[q] + li * Exr.DataPtr[q]);
      rr := rr + er * er + ei * ei;
      ra := ra + Sqr(Axr.DataPtr[q]) + Sqr(Axi.DataPtr[q]);
    end;
    if (ra = 0) or (Sqrt(rr / ra) > 1e-6) then Continue;
    smax := 0; a2 := 0; aw := 0;
    vwr := 0; vwi := 0; vdr := 0; vdi := 0;
    for q := 0 to nm - 1 do
    begin
      er := xc.DataPtr[eb + q]; ei := yc.DataPtr[eb + q];
      ri := er * er + ei * ei;
      smax := Max(smax, Sqrt(ri));
      a2 := a2 + ri;
      if ww[q] <> 0 then aw := aw + ri;
      vwr := vwr + ww[q] * er; vwi := vwi + ww[q] * ei;
      vdr := vdr + wd[q] * er; vdi := vdi + wd[q] * ei;
    end;
    // what moves, on scales of a litre at the rib cage and a mm at the
    // abdomen's surfaces: a decoupled part's share of a vector is rounding
    vrib := Sqrt(Sqr(xc.DataPtr[Th.iVrc]) + Sqr(yc.DataPtr[Th.iVrc]));
    sab := smax;
    if (vrib = 0) and (sab = 0) then Continue;
    if vrib / 1e-3 > 1e4 * sab / 1e-3 then Md.part := 0
    else if sab / 1e-3 > 1e4 * vrib / 1e-3 then Md.part := 1
    else Md.part := 2;
    if smax = 0 then smax := 1;
    smax := smax * 1e3;               // per mm of peak surface displacement
    Md.lr := lr; Md.li := li;
    Md.fn := Sqrt(lr * lr + li * li) / (2 * Pi);
    Md.fd := Max(li, 0) / (2 * Pi);
    Md.zeta := -lr / Sqrt(lr * lr + li * li);
    Md.res := Sqrt(rr / ra);
    Md.Vw := 1e6 * Sqrt(vwr * vwr + vwi * vwi) / smax;
    Md.Vd := 1e6 * Sqrt(vdr * vdr + vdi * vdi) / smax;
    Md.Vrc := 1e6 * vrib / smax;
    if a2 > 0 then Md.share := 100 * aw / a2 else Md.share := 0;
    if Md.part = 0 then begin Md.Vw := 0; Md.Vd := 0; Md.share := 0; end;   // rounding over rounding
    AddFreqMode(Md);
  end;
end;

procedure FreqFile(const Fn : String; RateMax : Double; m : Integer);
// The frequency analysis HFJVView's second tab shows, up to RateMax /min:
//
//  1. each compartment's impedance to the pleural pressure that drives it,
//     every 10 /min, from one sparse solve a frequency (a unit pressure
//     source in the lower airway): the thorax's rib cage Z = p_pl / Q_rc,
//     the abdomen (diaphragm, contents and anterior wall) Z = p_pl / Q_di,
//     the two in parallel (the chest wall), and the respiratory system
//     below the jet, Zrs;
//  2. where each one's reactance crosses zero going up: its resonant
//     frequency as forced oscillation defines it. That says nothing of
//     damping where several modes overlap, as they do in the abdomen;
//  3. the thorax's and the abdomen's own modes, with the pleural pressure
//     that joins them held at zero (Sys.Clamped): the rib cage's is one
//     resonator, the abdomen's are those of the diaphragm, the contents and
//     the wall. Their f_n, f_d and damping ratio are the eigenvalues';
//  4. the coupled system's modes with f_n up to RateMax (ShiftModes, from a
//     real shift and shifts up the imaginary axis), labelled by what moves.
const
  Names : array[0..3] of String = ('thorax', 'abdomen', 'chestwall', 'respiratory');
  OwnMinVd = 5;      // mL per mm: below this an abdominal mode is a wall wave
  Titles : array[0..3] of String = ('Thorax (rib cage)', 'Abdomen (diaphragm, contents, wall)',
    'Chest wall (the two in parallel)', 'Respiratory system below the jet');
var
  n, i, k, j, nres, nshow : Integer;
  w, w1, w2, x1, x2, Ih, Eh, fmax : Double;
  B, Zr, Xr, Xi : TVMobj;
  Rate : TDoubleArray;
  R, X : array[0..3] of TDoubleArray;
  qr, qi, pr, pim, ar, ai : Double;
  ResK : TIntegerArray;
  ResF : TDoubleArray;
  Tmp : TFreqMode;
  Cl : TDescriptorSystem;
  Own : array of TFreqMode;
  NOwn, nownshow : Integer;
  OwnShow : array of Boolean;
  Lab : String;
  Show : array of Boolean;
  Fo : TextFile;
  procedure CDiv(nr, ni, dr, di : Double; out cr, ci : Double);
  var dd : Double;
  begin
    dd := dr * dr + di * di;
    cr := (nr * dr + ni * di) / dd;
    ci := (ni * dr - nr * di) / dd;
  end;
begin
  n := Round(RateMax / 10);
  fmax := RateMax / 60;
  SetLength(Rate, n);
  for k := 0 to 3 do begin SetLength(R[k], n); SetLength(X[k], n); end;
  WriteLn(Format('Compartment impedances, 10 to %.0f /min:', [RateMax]));
  for i := 0 to n - 1 do
  begin
    Rate[i] := 10 * (i + 1);
    w := 2 * Pi * Rate[i] / 60;
    B := TVMobj.Create(Sys.N, 1);
    Zr := TVMobj.Create(Sys.N, 1);
    B.DataPtr[Th.iQaw] := 1;
    Sys.SolveFrequency(w, B, Zr, Xr, Xi);
    pr := Xr.DataPtr[Th.iPpl]; pim := Xi.DataPtr[Th.iPpl];
    qr := Xr.DataPtr[Th.iQrc]; qi := Xi.DataPtr[Th.iQrc];
    CDiv(pr, pim, qr, qi, R[0][i], X[0][i]);
    ar := Th.Qdi(Xr); ai := Th.Qdi(Xi);
    CDiv(pr, pim, ar, ai, R[1][i], X[1][i]);
    CDiv(pr, pim, qr + ar, qi + ai, R[2][i], X[2][i]);
    CDiv(1, 0, Xr.DataPtr[Th.iQaw], Xi.DataPtr[Th.iQaw], R[3][i], X[3][i]);
    R[3][i] := R[3][i] - Th.P.Rua * RUnit;
    X[3][i] := X[3][i] - w * Th.IuaSI;
    for k := 0 to 3 do begin R[k][i] := R[k][i] / RUnit; X[k][i] := X[k][i] / RUnit; end;
    Write(#13'  frequency ', i + 1, ' of ', n);
  end;
  WriteLn;

  // upward zero crossings of the reactance; between the two points either
  // side X = w I - E / w, which is zero at w = sqrt(E / I)
  nres := 0;
  SetLength(ResK, 64); SetLength(ResF, 64);
  for k := 0 to 3 do
    for i := 1 to n - 1 do
      if (X[k][i - 1] < 0) and (X[k][i] >= 0) and (nres < 64) then
      begin
        w1 := 2 * Pi * Rate[i - 1] / 60; w2 := 2 * Pi * Rate[i] / 60;
        x1 := X[k][i - 1]; x2 := X[k][i];
        Ih := (x2 * w2 - x1 * w1) / (w2 * w2 - w1 * w1);
        Eh := w1 * w1 * Ih - x1 * w1;
        if (Ih <= 0) or (Eh <= 0) then Continue;
        ResK[nres] := k; ResF[nres] := Sqrt(Eh / Ih) / (2 * Pi);
        Inc(nres);
      end;
  WriteLn('Reactance zero going up:');
  for k := 0 to 3 do
  begin
    j := 0;
    for i := 0 to nres - 1 do
      if ResK[i] = k then
      begin
        WriteLn(Format('  %-38s %6.0f /min %6.2f Hz', [Titles[k], 60 * ResF[i], ResF[i]]));
        Inc(j);
      end;
    if j = 0 then WriteLn(Format('  %-38s none up to %.0f /min', [Titles[k], RateMax]));
  end;
  WriteLn;

  // the thorax's and the abdomen's own modes: the pleural pressure clamped
  WriteLn('The compartments apart (pleural pressure held):');
  NFreqModes := 0;
  Cl := Sys.Clamped(Th.iPpl);
  try
    ShiftModes(Cl, -2 * Pi * fmax / 3, 0, m, fmax);
    for i := 1 to 4 do
      ShiftModes(Cl, 0, 2 * Pi * fmax * i / 4, m, fmax);
  finally
    Cl.Free;
  end;
  for i := 1 to NFreqModes - 1 do
  begin
    Tmp := FreqModes[i]; j := i - 1;
    while (j >= 0) and (FreqModes[j].fn > Tmp.fn) do begin FreqModes[j + 1] := FreqModes[j]; Dec(j); end;
    FreqModes[j + 1] := Tmp;
  end;
  NOwn := NFreqModes;
  Own := Copy(FreqModes, 0, NOwn);
  // shown: the rib cage's mode, and the abdomen's that oscillate and move
  // the diaphragm (the rest are wall waves and the contents' relaxations)
  SetLength(OwnShow, NOwn);
  nownshow := 0;
  WriteLn('  compartment                           f_n /min  f_n Hz  f_d Hz    zeta      Q  dia mL/mm   resid');
  for i := 0 to NOwn - 1 do
  begin
    OwnShow[i] := (Own[i].zeta < 0.9995) and ((Own[i].part = 0) or ((Own[i].part = 1) and (Own[i].Vd >= OwnMinVd)));
    if Flag('allmodes') or OwnShow[i] then
      with Own[i] do
        WriteLn(Format('  %-36s %9.0f %7.3f %7.3f %7.4f %6.2f %8.1f      %8.1e',
          [Titles[Min(part, 2)], 60 * fn, fn, fd, zeta, 1 / (2 * Max(zeta, 1e-9)), Vd, res]));
    if OwnShow[i] then Inc(nownshow);
  end;
  for k := 0 to 1 do
  begin
    j := 0;
    for i := 0 to NOwn - 1 do if OwnShow[i] and (Own[i].part = k) then Inc(j);
    if j = 0 then WriteLn(Format('  %-36s no oscillating mode up to %.0f /min', [Titles[k], RateMax]));
  end;
  WriteLn;

  // modes: the decaying axis, then up the imaginary axis in quarters of the range
  NFreqModes := 0;
  ShiftModes(Sys, -2 * Pi * fmax / 3, 0, m, fmax);
  for i := 1 to 4 do
    ShiftModes(Sys, 0, 2 * Pi * fmax * i / 4, m, fmax);
  for i := 1 to NFreqModes - 1 do      // sort by f_n
  begin
    Tmp := FreqModes[i]; j := i - 1;
    while (j >= 0) and (FreqModes[j].fn > Tmp.fn) do begin FreqModes[j + 1] := FreqModes[j]; Dec(j); end;
    FreqModes[j + 1] := Tmp;
  end;
  // shown: every oscillating mode, and the overdamped ones that sweep volume
  // (the rest are the viscoelastic contents' relaxations, node by node)
  SetLength(Show, NFreqModes);
  nshow := 0;
  for i := 0 to NFreqModes - 1 do
  begin
    Show[i] := (FreqModes[i].zeta < 0.9995) or (Max(FreqModes[i].Vw, FreqModes[i].Vd) >= 5);
    if Show[i] then Inc(nshow);
  end;
  WriteLn(Format('Modes up to %.0f /min (%d converged, %d shown):', [RateMax, NFreqModes, nshow]));
  WriteLn('  where          f_n /min  f_n Hz  f_d Hz    zeta      Q   wall  dia  ribs mL/mm   resid');

  AssignFile(Fo, Fn);
  ReWrite(Fo);
  WriteLn(Fo, Format('freq ratemax %.0f box %d height %.2f weight %.1f abfat %.1f alpha %.2f unknowns %d',
    [RateMax, Ord(UseBox), Opt('height', 1.75), Opt('weight', 70), 100 * AbFat, Alpha, Sys.N]));
  WriteLn(Fo, 'sweep ', n);
  for i := 0 to n - 1 do
    WriteLn(Fo, Format('%.0f %.5f %.5f %.5f %.5f %.5f %.5f %.5f %.5f', [Rate[i], R[0][i], X[0][i],
      R[1][i], X[1][i], R[2][i], X[2][i], R[3][i], X[3][i]]));
  WriteLn(Fo, 'resonances ', nres + nownshow);
  for i := 0 to nres - 1 do
    WriteLn(Fo, Format('%s crossing %.4f', [Names[ResK[i]], ResF[i]]));
  for i := 0 to NOwn - 1 do
    if OwnShow[i] then
      with Own[i] do
        WriteLn(Fo, Format('%s mode %.5f %.5f %.5f %.3f', [Names[part], fn, fd, zeta, Vd]));
  WriteLn(Fo, 'modes ', nshow);
  for i := 0 to NFreqModes - 1 do
    if Show[i] then
      with FreqModes[i] do
      begin
        // what moves: volume between the abdomen and the chest (the contents
        // are incompressible, so the diaphragm's volume is the wall's, and
        // the rib cage takes up what the lung doesn't), or the wall alone
        if Max(Vw, Vd) < 1 then Lab := 'wall-wave' else Lab := 'volume';
        WriteLn(Fo, Format('%s %.5f %.5f %.5f %.3e %.3f %.3f %.3f %.1f', [Lab, fn, fd, zeta, res, Vw, Vd, Vrc, share]));
        WriteLn(Format('  %-12s %9.0f %7.3f %7.3f %7.4f %6.2f %6.1f %5.1f %5.1f      %8.1e',
          [Lab, 60 * fn, fn, fd, zeta, 1 / (2 * Max(zeta, 1e-9)), Vw, Vd, Vrc, res]));
      end;
  CloseFile(Fo);
  WriteLn('Wrote ', Fn);
end;

procedure TissueLine(const What : String; K : TTissueKind; Eta : Double);
var
  R0, E0, R1, E1 : Double;
begin
  Th.TissueRE(K, P0.FRef, R0, E0);
  Th.TissueRE(K, P0.Freq, R1, E1);
  if Eta > 0 then
    WriteLn(Format('%s: constant phase, eta %.2f: R %.3f, E %.1f at %.2f Hz; R %.3f, E %.1f at %.0f /min',
      [What, Eta, R0, E0, P0.FRef, R1, E1, 60 * P0.Freq]))
  else
    WriteLn(Format('%s: constant R %.2f cmH2O/(L/s), E %.1f cmH2O/L', [What, R1, E1]));
end;

procedure StepCheck;
var
  C : TCycle;
  S : TCycleSummary;
begin
  C := CycleByStepping(Sys, Th, 400, 400, 1e-5);
  S := Summarise(C, Th);
  WriteLn(Format('Time-stepped at %.0f /min: %d cycles to settle; VT %.1f mL, PA mean %.2f cmH2O',
    [60 * P0.Freq, C.Cycles, 1000 * S.VT, S.PAmean]));
end;

var
  t0 : TDateTime;
begin
  InitializeCBLAS;
  FormatSettings.DecimalSeparator := '.';
  Lumped := Flag('lumped');
  CWall := Opt('cwall', 0);
  CDia := Opt('cdia', 0);
  EAb := Opt('eab', DefaultThoraxParams.Edi);
  VEEta := Opt('veeta', 0.15);
  WallX := Opt('wallx', 1);
  DiaX := Opt('diax', 1);
  TWall := Opt('twall', 100);
  TDia := Opt('tdia', 50);
  GasML := Opt('gas', 150);
  AbFat := Opt('abfat', 20) / 100;
  Assert((AbFat >= 0) and (AbFat < 1), '--abfat must be 0 .. 99 %');
  Alpha := Opt('alpha', DragForFat(AbFat));
  Tilt := Opt('tilt', 0);
  P0 := DefaultThoraxParams;
  P0.DrivingP := Opt('dp', P0.DrivingP);
  P0.Rua := Opt('rua', P0.Rua);
  P0.Kua := Opt('kua', P0.Kua);
  P0.GlottisArea := Opt('glottis', P0.GlottisArea);
  P0.EtaL := Opt('etal', P0.EtaL);
  P0.EtaCW := Opt('etacw', P0.EtaCW);
  P0.Freq := Opt('rate', 200) / 60;
  P0.Ti := 1 / (1 + Opt('ie', 1));
  P0.VD := Opt('vd', 1000 * DeadSpaceBelowJet(Opt('height', 1.75))) / 1000;
  WriteLn(Format('Dead space below the jet: %.0f mL%s', [1000 * P0.VD,
    IfThen(StrOpt('vd') = '', Format(' (Hart 1963 at %.2f m, less 72 mL extrathoracic)', [Opt('height', 1.75)]), ' (--vd)')]));
  P0.VCO2 := Opt('vco2', P0.VCO2);
  P0.FAlv := Opt('falv', P0.FAlv);
  P0.Cannula := TJetCath(Round(Opt('cannula', Ord(P0.Cannula))));
  if Flag('calculated') then P0.JetSource := jsCalculated;
  if Flag('nopump') then P0.JetPump := False;

  // the chest follows the torso's BMI (nothing changes at 70 kg, 1.75 m)
  if not (Flag('nochest') or Flag('box') or Lumped) then
  begin
    BMI := Opt('weight', 70) / Sqr(Opt('height', 1.75));
    P0.EL := Opt('el', P0.EL * BMIPower(LungERatio, BMI));
    P0.VFRC := Opt('frc', P0.VFRC * BMIPower(FRCRatio, BMI));
    P0.Raw := Opt('raw', P0.Raw * BMIPower(RawObese / P0.Raw, BMI));
    P0.Erc := Opt('erc', P0.Erc * BMIPower(ChestWallRatio, BMI));
    // fat over the ribs adds mass but not area: the same ratio as the abdominal wall's
    P0.Irc := Opt('irc', P0.Irc * WallMassOf(AbFat) / WallMassOf(FatRef));
    EAb := Opt('eab', AbdomenLoad(DefaultThoraxParams.Edi, BMI));
    WriteLn(Format('Chest at BMI %.1f: lung E %.1f cmH2O/L, FRC %.2f L, Raw %.2f cmH2O/(L/s), rib cage E %.1f cmH2O/L, I %.4f cmH2O s2/L',
      [BMI, P0.EL, P0.VFRC, P0.Raw, P0.Erc, P0.Irc]));
  end;

  UseBox := Flag('box');
  NHarm := Round(Opt('harm', 30));
  Box := TAbdomenBox.Create;
  Box.L := 0.30; Box.W := 0.26; Box.H := 0.14; Box.DiaphragmEnd := True;
  Torso := nil;
  if not (UseBox or Lumped) then
  begin
    Torso := TTorsoAbdomen.Create(Opt('height', 1.75), Opt('weight', 70));
    Torso.MeshSize := Opt('size', 12) / 1000;
  end;
  t0 := Now;
  BuildModel(P0);
  if (Tilt <> 0) and not (UseBox or Lumped) then
  begin
    TiltDV := TiltFRC;
    WriteLn(Format('Head up %.0f degrees: the abdomen''s weight off the diaphragm raises FRC by %.0f mL (static, at 0.25 Hz)',
      [Tilt, 1000 * TiltDV]));
    if Flag('tiltlung') then
    begin
      TiltLung(P0, TiltDV);
      WriteLn(Format('  the lung follows: FRC %.2f L, lung E %.1f cmH2O/L, Raw %.2f cmH2O/(L/s)', [P0.VFRC, P0.EL, P0.Raw]));
      BuildModel(P0);
    end;
  end;
  WriteLn(Format('Jet: %s cannula at %.2f bar: %.1f l/min while open (Crane %.1f), momentum %.1f cmH2O (formula %.1f)',
    [Th.Cath.Name, P0.DrivingP, 60000 * Th.QOn, 60000 * Th.QOnCalc, Th.DpOn / cmH2O, Th.DpOnCalc / cmH2O]));
  WriteLn('     ', Th.JetNote);
  if Th.RJet > 0 then
    WriteLn(Format('     jet pump: %.1f cmH2O at no entrainment, 0 at %.1f l/min (bench, open air): falloff %.1f cmH2O/(L/s)',
      [Th.DpOn / cmH2O, 60000 * Th.QFree, Th.RJet / RUnit]))
  else
    WriteLn('     jet pump: constant pressure rise (stall)');
  if P0.Kua > 0 then
    WriteLn(Format('Upper airway (above and below the glottis): %.2f cmH2O/(L/s) + %.2f cmH2O/(L/s)^2 |Q| (turbulent), I %.3f',
      [P0.Rua, P0.Kua, P0.Iua]))
  else
    WriteLn(Format('Upper airway: %.2f cmH2O/(L/s), linear, I %.3f', [P0.Rua, P0.Iua]));
  if P0.GlottisArea > 0 then
    WriteLn(Format('Glottis: %.2f cm2, %.2f cmH2O/(L/s)^2 |Q| (k %.2f), I %.4f cmH2O s2/L',
      [P0.GlottisArea, Th.GlottisKSI * Sqr(Litre) / cmH2O, P0.GlottisK, Th.GlottisISI / IUnit]))
  else
    WriteLn('Glottis: none');
  TissueLine('Lung tissue', tkLung, P0.EtaL);
  TissueLine('Rib cage', tkRibCage, P0.EtaCW);
  if Lumped then TissueLine('Diaphragm + abdomen', tkDiaphragm, P0.EtaCW)
  else
  begin
    WriteLn(Format('Abdominal fat %.0f %%: wall %.0f mm muscle + %.1f mm fat, %.1f kg/m2; contents %.0f kg/m3',
      [100 * AbFat, 1000 * WallMuscle, 1000 * WallFat, WallMass, ContentsRho]));
    if KFound > 0 then
      WriteLn(Format('Viscoelastic contents: %.1f cmH2O/L at %.2f Hz, eta %.2f: foundation %.0f Pa/m under wall (%.0f cm2) '
        + 'and diaphragm (%.0f cm2), %d nodes x %d relaxations',
        [EAb * ((1 - AbFat) + FatSoftness * AbFat) / ((1 - FatRef) + FatSoftness * FatRef), F.VEFRef, VEEta, KFound,
         1e4 * AreaWall, 1e4 * AreaDia, F.VENodes, Length(F.VEBank.R)]))
    else
      WriteLn('Viscoelastic contents: none');
    if (KFound > 0) and ((WallX <> 1) or (DiaX <> 1)) then
      WriteLn(Format('  foundation x %.2f under the wall (%.0f Pa/m, %.1f cmH2O/L of the contents'' elastance), '
        + 'x %.2f under the diaphragm (%.0f Pa/m, %.1f cmH2O/L): %.1f cmH2O/L together',
        [WallX, WallX * KFound, WallX * KFound / AreaWall / EUnit, DiaX, DiaX * KFound,
         DiaX * KFound / AreaDia / EUnit, KFound * (WallX / AreaWall + DiaX / AreaDia) / EUnit]));
    if (TWall <> 100) or (TDia <> 50) then
      WriteLn(Format('Membrane tension: wall %.0f N/m (default 100), diaphragm %.0f N/m (default 50)', [TWall, TDia]));
    WriteLn(Format('Bowel gas: %.0f mL, compliance %.2e L/cmH2O; extra wall damping %.0f / %.0f Pa s/m',
      [GasML, F.GasCompliance * cmH2O / Litre, CWall, CDia]));
  end;
  if not IsNan(Th.BenchEntrained) then
    WriteLn(Format('     bench total (jet + entrained) flow, open circuit: %.0f l/min', [60000 * Th.BenchEntrained]));
  if Lumped then
    WriteLn('Abdomen: lumped with the diaphragm')
  else if UseBox then
    WriteLn(Format('Abdomen: fluid box %.0f x %.0f x %.0f mm (%.1f L), %d nodes, drag %.1f /s; %d unknowns',
      [1000 * Box.L, 1000 * Box.W, 1000 * Box.H, 1000 * F.TotalVolume, F.NbNodes, Alpha, Sys.N]))
  else
    WriteLn(Format('Abdomen: gmsh torso, %.2f m %.0f kg, cavity %.1f L, pelvic floor to diaphragm apex %.0f mm, '
      + '%d nodes (mesh %.0f mm), drag %.1f /s; %d unknowns',
      [Torso.Body.Height, Torso.Body.Weight, 1000 * F.TotalVolume, 1000 * (Torso.ZTop - Torso.ZFloor),
       F.NbNodes, 1000 * Torso.MeshSize, Alpha, Sys.N]));
  WriteLn;
  if StrOpt('vfile') <> '' then
  begin
    VentFile(StrOpt('vfile'));
    Th.Free; Sys.Free; F.Free; Box.Free; Torso.Free;
    Exit;
  end;
  if StrOpt('zfile') <> '' then
  begin
    ImpedanceFile(StrOpt('zfile'));
    Th.Free; Sys.Free; F.Free; Box.Free; Torso.Free;
    Exit;
  end;
  if (not Lumped) and (StrOpt('eigdump') <> '') then
  begin
    EigDump(StrOpt('eigdump'));
    if Opt('eig', 0) > 0 then
      KrylovFile(Format('%s_kry%.2f.bin', [StrOpt('eigdump'), Opt('eig', 0)]),
        Opt('eig', 0), Round(Opt('krylov', 80)));
    Th.Free; Sys.Free; F.Free; Box.Free; Torso.Free;
    Exit;
  end;
  if (not Lumped) and (Opt('eigvm', 0) > 0) then
  begin
    EigVM(Opt('eigvm', 0), Round(Opt('krylov', 80)));
    Th.Free; Sys.Free; F.Free; Box.Free; Torso.Free;
    Exit;
  end;
  if (not Lumped) and (StrOpt('freq') <> '') then
  begin
    FreqFile(StrOpt('freq'), Opt('fmax', 600), Round(Opt('krylov', 80)));
    WriteLn(Format('(%.1f s)', [(Now - t0) * 86400]));
    Th.Free; Sys.Free; F.Free; Box.Free; Torso.Free;
    Exit;
  end;
  if (not Lumped) and (StrOpt('anim') <> '') then
  begin
    AnimFile(StrOpt('anim'));
    Th.Free; Sys.Free; F.Free; Box.Free; Torso.Free;
    Exit;
  end;
  Impedance;
  Sweep;
  if not Lumped then WallWaves;
  if Flag('steps') then StepCheck;
  WriteLn(Format('(%.1f s)', [(Now - t0) * 86400]));
  Th.Free; Sys.Free; F.Free; Box.Free; Torso.Free;
end.
