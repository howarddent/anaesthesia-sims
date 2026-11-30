unit uFreqData;

{ The frequency analysis of the thorax and the abdomen, as
  `hfjvrun --freq=<file>` writes it, read back for HFJVView's second tab.

  The file holds:
    a header line   freq ratemax <per min> box <0|1> height <m> weight <kg>
                    abfat <%> alpha <1/s> unknowns <n>
    sweep <n>       then per rate: rate (/min) and R, X of the thorax's rib
                    cage, the abdomen, the chest wall (the two in parallel)
                    and the respiratory system below the jet, cmH2O/(L/s)
    resonances <n>  then per row a compartment and either
                      crossing <f0 Hz>: an upward zero of its reactance, or
                      mode <f_n> <f_d> (Hz) <zeta> <mL/mm at the diaphragm>:
                      a mode of the compartment on its own, the pleural
                      pressure held (the thorax's rib cage and the abdomen)
    modes <n>       then label, f_n, f_d (Hz), zeta, residual, the volume
                    swept at the wall, the diaphragm and the rib cage (mL per
                    mm of peak surface displacement) and the wall's share of
                    the surfaces' displacement (%), per mode of the coupled
                    system, by f_n }

{$mode delphi}{$H+}

interface

uses
  Classes, SysUtils;

const
  FreqParts = 4;
  FreqPartKeys : array[0..FreqParts - 1] of String = ('thorax', 'abdomen', 'chestwall', 'respiratory');
  FreqPartNames : array[0..FreqParts - 1] of String =
    ('Thorax (rib cage)', 'Abdomen', 'Chest wall (both)', 'Respiratory system');

type

  { A file from before the resonances carried the compartments' modes. }
  EFreqOldFormat = class(Exception);

  TFreqResonance = record
    Part : Integer;              // index into FreqPartKeys
    IsMode : Boolean;            // the compartment's own mode; else a reactance zero
    F0 : Double;                 // Hz: the crossing, or the mode's f_n
    FDamp, Zeta, Vol : Double;   // a mode's f_d (Hz), damping ratio and mL/mm at the diaphragm
  end;

  TFreqModeRow = record
    Kind : String;               // 'volume' or 'wall-wave'
    FNat, FDamp, Zeta, Res, Vw, Vd, Vrc, Share : Double;   // Hz, Hz, -, -, mL/mm x 3, %
  end;

  TFreqData = class
  public
    FileName : String;
    RateMax, Height, Weight, AbFat, Alpha : Double;
    IsBox : Boolean;
    Unknowns : Integer;
    Rate : array of Double;                          // /min
    R, X : array[0..FreqParts - 1] of array of Double;   // cmH2O/(L/s)
    Resonances : array of TFreqResonance;
    Modes : array of TFreqModeRow;
    procedure LoadFromFile(const Fn : String);
    function Loaded : Boolean;
  end;

implementation

function TFreqData.Loaded : Boolean;
begin
  Result := Length(Rate) > 0;
end;

procedure TFreqData.LoadFromFile(const Fn : String);
var
  L, W : TStringList;
  Line, i, k, n : Integer;
  FS : TFormatSettings;

  procedure Next;
  begin
    if Line >= L.Count then
      raise Exception.Create(Fn + ': the file ends early');
    W.Clear;
    ExtractStrings([' ', #9], [], PChar(L[Line]), W);
    Inc(Line);
  end;

  function Count(const Key : String) : Integer;
  begin
    Next;
    if (W.Count < 2) or (W[0] <> Key) then
      raise Exception.CreateFmt('%s: expected "%s <count>" at line %d', [Fn, Key, Line]);
    Result := StrToInt(W[1]);
  end;

  function Num(Index : Integer) : Double;
  begin
    if Index >= W.Count then
      raise Exception.CreateFmt('%s: line %d is short', [Fn, Line]);
    Result := StrToFloat(W[Index], FS);
  end;

begin
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';
  L := TStringList.Create;
  W := TStringList.Create;
  try
    L.LoadFromFile(Fn);
    Line := 0;
    Next;
    if (W.Count = 0) or (W[0] <> 'freq') then
      raise Exception.Create(Fn + ': not an hfjvrun --freq file');
    RateMax := 600; Height := 1.75; Weight := 70; AbFat := 20; Alpha := 0; IsBox := False; Unknowns := 0;
    i := 1;
    while i + 1 < W.Count do
    begin
      if W[i] = 'ratemax' then RateMax := Num(i + 1)
      else if W[i] = 'box' then IsBox := W[i + 1] = '1'
      else if W[i] = 'height' then Height := Num(i + 1)
      else if W[i] = 'weight' then Weight := Num(i + 1)
      else if W[i] = 'abfat' then AbFat := Num(i + 1)
      else if W[i] = 'alpha' then Alpha := Num(i + 1)
      else if W[i] = 'unknowns' then Unknowns := StrToInt(W[i + 1]);
      Inc(i, 2);
    end;

    n := Count('sweep');
    SetLength(Rate, n);
    for k := 0 to FreqParts - 1 do
    begin
      SetLength(R[k], n);
      SetLength(X[k], n);
    end;
    for i := 0 to n - 1 do
    begin
      Next;
      Rate[i] := Num(0);
      for k := 0 to FreqParts - 1 do
      begin
        R[k][i] := Num(1 + 2 * k);
        X[k][i] := Num(2 + 2 * k);
      end;
    end;

    n := Count('resonances');
    SetLength(Resonances, n);
    for i := 0 to n - 1 do
    begin
      Next;
      Resonances[i].Part := 0;
      for k := 0 to FreqParts - 1 do
        if W[0] = FreqPartKeys[k] then Resonances[i].Part := k;
      if (W.Count < 3) or ((W[1] <> 'crossing') and (W[1] <> 'mode')) then
        raise EFreqOldFormat.Create(Fn + ': written by an older hfjvrun; compute it again');
      Resonances[i].IsMode := W[1] = 'mode';
      Resonances[i].F0 := Num(2);
      Resonances[i].FDamp := 0; Resonances[i].Zeta := 0; Resonances[i].Vol := 0;
      if Resonances[i].IsMode then
      begin
        Resonances[i].FDamp := Num(3);
        Resonances[i].Zeta := Num(4);
        Resonances[i].Vol := Num(5);
      end;
    end;

    n := Count('modes');
    SetLength(Modes, n);
    for i := 0 to n - 1 do
    begin
      Next;
      with Modes[i] do
      begin
        Kind := W[0];
        FNat := Num(1); FDamp := Num(2); Zeta := Num(3); Res := Num(4);
        Vw := Num(5); Vd := Num(6); Vrc := Num(7); Share := Num(8);
      end;
    end;
  finally
    W.Free;
    L.Free;
  end;
  FileName := Fn;
end;

end.
