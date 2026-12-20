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

program LifeExpectancy;

{*******************************************************************************

     Demo: UK actuarial (period) life expectancy against age, males and
     females, from the Office for National Statistics' National life
     tables, on a TVMPlot2D. See ulifeexpmain.pas.

*******************************************************************************}

{$mode objfpc}{$H+}
{$I ../../newVM/newVMConfig.inc}

uses
  {$IF defined(UNIX) and not defined(DARWIN)}
  cthreads,
  {$ENDIF}
  Interfaces, // this includes the LCL widgetset
  Forms, cblas, ulifeexpmain;

begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  RequireDerivedFormResource := True;
  Application.Scaled := True;
  Application.Initialize;
  Application.CreateForm(TForm1, Form1);
  Application.Run;
end.
