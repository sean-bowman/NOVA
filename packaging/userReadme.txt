NOVA: rocket nozzle design
==========================

NOVA designs a rocket nozzle from a set of inputs: its contour by the method of characteristics,
its regenerative cooling, and its plume. This folder holds the NOVA desktop application for
Windows. It needs no Python or other install.

Starting NOVA
-------------
Keep this folder together: NOVA.exe needs the _internal folder beside it. Double-click NOVA.exe.
To start it from the taskbar or Start, right-click NOVA.exe and pin it.

The first time, Windows may show "Windows protected your PC", because this release is not
code-signed. Click "More info", then "Run anyway".

NOVA opens on the example nozzle the project ships. Change the inputs in the Design form on the
left and press Generate; the results appear on the right.

Where NOVA keeps things
-----------------------
Finished runs:     %LOCALAPPDATA%\NOVA\runs
Exports:           Documents\NOVA, unless the Export dialog names another folder
Theme setting:     %APPDATA%\NOVA
Startup log:       %TEMP%\NOVA\novaGui.log (if NOVA does not open, the reason is here)
CEA work files:    %USERPROFILE%\RocketCEA

Fluid properties
----------------
NOVA computes coolant properties with CoolProp, which is included. If REFPROP is installed on this
machine (in %USERPROFILE%\REFPROP or C:\Program Files (x86)\REFPROP), NOVA uses it instead.
REFPROP is licensed separately and is not included.

The fused part
--------------
Fused part, under Program Options, joins a cooled nozzle into one solid for CAD and printing. It is
built by the Open CASCADE Technology software, whose license is in the licenses folder and whose
libraries are the DLLs in _internal\cadquery_ocp_novtk.libs, and checked by manifold3d. It takes
two to six minutes and two to five gigabytes of memory. The part is then checked for printing in the
orientation Print tilt sets: the result table says whether it prints as drawn, and the Print
overhangs view shows the surfaces that need a support or will not print.

Updating
--------
The About button, top right, has Check for updates. It asks GitHub for the latest release, the one
time NOVA goes online, and links to a newer one. To install it, close NOVA and unzip the new
release in place of this folder. Finished runs, exports and settings live outside the folder and
are kept.

Reporting a problem
-------------------
The About button, top right, names the version running; the startup log starts with the same line.
Put that line in the report, with the startup log if NOVA did not open:
https://github.com/sean-bowman/NOVA/issues

Source, documentation and validation records: https://github.com/sean-bowman/NOVA
