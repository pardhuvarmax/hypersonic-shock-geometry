# usage: pvpython --force-offscreen-rendering paraview/render.py case_dir   (needs sol.vtk in case_dir; make with analyze_all.py --vtk)
import sys
from paraview.simple import *
d = sys.argv[1]
r = LegacyVTKReader(FileNames=[f"{d}/sol.vtk"])
v = CreateRenderView(); v.ViewSize = [1400, 900]
v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]
v.OrientationAxesLabelColor = [0, 0, 0]
for name, fn in (("rho", "density.png"), ("Mach", "mach.png")):
    disp = Show(r, v); ColorBy(disp, ("POINTS", name)); disp.RescaleTransferFunctionToDataRange(True)
    disp.SetScalarBarVisibility(v, True)
    bar = GetScalarBar(GetColorTransferFunction(name), v)
    bar.TitleColor = [0, 0, 0]; bar.LabelColor = [0, 0, 0]; bar.Title = name; bar.ComponentTitle = ""
    v.CameraPosition = [0, 1, 8]; v.CameraFocalPoint = [0, 1, 0]
    v.CameraParallelProjection = 1; v.CameraParallelScale = 2.0
    Render(v); SaveScreenshot(f"{d}/{fn}", v, ImageResolution=[1400, 900]); Hide(r, v)
