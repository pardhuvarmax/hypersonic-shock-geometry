# usage: pvpython --force-offscreen-rendering paraview/render.py case_dir   (needs sol.vtk in case_dir; make with analyze_all.py --vtk)
import sys
from paraview.simple import *
d = sys.argv[1]
r = LegacyVTKReader(FileNames=[f"{d}/sol.vtk"])
W, H = 1400, 800
v = CreateRenderView(); v.ViewSize = [W, H]
r.UpdatePipeline(); b = r.GetDataInformation().GetBounds()   # xmin xmax ymin ymax zmin zmax
cx, cy = 0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])
scale = 0.5 * max((b[3] - b[2]) * 1.0, (b[1] - b[0]) * H / W) * 1.12   # parallel scale = half the view height; 12% margin so the whole half-annulus is centred and visible
v.UseColorPaletteForBackground = 0; v.Background = [1, 1, 1]
v.OrientationAxesLabelColor = [0, 0, 0]
for name, fn in (("rho", "density.png"), ("Mach", "mach.png")):
    disp = Show(r, v); ColorBy(disp, ("POINTS", name)); disp.RescaleTransferFunctionToDataRange(True)
    disp.SetScalarBarVisibility(v, True)
    Render(v)   # first render auto-resets the camera; render once before setting ours
    bar = GetScalarBar(GetColorTransferFunction(name), v)
    bar.TitleColor = [0, 0, 0]; bar.LabelColor = [0, 0, 0]; bar.Title = name; bar.ComponentTitle = ""
    v.CameraPosition = [cx, cy, 20]; v.CameraFocalPoint = [cx, cy, 0]; v.CameraViewUp = [0, 1, 0]
    v.CameraParallelProjection = 1; v.CameraParallelScale = scale
    Render(v); SaveScreenshot(f"{d}/{fn}", v, ImageResolution=[W, H]); Hide(r, v)
