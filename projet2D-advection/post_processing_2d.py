from paraview.simple import *
import glob

files = sorted(glob.glob("output/vtk/solution_*.vti"))
if not files:
    raise RuntimeError("Aucun fichier .vti trouvé dans output/vtk/")

solution = XMLImageDataReader(FileName=files)
Show(solution)

display = GetDisplayProperties(solution)
display.Representation = 'Surface'

# Application d'un relief 3D basé sur la valeur du champ phi
warp = WarpByScalar(Input=solution)
warp.Scalars = ['POINTS', 'phi']
warp.ScaleFactor = 0.2
Show(warp)

view = GetActiveView()
view.ViewSize = [1280, 720]

display_warp = GetDisplayProperties(warp)
display_warp.ColorArrayName = ["POINTS", "phi"]
display_warp.LookupTable = GetColorTransferFunction("phi")
display_warp.LookupTable.ApplyPreset("Cool to Warm", True)

Render()

animation_scene = GetAnimationScene()
animation_scene.PlayMode = "Sequence"
SaveAnimation("output/advection_2d.avi", view, FrameRate=20)
print("Animation 2D exportée avec succès !")