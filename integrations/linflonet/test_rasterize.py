"""Independent analytical source-grid checks; optional model runtime required."""
import unittest
import numpy as np
import SimpleITK as sitk
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from predict_heart import rasterize


def fixture(image):
    parts = vtk.vtkAppendPolyData()
    expected = np.zeros((16, 16, 16), np.uint8)
    for region, start in enumerate([(2,2,2),(8,2,2),(2,8,2),(8,8,2),(2,2,8),(8,2,8),(2,8,8)], 1):
        cube = vtk.vtkCubeSource()
        cube.SetBounds(*[v for n in start for v in (n-.25, n+3.25)])
        clean = vtk.vtkCleanPolyData();clean.SetInputConnection(cube.GetOutputPort())
        triangles = vtk.vtkTriangleFilter();triangles.SetInputConnection(clean.GetOutputPort());triangles.Update()
        poly = vtk.vtkPolyData();poly.DeepCopy(triangles.GetOutput())
        corners = vtk_to_numpy(poly.GetPoints().GetData())
        physical = np.array([image.TransformContinuousIndexToPhysicalPoint(tuple(map(float,p))) for p in corners])
        poly.GetPoints().SetData(numpy_to_vtk(physical))
        ids = numpy_to_vtk(np.full(len(corners),region,np.int32));ids.SetName('RegionId');poly.GetPointData().AddArray(ids)
        parts.AddInputData(poly)
        x,y,z=start;expected[z:z+4,y:y+4,x:x+4]=43+region
    parts.Update()
    return parts.GetOutput(),expected


class SourceGridTests(unittest.TestCase):
    def test_oblique_anisotropic_and_reflected_source_grids_match_analytical_voxels(self):
        for direction in [(1.,0.,0.,0.,1.,0.,0.,0.,1.),
                          (.8,-.6,0.,.6,.8,0.,0.,0.,1.),
                          (0.,0.,-1.,1.,0.,0.,0.,-1.,0.)]:
            with self.subTest(direction=direction):
                image=sitk.Image([16,16,16],sitk.sitkFloat32)
                image.SetSpacing((.7,1.3,2.1));image.SetOrigin((14.2,-32.7,8.1));image.SetDirection(direction)
                mesh,expected=fixture(image)
                np.testing.assert_array_equal(rasterize(mesh,image),expected)

    def test_missing_template_region_is_rejected(self):
        image=sitk.Image([16,16,16],sitk.sitkFloat32);mesh,_=fixture(image)
        ids=mesh.GetPointData().GetArray('RegionId');values=vtk_to_numpy(ids);values[values==7]=6
        with self.assertRaisesRegex(ValueError,'seven published template region IDs'):
            rasterize(mesh,image)


if __name__ == '__main__':
    unittest.main()
