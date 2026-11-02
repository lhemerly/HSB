import unittest
import numpy as np
from audit_anatomy_solid import evaluate

class BalanceControl(unittest.TestCase):
    def test_hydrostatic_tetra_and_sign_mutation(self):
        p=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
        c=np.array([[0,1,2,3]])
        faces=np.array([[1,2,3],[0,3,2],[0,1,3],[0,2,1]])
        xyz=p[faces];area=np.cross(xyz[:,1]-xyz[:,0],xyz[:,2]-xyz[:,0])/2
        f=np.zeros_like(p);np.add.at(f,faces.ravel(),np.repeat(area/3,3,axis=0))
        fixed=np.zeros_like(p,dtype=bool);fixed[0]=True
        u=4e-6*p
        result=evaluate(p,c,u,f,fixed,100000.,.3)
        self.assertLess(result['free_residual_l2_n'],1e-15)
        self.assertAlmostEqual(result['strain_energy_j'],1e-6,places=18)
        self.assertLess(result['energy_work_error_j'],1e-18)
        self.assertAlmostEqual(result['minimum_deformed_relative_jacobian'],(1+4e-6)**3,places=14)
        # Reversing a cell's local order must leave the physical audit invariant.
        reversed_result=evaluate(p,c[:,[1,0,2,3]],u,f,fixed,100000.,.3)
        for key in result:
            self.assertAlmostEqual(result[key],reversed_result[key],places=14)
        wrong=evaluate(p,c,-u,f,fixed,100000.,.3)
        self.assertGreater(wrong['free_residual_l2_n'],.1)
        self.assertGreater(wrong['energy_work_error_j'],1e-6)

if __name__=='__main__':unittest.main()
