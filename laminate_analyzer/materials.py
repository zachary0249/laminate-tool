from dataclasses import dataclass
import numpy as np

@dataclass
class Material:
    '''
    dataclass to represent a single unidirectional composite material
    '''

    longitudinal_modulus: float # E_1 (Pa)
    transverse_modulus: float # E_2 (Pa)
    major_poisson_ratio: float # v_12 = -e_2 / e_1
    inplane_shear_modulus: float # G_12 (Pa)
    thickness: float # t (m)


    @property
    def minor_poisson_ratio(self) -> float:
        return self.major_poisson_ratio * (self.transverse_modulus / self.longitudinal_modulus)
    


####################################################################
# CONSTANTS
####################################################################


# high performance aerospace grade composite material
IM7_8552 = Material(
    longitudinal_modulus=161e9,
    transverse_modulus=11.38e9,
    major_poisson_ratio=0.32,
    inplane_shear_modulus=5.17e9,
    thickness=0.000131  # 0.131 mm nominal ply thickness
)