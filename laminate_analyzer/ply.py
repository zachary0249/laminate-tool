
import numpy as np

from materials import Material




def compute_Q(material: Material) -> np.ndarray:
    '''
    [Q] matrix defined as reduced stiffness matrix. 
    This defines the material's elastic behavior in its local material axes

    Returns:
        [3,3] matrix
    '''

    denom = (1 - material.major_poisson_ratio * material.minor_poisson_ratio)
    Q_11 = material.longitudinal_modulus / denom
    Q_22 = material.transverse_modulus / denom
    Q_12 = (material.major_poisson_ratio * material.transverse_modulus) / denom
    Q_66 = material.inplane_shear_modulus

    Q = np.array([
        [Q_11, Q_12, 0],
        [Q_12, Q_22, 0],
        [0, 0, Q_66]
    ])
    return Q



def compute_Qbar(stiffness_matrix: np.ndarray, rotation_angle: float) -> np.ndarray:
    '''
    Qbar is calculated by taking the stiffness matrix oriented at the local cordinate system and 
    transforming it to global system using fiber angle of the ply

    Returns:
        nparray: Qbar - the global reduced stiffness matrix
    '''
    theta = np.deg2rad(rotation_angle)

    m = np.cos(theta)
    n = np.sin(theta)

    Q_11 = (stiffness_matrix[0,0] * m**4) + 2 * (stiffness_matrix[0,1] + 2*stiffness_matrix[2,2]) * m**2 * n**2 + (stiffness_matrix[1,1] * n**4)
    Q_22 = (stiffness_matrix[0,0] * n**4) + 2 * (stiffness_matrix[0,1] + 2*stiffness_matrix[2,2]) * m**2 * n**2 + (stiffness_matrix[1,1] * m**4)
    Q_12 = (stiffness_matrix[0,0] + stiffness_matrix[1,1] - 4*stiffness_matrix[2,2]) * m**2 * n**2 + stiffness_matrix[0,1] * (m**4 + n**4)
    Q_66 = (stiffness_matrix[0,0] + stiffness_matrix[1,1] - 2*stiffness_matrix[0,1] - 2*stiffness_matrix[2,2]) * m**2 * n**2 + stiffness_matrix[2,2] * (m**4 + n**4)
    Q_16 = (stiffness_matrix[0,0] - stiffness_matrix[0,1] - 2*stiffness_matrix[2,2]) * m**3 * n - (stiffness_matrix[1,1] - stiffness_matrix[0,1] - 2*stiffness_matrix[2,2]) * m * n**3
    Q_26 = (stiffness_matrix[0,0] - stiffness_matrix[0,1] - 2*stiffness_matrix[2,2]) * m * n**3 - (stiffness_matrix[1,1] - stiffness_matrix[0,1] - 2*stiffness_matrix[2,2]) * m**3 * n

    # Qbar is symmetric
    Qbar = np.array([
        [Q_11, Q_12, Q_16],
        [Q_12, Q_22, Q_26],
        [Q_16, Q_26, Q_66]
    ])
    return Qbar

