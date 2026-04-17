import numpy as np
from materials import Material
import ply

def compute_ABD(ply_stack: list[tuple[Material, float]]) -> np.ndarray:

    # build z-coordinates (N+1 values for N plies)
    total_thickness = sum(mat.thickness for mat, _ in ply_stack)
    z = [-total_thickness / 2]
    for mat, _ in ply_stack:
        z.append(z[-1] + mat.thickness)

    # accumulate A, B, D
    A = np.zeros((3, 3))
    B = np.zeros((3, 3))
    D = np.zeros((3, 3))

    for k, (mat, angle) in enumerate(ply_stack):
        Q    = ply.compute_Q(mat)
        Qbar = ply.compute_Qbar(Q, angle)
        z_k   = z[k+1]
        z_km1 = z[k]

        A += Qbar * (z_k - z_km1)
        B += Qbar * (z_k**2 - z_km1**2) / 2
        D += Qbar * (z_k**3 - z_km1**3) / 3

    # assemble
    ABD = np.zeros((6, 6))
    ABD[0:3, 0:3] = A
    ABD[0:3, 3:6] = B
    ABD[3:6, 0:3] = B
    ABD[3:6, 3:6] = D

    return ABD




def compute_midplane_response(ABD: np.ndarray, loads: np.ndarray) -> np.ndarray: 
    return np.linalg.solve(ABD, loads)