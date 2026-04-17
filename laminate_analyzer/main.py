import numpy as np

from materials import IM7_8552
from ply import compute_Q, compute_Qbar
from laminate import compute_ABD, compute_midplane_response



def main():
    ABD = compute_ABD([(IM7_8552, 0), (IM7_8552, 90), (IM7_8552, 90), (IM7_8552, 0)])
    loads = np.array([1000, 0, 0, 0, 0, 0])  # pure Nx = 1000 N/m
    response = compute_midplane_response(ABD, loads)
    print(response)


if __name__ == '__main__':
    exit(main())