# Forward 1D vs 3D comparison

**Geometry:** 1-D `Spherical4Pi` forward transport vs 3-D forward MC with a 5×5×5 lattice of Si micro-spheres (radius 0.0010 cm) inside concentric Al shells at IRENE AE9/AP9 shield depths. The 3-D source is isotropic 4π flux on the Al outer surface (inward hemisphere).

1D histories: 5000; 3D base histories: 20000 (electrons scale up at depth).


## electron

| Al depth | Shield2Dose | 1D fwd 4π | 3D fwd Si sphere | 3D−1D % | 3D−ref % | 1D−ref % |
|----------|------------:|----------:|-----------------:|--------:|---------:|---------:|
| 0.1 mm Al | 6.9802e3 | 6.1116e3 | 6.4156e3 | 5.0 | -8.1 | -12.4 |
| 1.0 mm Al | 2.9052e2 | 1.3775e2 | 1.4693e2 | 6.7 | -49.4 | -52.6 |
| 10.0 mm Al | 1.3561e-1 | 1.2401e-1 | 0.0000e0 | -100.0 | -100.0 | -8.6 |
| 50.0 mm Al | 3.2972e-2 | 1.1192e-2 | 0.0000e0 | -100.0 | -100.0 | -66.1 |
| 100.0 mm Al | 1.1330e-2 | 2.7954e-4 | 0.0000e0 | -100.0 | -100.0 | -97.5 |

## proton

| Al depth | Shield2Dose | 1D fwd 4π | 3D fwd Si sphere | 3D−1D % | 3D−ref % | 1D−ref % |
|----------|------------:|----------:|-----------------:|--------:|---------:|---------:|
| 0.1 mm Al | 6.9933e1 | 3.9216e1 | 8.9066e2 | 2171.2 | 1173.6 | -43.9 |
| 1.0 mm Al | 5.2308e0 | 4.6259e0 | 4.6802e1 | 911.8 | 794.7 | -11.6 |
| 10.0 mm Al | 1.0879e0 | 9.8559e-1 | 4.0594e-1 | -58.8 | -62.7 | -9.4 |
| 50.0 mm Al | 3.2556e-1 | 3.0481e-1 | 0.0000e0 | -100.0 | -100.0 | -6.4 |
| 100.0 mm Al | 1.3312e-1 | 1.2723e-1 | 0.0000e0 | -100.0 | -100.0 | -4.4 |
