Welcome to the Oasis wiki!

Oasis is an optimized Open Source Navier-Stokes solver written in Python using FEniCS. The solver has been tested and scales well up to 256 CPU processor cores. The solver is mainly intended for use with turbulent flows, but laminar flows are fine as well.

The algorithm used is a second order in time fractional step method (incremental pressure correction). Crank-Nicolson discretization is used in time of the Laplacian and the convected velocity. The convecting velocity is computed with an Adams-Bashforth projection. The fractional step method can be used both non-iteratively or with iterations over the pressure velocity system. The velocity vector is segregated.

The implementation of Oasis is rather pythonic. The solver is located in `NavierStokes.py`

