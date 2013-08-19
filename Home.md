Welcome to the Oasis wiki!

Oasis is an optimized Open Source Navier-Stokes solver written in Python using FEniCS. The solver has been tested and scales well up to 256 CPU processor cores. The solver is mainly intended for use with turbulent flows, but laminar flows are fine as well.

The algorithm used is a second order in time fractional step method (incremental pressure correction). Crank-Nicolson discretization is used in time of the Laplacian and the convected velocity. The convecting velocity is computed with an Adams-Bashforth projection. The fractional step method can be used both non-iteratively or with iterations over the pressure velocity system. The velocity vector is segregated.

The implementation of Oasis is essentially pythonic. The solver is located in the file `NavierStokes.py`. For this solver to run it needs to import exactly one mesh and one dictionary of parameters `NS_parameters`. The mesh and the dictionary are created in separate modules, or python files. In these modules all problem specific information has to be provided, i.e., boundary and initial conditions plus any other user defined requirements.

The solver is written such that the tailored problem file may interact with the solver through several hooks - or python methods. For example there is one hook used to initialize the solver and one used to set boundary conditions. All possible hooks have a default version in the `NS_default_hooks.py` file. The hook for initialization is implemented in the solver like
```python
initialize(**vars())
```
That is, the initialize hook sends its entire namespace (vars()) to the initialize hook. In the problem file you can now access the entire namespace of the Navier Stokes solver when initializing. 

Consider a Taylor-Green vortex in 2D as a first demo. Here the mesh is $$$\Omega = [-\pi, \pi]x[-\pi, \pi]$$$ periodic in two direction
```python
initial_fields = dict(
        u0='2./sqrt(3.)*sin(2.*pi/3.)*sin(x[0])*cos(x[1])',
        u1='2./sqrt(3.)*sin(-2.*pi/3.)*cos(x[0])*sin(x[1])',
        p='0')
    
def initialize(q_, q_1, q_2, VV, sys_comp, **NS_namespace):
    for ui in sys_comp:
        vv = project(Expression((initial_fields[ui])), VV[ui])
        q_[ui].vector()[:] = vv.vector()[:]
        if not ui == 'p':
            q_1[ui].vector()[:] = q_[ui].vector()[:]
            q_2[ui].vector()[:] = q_[ui].vector()[:]
``` 


 