Welcome to the Oasis wiki!

Oasis is an Open Source, optimized Navier-Stokes solver written in Python. The solver uses [FEniCS](http://fenicsproject.org), which is a collection of free software with an extensive list of features for automated, efficient solution of differential equations by the finite element method.

Oasis runs in parallel with MPI and has been tested to scale well up to 256 CPU cores. The solver is mainly intended for use with turbulent flows. In addition to solving for the velocity and pressure, the user may also add any number of passive scalars to the flow field.

The algorithm used is a second order in time fractional step method (incremental pressure correction). Crank-Nicolson discretization is used in time for the viscous term (the Laplacian) and the convected velocity. The convecting velocity is computed with an Adams-Bashforth projection. The fractional step method can be used both non-iteratively or with iterations over the pressure velocity system. 

The implementation of Oasis is pythonic in nature. The entire solver is located in the file [NavierStokes.py](https://github.com/mikaem/Oasis/blob/master/NavierStokes.py). However, for this solver to run it needs to import exactly one mesh and one dictionary of parameters `NS_parameters`. The mesh and the dictionary are created in separate modules, or python files. In these modules all problem specific information, like boundary and initial conditions, has to be provided.

The solver is written such that the tailored problem module may interact with the solver through several [[Hooks]] - or python methods. For example, there is one hook used to initialize the solver and one used to set boundary conditions. All possible hooks have a default version in the [NSdefault_hooks.py](https://github.com/mikaem/Oasis/blob/master/NSdefault_hooks.py) file. The hook for initialization is called in the solver like
```python
initialize(**vars())
```
That is, the initialize hook sends the entire solver namespace (**vars()) to the problem. In the problem file you may now access anything from the Navier Stokes solver when initializing. The hook can be used to set the velocity and pressure fields through for example:
```python
init_fields = {"u0": 0, "u1": 1, "u2": 2, "p": 0}
def initialize(q_, q_1, q_2, **NS_namespace):
    for ui in q_:
        q_ [ui].vector()[:] = init_fields[ui]
    for ui in q_1:
        q_1[ui].vector()[:] = init_fields[ui]
        q_2[ui].vector()[:] = init_fields[ui]
```
Note that `q_` and `q_1` are dictionaries declared in the solver that hold the solution at current and previous timesteps. For example, for 2D problems `q_` is declared as
```python
V = FunctionSpace(mesh, "CG", velocity_degree)
Q = FunctionSpace(mesh, "CG", pressure_degree)
q_ = {"u0": Function(V), "u1": Function(V), "p": Function(Q)}
```
and similarily for `q_1` and `q_2`, only that these do not contain any pressures, since the pressure is only stored for one timestep. The dictionaries are accessed through arguments of the `initialize` hook. Any variable that you want to use is simply written out, the rest is soaked up by `**NS_namespace`.

A complete example for a 2D Taylor Green flow is given here: 
* [[TaylorGreen]]
