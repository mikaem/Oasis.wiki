Welcome to the Oasis wiki!

Oasis is an Open Source high-level/high-performance Navier-Stokes solver written in the Python interface to [FEniCS](http://fenicsproject.org), which is a collection of free software with an extensive list of features for automated, efficient solution of differential equations by the finite element method.

Oasis runs in parallel with MPI and has been tested to scale well up to 256 CPU cores. The solver is mainly intended for use with turbulent flows. In addition to solving for the velocity and pressure, the user may also add any number of passive scalars to the flow field.

The algorithm used is a second order in time fractional step method (incremental pressure correction). Crank-Nicolson discretization is used in time for the viscous term (the Laplacian) and the convected velocity. The convecting velocity is computed with an Adams-Bashforth projection. The fractional step method can be used both non-iteratively or with iterations over the pressure velocity system. 

The implementation of Oasis is pythonic in nature. The entire solver is located in the file [NavierStokes.py](https://github.com/mikaem/Oasis/blob/master/NavierStokes.py). However, for this solver to run it needs to import exactly one mesh and one dictionary of parameters `NS_parameters`. The mesh and the dictionary are created in separate modules, or python files. In these modules all problem specific information, like boundary and initial conditions, has to be provided.

The solver is written such that the tailored problem module may interact with the solver through several [[Hooks]] - or python methods. For example, there is one hook used to initialize the solver and one used to set boundary conditions. All possible hooks have a default version in the [NSdefault_hooks.py](https://github.com/mikaem/Oasis/blob/master/NSdefault_hooks.py) file. 

A complete example for a 2D Taylor Green flow is given here: 
* [[TaylorGreen]]
