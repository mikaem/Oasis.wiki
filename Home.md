Welcome to the Oasis wiki!

Oasis contains Open Source high-level/high-performance Navier-Stokes solvers written in the Python interface to [FEniCS](http://fenicsproject.org), which is a collection of free software with an extensive list of features for automated, efficient solution of differential equations by the finite element method.

Oasis runs in parallel with MPI and has been tested to scale weakly up to 256 CPU cores. The solver is mainly intended for use with turbulent flows. In addition to solving for the velocity and pressure, the user may also add any number of passive or reactive scalars to the flow field.

The algorithm used is a second order in time fractional step method (incremental pressure correction). Crank-Nicolson discretization is used in time for the viscous term (the Laplacian). There are two main approaches for convection, one implicit and one explicit. The user chooses which one to use with a parameter `convection`, that can be set from the command-line. The solver is located in root file

* [IPCS](https://github.com/mikaem/Oasis/blob/master/IPCS.py)

If `convection`="ABCN", then the convected velocity is discretized with Crank-Nicolson, whereas the convecting velocity is computed with an Adams-Bashforth projection (see [solverhooks/IPCS_ABCN.py](https://github.com/mikaem/Oasis/blob/master/solverhooks/IPCS_ABCN.py)). If ´convection´="ABE", a fully explicit Adams-Bashforth discretization is used instead (see [solverhooks/IPCS_ABE.py](https://github.com/mikaem/Oasis/blob/master/solverhooks/IPCS_ABE.py)). As a third option, if `convection`="Naive", then a slow and naive solver is used instead. This solver's implementation is located in file [solverhooks/IPCS.py](https://github.com/mikaem/Oasis/blob/master/solverhooks/IPCS.py) and should be very easy to follow. The naive solver is very easy to manipulate and understand and should give exactly the same result as the implicit solver. It is intended for validation and experimentation only.

The fractional step method can be used both non-iteratively or with iterations over the pressure velocity system. The implementation of Oasis is pythonic in nature. For the solvers to run they need to import exactly one mesh and one dictionary of parameters `NS_parameters`. The mesh and the dictionary are created in separate modules, or python files. In these modules all problem specific information, like boundary and initial conditions, has to be provided.

The solver is written such that the tailored problem module may interact with the solver through several [[Hooks]] - or python methods. For example, there is one hook used to initialize the solver and one used to set boundary conditions. All possible hooks have a default version in the [default_hooks.py](https://github.com/mikaem/Oasis/blob/master/common/default_hooks.py) file. 

A complete example for a 2D Taylor Green flow is given here: 
* [[TaylorGreen]]
