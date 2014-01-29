Welcome to the Oasis wiki!

Oasis contains Open Source high-level/high-performance Navier-Stokes solvers written in the Python interface to [FEniCS](http://fenicsproject.org), which is a collection of free software with an extensive list of features for automated, efficient solution of differential equations by the finite element method.

Oasis runs in parallel with MPI and has been tested to scale weakly up to 256 CPU cores. The solver is mainly intended for use with turbulent flows. In addition to solving for the velocity and pressure, the user may also add any number of passive or reactive scalars to the flow field.

The algorithm used is a fractional step method. The fractional step solver is located in root file

* [NSfracStep](https://github.com/mikaem/Oasis/blob/master/NSfracStep.py)

The algorithm is basically

```python
    while not finished: \\
    t += dt
    nup = 0
    for i in range(max_inner_iters):
        solve tentative velocity
        solve pressure
    update velocity
```

The solver implements the fractional step algorithm for any finite element discretization of the actual Navier Stokes equations. It is only required that the 

Crank-Nicolson discretization is used in time for the viscous term (the Laplacian). There are two main approaches for convection, one implicit and one explicit. The user chooses which one to use with a parameter `convection`, that can be set from the command-line.

If `convection`="ABCN", then the convected velocity is discretized with Crank-Nicolson, whereas the convecting velocity is computed with an Adams-Bashforth projection. If `convection`="ABE", a fully explicit Adams-Bashforth discretization is used instead. As a third option, if `convection`="Naive", then a slow and naive solver is used instead. This solver's implementation is located in file [solverhooks/IPCS.py](https://github.com/mikaem/Oasis/blob/master/solverhooks/IPCS.py) and should be very easy to follow. The naive solver is very easy to manipulate and understand and should give exactly the same result as the implicit solver. It is intended for validation and experimentation only.

The fractional step method can be used both non-iteratively or with iterations over the pressure velocity system. The implementation of Oasis is pythonic in nature and organized in a Python package using modules, and not classes. For the solver to run it needs to import exactly one mesh and one dictionary of parameters `NS_parameters`. The mesh and the dictionary are created in separate modules, or python files. In these modules all problem specific information, like boundary and initial conditions, has to be provided.

The solver is written such that the tailored problem module may interact with the solver through several [[Hooks]] - or python methods. For example, there is one hook used to initialize the solver and one used to set boundary conditions. All possible hooks have a default version in the [default_hooks.py](https://github.com/mikaem/Oasis/blob/master/common/default_hooks.py) file. 

A complete example for a 2D Taylor Green flow is given here: 
* [[TaylorGreen]]
