Welcome to the Oasis wiki!

Oasis is an open source finite element Navier-Stokes solver written from scratch in Python using building blocks from [FEniCS](http://fenicsproject.org). The solver is unstructured, runs with MPI and interfaces, through FEniCS, to state-of-the-art linear algebra backends like PETSc and Trilinos. Oasis advocates a high-level, programmable Python user interface, where the user is placed in complete control of every aspect of the solver. A version of the solver, which is using piecewise linear elements for both velocity and pressure, is shown to more or less exactly reproduce the classical spectral turbulent channel simulations of Moser, Kim and Mansour at Re_tau=180 [Phys. Fluids, vol 11(4), p. 964].  The computational speed is dominated by the iterative solvers provided by the linear algebra backend (PETSc). That is, there is very little overhead in the high-level finite element assembly of the variational forms. Higher order accuracy is also demonstrated and new solvers may be easily added within the same framework. In addition to solving for the velocity and pressure, the user may also add any number of passive or reactive scalars to the flow field.

There are currently two solvers implemented, one for steady-state and one for transient flows. The transient solver uses the fractional step algorithm for any finite element discretization of the actual Navier Stokes equations. The steady-state solver is coupled using a mixed space for velocity and pressure. The code that implements the basic form of the solvers are located in root files

* [NSfracStep](https://github.com/mikaem/Oasis/blob/master/NSfracStep.py)
* [NSCoupled](https://github.com/mikaem/Oasis/blob/master/NSCoupled.py)

There are basically two different implementations possible for the fractional step method

* IPCS (Incremental Pressure Correction Scheme) 
* IPCS in rotational form

Both solver are second order accurate in time. The IPCS solver is described in 
* Simo, J.C. and Armero, F. "Unconditional Stability and Long-Term Behavior of Transient Algorithms for the Incompressible Navier-Stokes and Euler Equations", Computer Methods in Applied Mechanics and Engineering, 1994, (111), 111-154. 

The IPCS in rotational form uses backwards differencing for the temporal difference and is described in

* Guermond, J. L., Minev, P. and Shen, J.  "An overview of projection methods for incompressible flows", Comput. Methods Appl. Mech. Engrg. 195 (2006) 6011–6045

The fractional step algorithm is basically

```python
while not finished:
    t += dt
    for i in range(max_inner_iters):
        solve tentative velocity
        solve pressure
    update velocity
    solve scalars
```

Problems are solved by calling `NSfracStep` with a problem keyword. The Taylor Green problem (see [problems/TaylorGreen2D.py](https://github.com/mikaem/Oasis/blob/master/problems/TaylorGreen2D.py)) is solved through call
```python
python NSfracStep.py problem=TaylorGreen2D 
```

For IPCS Crank-Nicolson discretization is used in time for the viscous term (the Laplacian). There are two main approaches for convection, one implicit and one explicit. The user chooses which one to use with a parameter `solver`, that can be set from the command-line. If `solver`="IPCS_ABCN", then the convected velocity is discretized with Crank-Nicolson, whereas the convecting velocity is computed with an Adams-Bashforth projection. If `solver`="IPCS_ABE", a fully explicit Adams-Bashforth discretization is used instead. As a third option, if `solver`="IPCS", then a slow and naive solver is used instead. This solver's implementation is located in file [solvers/IPCS.py](https://github.com/mikaem/Oasis/blob/master/solvers/NSfracStep/IPCS.py) and should be very easy to follow. The naive solver is very easy to manipulate and understand and should give exactly the same result as the optimised version. It is intended for validation and experimentation only. The scheme can be represented as

<p align="center">
  <img src="https://raw.github.com/wiki/mikaem/Oasis/figs/IPCS_ABCN.png" alt="IPCS"/>
</p>

where in the first step we solve for a tentative velocity that is corrected in the second projection step.

For IPCS in rotational form the scheme is

<p align="center">
  <img src="https://raw.github.com/wiki/mikaem/Oasis/figs/IPCS_rotational.png" alt="IPCS rotational"/>
</p>

The fractional step method can be used both non-iteratively or with iterations over the pressure velocity system. The implementation of Oasis is pythonic in nature and organized in a Python package using modules, and not classes. For the solver to run it needs to import exactly one mesh and one dictionary of parameters `NS_parameters`. The mesh and the dictionary are created in separate modules, or python files. In these modules all problem specific information, like boundary and initial conditions, has to be provided.

The solver is written such that the tailored problem module may interact with the solver through several [[Hooks]] - or python methods. For example, there is one hook used to initialize the solver and one used to set boundary conditions. All possible hooks have a default version in the [problems/\_\_init\_\_.py](https://github.com/mikaem/Oasis/blob/master/problems/__init__.py) file. 

A complete example for a 2D Taylor Green flow is given here: 
* [[TaylorGreen]]