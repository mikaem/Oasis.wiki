Taylor flow is a two-dimensional analytical solution to the Navier-Stokes equations. The domain is [0, 2] x [0, 2] and the solution is periodic in both x- and y-directions. An interesting feature of the Taylor Green solution is that the pressure and convective terms exactly balance leaving a viscous decay of the initial solution. The analytical velocities and pressure are given at all times as

<p align="center">
  <img src="https://raw.github.com/mikaem/Oasis/master/figs/taylorsolution.png" alt="Taylor-Green solution"/>
</p>

where ![nu](https://raw.github.com/mikaem/Oasis/master/figs/nu.png) is the kinematic viscosity and _t_ is time.

To implement the Taylor Green problem we need to initialize the solution and set up the periodic boundary conditions. The entire problem file [TaylorGreen2D.py](https://github.com/mikaem/Oasis/blob/master/problems/TaylorGreen2D.py) reads:
```python
from Oasis import *

# Return a mesh here. If mesh is a callable function, then you may overload its parameters.
def mesh(Nx, Ny, **params):
    return RectangleMesh(0, 0, 2, 2, Nx, Ny)

# Override some problem specific parameters
NS_parameters.update(dict(
    nu = 0.01,         # Kinematic viscosity
    T = 1,             # End time
    dt = 0.001,        # Timestep
    Nx = 20, Ny=20,    # Mesh size
    folder = "taylorgreen2D_results",  # folder for storing results
    checkpoint = 1000, # Overwrite solution in Checkpoint folder each checkpoint tstep
    save_step = 10,    # Store solution in new folder each save_step tstep
    max_iter = 1,      # Number of velocity/pressure iterations on each timestep
    use_krylov_solvers = False, 
    velocity_degree = 1,
    pressure_degree = 1,
  )
)

class PeriodicDomain(SubDomain):
    
    def inside(self, x, on_boundary):
        # True if on left or bottom boundary AND NOT on one of the two corners (0, 1) and (1, 0)
        return bool((near(x[0], 0) or near(x[1], 0)) and 
              (not ((near(x[0], 0) and near(x[1], 2)) or 
                    (near(x[0], 2) and near(x[1], 0)))) and on_boundary)

    def map(self, x, y):
        if near(x[0], 2) and near(x[1], 2):
            y[0] = x[0] - 2.0
            y[1] = x[1] - 2.0
        elif near(x[0], 2):
            y[0] = x[0] - 2.0
            y[1] = x[1]
        else:
            y[0] = x[0]
            y[1] = x[1] - 2.0

constrained_domain = PeriodicDomain()

initial_fields = dict(
    u0='-sin(pi*x[1])*cos(pi*x[0])*exp(-2.*pi*pi*nu*t)',
    u1='sin(pi*x[0])*cos(pi*x[1])*exp(-2.*pi*pi*nu*t)',
    p='-(cos(2*pi*x[0])+cos(2*pi*x[1]))*exp(-4.*pi*pi*nu*t)/4.')
    
def initialize(q_, q_1, q_2, VV, t, nu, dt, **NS_namespace):
    """Initialize solution. 

    Use t=dt/2 for pressure since pressure is computed in between timesteps.

    """
    for ui in q_:
        deltat = dt/2. if ui is 'p' else 0.
        vv = project(Expression((initial_fields[ui]), t=t+deltat, nu=nu), VV[ui])
        q_[ui].vector()[:] = vv.vector()[:]
        if not ui == 'p':
            q_1[ui].vector()[:] = q_[ui].vector()[:]
            q_2[ui].vector()[:] = q_[ui].vector()[:]

def temporal_hook(q_, t, nu, VV, dt, plot_interval, tstep, **NS_namespace):
    """Function called at end of timestep.    

    Plot solution and compute error by comparing to analytical solution.
    Remember pressure is computed in between timesteps.

    """
    if tstep % plot_interval == 0:
        plot(q_['u0'], title='u')
        plot(q_['u1'], title='v')
        plot(q_['p'], title='p')
    err = {}
    for ui in q_:
        deltat = dt/2. if ui is 'p' else 0.
        vv = project(Expression((initial_fields[ui]), t=t-deltat, nu=nu), VV[ui])
        vv.vector().axpy(-1., q_[ui].vector())
        err[ui] = "{0:2.6f}".format(norm(vv.vector()))
    print "Error at time = ", t, " is ", err
```
Note that this module contains one mesh and one dictionary called `NS_parameters`. These are required by the Navier Stokes solver. There are more default parameters found in the [problems/\_\_init\_\_.py](https://github.com/mikaem/Oasis/blob/master/problems/__init__.py) file. A solution that can be used for visualization will be saved every 10'th timestep (the `save_step` parameter) to a folder called `taylorgreen2D_results/Timeseries`. There is also the possibility to store intermediate solutions to a `Checkpoint` folder. Here we store two previous timesteps of the solution vector and as such the solution can be used to obtain a clean restart (since two previous timesteps are required for the convection term). The solution in the Checkpoint folder is owerwritten continuously, so only the `save_step` option should be used to create animations etc. The solution is always stored together with the `NS_parameters` dictionary to allow for clean restarts and to remember solution parameters, like timestep, viscosity etc.

The module also contains a `SubDomain` named `constrained_domain` that sets up the two periodic directions. The remaining code is initialization and a function called `temporal_hook` that is called at the end of each timestep. Here we choose to plot the solution and print out the error by comparing to the analytical solution. 

Running the solver in IPython is accomplished as:
```python
In [1]: run NavierStokes problem=TaylorGreen2D
Memory use plain dolfin = 75544
Start simulation
  Inner iterations velocity pressure:
                 error u  error p
    Iter =    1, 4.05e-03 3.03e-03
    Iter =    2, 2.69e-05 1.09e-04
Error is  {'p': '0.000334', 'u1': '0.000005', 'u0': '0.000005'}  at time =  0.001
Error is  {'p': '0.000331', 'u1': '0.000010', 'u0': '0.000010'}  at time =  0.002
Error is  {'p': '0.000307', 'u1': '0.000015', 'u0': '0.000015'}  at time =  0.003
Error is  {'p': '0.000300', 'u1': '0.000020', 'u0': '0.000020'}  at time =  0.004
Error is  {'p': '0.000294', 'u1': '0.000025', 'u0': '0.000025'}  at time =  0.005
Error is  {'p': '0.000291', 'u1': '0.000030', 'u0': '0.000030'}  at time =  0.006
Error is  {'p': '0.000286', 'u1': '0.000035', 'u0': '0.000035'}  at time =  0.007
Error is  {'p': '0.000281', 'u1': '0.000040', 'u0': '0.000040'}  at time =  0.008
Error is  {'p': '0.000275', 'u1': '0.000045', 'u0': '0.000045'}  at time =  0.009
Error is  {'p': '0.000270', 'u1': '0.000050', 'u0': '0.000050'}  at time =  0.01
...
```
The pressure solution plotted in ParaView should look something like:

<p align="center">
  <img src="https://raw.github.com/mikaem/Oasis/master/figs/taylorimage.png" alt="Taylor-Green pressure"/>
</p>

You may now experiment with higher order elements, shorter timesteps or more velocity/pressure iterations on each timestep.

