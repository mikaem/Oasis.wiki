Taylor flow is a two-dimensional analytical solution to the Navier-Stokes equations. The domain is [0, 2] x [0, 2] and the solution is periodic in both x- and y-directions. An interesting feature of the Taylor Green solution is that the pressure and convective terms exactly balance leaving a viscous decay of the initial condition. The velocities and pressure are given at all times as

<p align="center">
  <img src="https://raw.github.com/mikaem/Oasis/master/figs/taylorsolution.png" alt="Taylor-Green solution"/>
</p>

where ![nu](https://raw.github.com/mikaem/Oasis/master/figs/nu.png) is the kinematic viscosity and _t_ is time.

To implement the Taylor Green problem we need to initialize the solution and set up the periodic boundary conditions. The entire problem file [TaylorGreen2D.py](https://github.com/mikaem/Oasis/blob/master/TaylorGreen2D.py) reads:
```python
from Oasis import *

# Create a mesh here
mesh = RectangleMesh(0, 0, 2, 2, 20, 20)

# Override some problem specific parameters
NS_parameters.update(dict(
    nu = 0.01,
    T = 1,
    dt = 0.001,
    folder = "taylorgreen2D_results",
    max_iter = 3,
    use_krylov_solvers = False,
    velocity_degree = 2,
    pressure_degree = 1,
  )
)

class PeriodicDomain(SubDomain):
    
    def inside(self, x, on_boundary):
        # return True if on left or bottom boundary AND NOT on one of the two corners (0, 1) and (1, 0)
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
    for ui in q_.keys():
        deltat = dt/2. if ui is 'p' else 0.
        vv = project(Expression((initial_fields[ui]), t=t+deltat, nu=nu), VV[ui])
        q_[ui].vector()[:] = vv.vector()[:]
        if not ui == 'p':
            q_1[ui].vector()[:] = q_[ui].vector()[:]
            q_2[ui].vector()[:] = q_[ui].vector()[:]

def temporal_hook(q_, t, nu, VV, dt, **NS_namespace):
    plot(q_['u0'], title='u')
    plot(q_['u1'], title='v')
    plot(q_['p'], title='p')
    err = {}
    for ui in q_.keys():
        deltat = dt/2. if ui is 'p' else 0.
        vv = project(Expression((initial_fields[ui]), t=t-deltat, nu=nu), VV[ui])
        vv.vector().axpy(-1., q_[ui].vector())
        err[ui] = norm(vv.vector())
    print "Error at time = ", t, " is ", err
```
Note that this module contains one mesh and one dictionary called NS_parameters. These are required by the Navier Stokes solver. Furthermore, the module contains the `SubDomain` named `constrained_domain` that sets up the two periodic directions. The remaining code is initialization and a hook called `temporal_hook` that is called at the end of each timestep. Here we plot the solution and print out the error by comparing to the analytical solution. The pressure solution plotted in ParaView should look something like:

<p align="center">
  <img src="https://raw.github.com/mikaem/Oasis/master/figs/taylorimage.png" alt="Taylor-Green pressure"/>
</p>


