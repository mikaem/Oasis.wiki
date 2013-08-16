Welcome to the Oasis wiki!

Oasis is an optimized Open Source Navier-Stokes solver written in Python using FEniCS. The solver has been tested and scales well up to 256 CPU processor cores. The solver is mainly intended for use with turbulent flows, but laminar flows are fine as well.

The algorithm used is a second order in time fractional step method (incremental pressure correction). Crank-Nicolson discretization is used in time of the Laplacian and the convected velocity. The convecting velocity is computed with an Adams-Bashforth projection. The fractional step method can be used both non-iteratively or with iterations over the pressure velocity system. The velocity vector is segregated.

The implementation of Oasis is rather pythonic. The solver is located in the file `NavierStokes.py`. For this solver to run it needs to import exactly one mesh and one dictionary of parameters `NS_parameters`. The mesh and the dictionary is created in separate modules, or python files. The file for a driven cavity is created as follows 
`
from Oasis import *
from numpy import ceil, cos, pi, arctan

# Create a mesh
Nx = 51
Ny = 51
mesh = UnitSquareMesh(Nx, Ny)
x = mesh.coordinates()
x[:, :] = (x[:, :] - 0.5)*2
x[:, :] = 0.5*(cos(pi*(x[:, :]-1.) / 2.) + 1.)
#x[:, :] = ( arctan(0.025*pi*x[:, :])/arctan(0.025*pi) +1. ) / 2.
del x

# Override some problem specific parameters
recursive_update(NS_parameters,
   dict(nu = 0.001,
        T = 2.5,
        dt = 0.001,
        folder = "drivencavity_results",
        plot_interval = 10,
        save_step = 1000,
        checkpoint = 1000,
        velocity_degree = 1,
        use_lumping_of_mass_matrix = True,
        use_krylov_solvers = True,
        krylov_solvers = dict(monitor_convergence = True))
)

def pre_solve_hook(Vv, p_, **NS_namespace):    
    # Declare a Function used for plotting in temporal_hook
    uv = Function(Vv)  
    return dict(uv=uv)

def lid(x, on_boundary):
    return (on_boundary and near(x[1], 1.0))
    
def stationary_walls(x, on_boundary):
    return on_boundary and (near(x[0], 0.) or near(x[0], 1.) or near(x[1], 0.))

# Specify boundary conditions
u_top = Constant(1.0)
def create_bcs(V, sys_comp, **NS_namespace):
    bcs = dict((ui, []) for ui in sys_comp)    
    bc0  = DirichletBC(V, 0., stationary_walls)
    bc00 = DirichletBC(V, u_top, lid)
    bc01 = DirichletBC(V, 0., lid)
    bcs['u0'] = [bc00, bc0]
    bcs['u1'] = [bc01, bc0]
    return bcs

def start_timestep_hook(t, **NS_namespace):
    pass
    #u_top.assign(cos(t))
    
def initialize(q_, **NS_namespace):
    q_['u0'].vector()[:] = 1e-12 # To help Krylov solver on first timestep

def temporal_hook(tstep, u_, Vv, uv, p_, plot_interval, **NS_namespace):
    if tstep % plot_interval == 0:
        uv.assign(project(u_, Vv))
        plot(uv, title='Velocity')
        plot(p_, title='Pressure')

def theend(u_, **NS_namespace):
    try:
        from cbc.cfd.tools.Streamfunctions import StreamFunction
        psi = StreamFunction(u_, [], use_strong_bc=True)
        plot(psi, title='Streamfunction')
        interactive()
    except:
        pass
`
