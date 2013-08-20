The Navier Stokes solver calls a number of user defined hooks at certain locations. All hooks used by the solver have a default version in [NSdefault_hooks.py](https://github.com/mikaem/Oasis/blob/master/NSdefault_hooks.py). The defaul hooks with a description of where they are called are basically:

```python
def body_force(mesh, **NS_namespace):
    """Specify constant body force"""
    return Constant((0,)*mesh.geometry().dim())

def initialize(**NS_namespace):
    """Initialize solution."""
    pass

def create_bcs(sys_comp, **NS_namespace):
    """Return dictionary of Dirichlet boundary conditions."""
    return dict((ui, []) for ui in sys_comp)

def get_solvers(use_krylov_solvers, use_lumping_of_mass_matrix,
                krylov_solvers, sys_comp, bcs, x_, Q,
                scalar_components, **NS_namespace):
    """Return linear solvers.
    
    We are solving linear systems for
       - tentative velocity
       - pressure correction
       - velocity update  (None if lumping is switched on)
       
       and possibly:
       - scalars  (None if no scalars are defined)
            
    """
    if use_krylov_solvers and use_lumping_of_mass_matrix:
        u_sol = KrylovSolver('bicgstab', 'jacobi')
        p_sol = KrylovSolver('gmres', 'hypre_amg')
        du_sol = None
    if not scalar_components:
        c_sol = None
    ...

    return [u_sol, p_sol, du_sol, c_sol]

def velocity_tentative_hook(ui, use_krylov_solvers, u_sol, **NS_namespace):
    """Called just prior to solving tentative velocity."""
    if use_krylov_solvers:
        if ui == "u0":
            u_sol.parameters['preconditioner']['reuse'] = False
        else: # Use the same preconditioner for u1 and u2
            u_sol.parameters['preconditioner']['reuse'] = True

def pressure_hook(**NS_namespace):
    """Called prior to pressure solve."""
    pass

def start_timestep_hook(**NS_parameters):
    """Called at start of new timestep"""
    pass

def velocity_update_hook(**NS_namespace):
    """Called prior to velocity update solve."""
    pass

def scalar_hook(**NS_namespace):
    """Called prior to scalar solve."""
    pass

def temporal_hook(**NS_namespace):
    """Called at end of a timestep."""
    pass

def pre_solve_hook(**NS_namespace):
    """Called just prior to entering time-loop. 

    The hook must return a dictionary that is imported into the global namespace
    of the solver.
    
    """
    return {}

def theend(**NS_namespace):
    """Called at the very end."""
    pass

```