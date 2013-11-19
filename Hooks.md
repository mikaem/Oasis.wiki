The Navier Stokes solver imports a mesh, some parameters and a number of user defined hooks from a problem module. The hook functions are called at certain strategic locations in the solver. All hooks have a default version in [NSdefault_hooks.py](https://github.com/mikaem/Oasis/blob/master/NSdefault_hooks.py). The default hooks with brief descriptions are basically:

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

def tentative_velocity_hook(ui, use_krylov_solvers, u_sol, **NS_namespace):
    """Called just prior to solving tentative velocity."""
    if use_krylov_solvers:
        if ui == "u0":
            u_sol.parameters['relative_tolerance'] = 1e-9
            u_sol.parameters['absolute_tolerance'] = 1e-9
        else:
            u_sol.parameters['relative_tolerance'] = 1e-8
            u_sol.parameters['absolute_tolerance'] = 1e-8

def pressure_hook(**NS_namespace):
    """Called prior to pressure solve."""
    pass

def start_timestep_hook(**NS_parameters):
    """Called at start of new timestep"""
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
All hooks may be overloaded in the problem module because the problem imports from `common/default_hooks.py` and the solver imports from the problem.

Note the special keyword argument `**NS_namespace`. This is actually the entire namespace of the solver. The hooks are called using the following notation:
```python
initialize(**vars())

temporal_hook(**vars())

```
That is, the solver sends its entire namespace, vars(), to the problem as keyword arguments. In the problem module you may now access anything from the Navier Stokes solver when initializing. The hook can be used to set the velocity and pressure fields through for example the following code in the problem module:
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
