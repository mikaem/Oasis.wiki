Consider a Taylor-Green vortex in 2D as a first demo. Here the mesh is in the domain [-pi, pi] x [-pi, pi] and the solution is periodic in two directions. The initial velocity and pressures are given as
```python
initial_fields = dict(
        u0='2./sqrt(3.)*sin(2.*pi/3.)*sin(x[0])*cos(x[1])',
        u1='2./sqrt(3.)*sin(-2.*pi/3.)*cos(x[0])*sin(x[1])',
        p='0')
    
def initialize(q_, q_1, q_2, VV, sys_comp, **NS_namespace):
    for ui in sys_comp:
        vv = project(Expression((initial_fields[ui])), VV[ui])
        q_[ui].vector()[:] = vv.vector()[:]
        if not ui == 'p':
            q_1[ui].vector()[:] = q_[ui].vector()[:]
            q_2[ui].vector()[:] = q_[ui].vector()[:]
``` 

```python
from Oasis import *

# Create a mesh here
mesh = UnitSquareMesh(50, 50)
scale = 2*(mesh.coordinates() - 0.5)*pi
mesh.coordinates()[:, :] = scale
```
