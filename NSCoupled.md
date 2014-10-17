NSCoupled is a steady state incompressible Navier-Stokes solver using a Newton iterative method.

The coupled solver uses a mixed function space for velocity and pressure. There are 3 choices of elements
* TaylorHood  - Continuous Lagrange elements for both velocity and pressure. Order of velocity space one higher than pressure.
* CR - Crouzeix-Raviart for velocity and 0 order discontinuous Lagrange for pressure.
* MINI - Linear Lagrange for both velocity and pressure. Velocity space enriched with bubble function.

The solver is run using, e.g., 
```python
python NSCoupled.py problem=DrivenCavity element=CR
``` 