HTML header: <script type="text/javascript" src="http://cdn.mathjax.org/mathjax/latest/MathJax.js&quot;&gt;
            MathJax.Hub.Config({
                config: ["MMLorHTML.js"],
                extensions: ["tex2jax.js","TeX/AMSmath.js","TeX/AMSsymbols.js"],
                jax: ["input/TeX"],
                tex2jax: {
                    inlineMath: [ ['$','$'], ["\\(","\\)"] ],
                    displayMath: [ ['$$','$$'], ["\\[","\\]"] ],
                    processEscapes: false
                },
                TeX: {
                    TagSide: "right",
                    TagIndent: ".8em",
                    MultLineWidth: "85%",
                    equationNumbers: {
                       autoNumber: "AMS",
                    },
                    unicode: {
                       fonts: "STIXGeneral,'Arial Unicode MS'"
                    }
                },
                showProcessingMessages: false
            });
        </script>

Taylor flow is a two-dimensional analytical solution to the Navier-Stokes equations. The domain is [0, 2] x [0, 2] and the solution is periodic in both x- and y-directions. An interesting feature of the Taylor Green solution is that the pressure and convective terms exactly balance leaving a viscous decay of the initial condition. The velocities and pressure are given at all times as

<p align="center">
  <img src="https://raw.github.com/mikaem/Oasis/master/figs/taylorsolution.png" alt="Taylor-Green solution"/>
</p>

where '$\nu$'

```python
initial_fields = dict(
        u0='-sin(pi*x[1])*cos(pi*x[0])*exp(-2.*pi**2*nu*t)',
        u1='sin(pi*x[0])*cos(pi*x[1])*exp(-2.*pi**2*t)',
        p='-(cos(2*pi*x[0])+cos(2*pi*x[1]))*exp(-4.*pi**2*t)/4.')
    
def initialize(q_, q_1, q_2, VV, t, **NS_namespace):
    for ui in q_.keys():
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
