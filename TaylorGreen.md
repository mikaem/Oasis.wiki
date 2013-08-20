<style TYPE="text/css">
code.has-jax {font: inherit; font-size: 100%; background: inherit; border: inherit;}
</style>
<script type="text/x-mathjax-config">
MathJax.Hub.Config({
    tex2jax: {
        inlineMath: [['$','$'], ['\\(','\\)']],
        skipTags: ['script', 'noscript', 'style', 'textarea', 'pre'] // removed 'code' entry
    }
});
MathJax.Hub.Queue(function() {
    var all = MathJax.Hub.getAllJax(), i;
    for(i = 0; i < all.length; i += 1) {
        all[i].SourceElement().parentNode.className += ' has-jax';
    }
});
</script>
<script type="text/javascript" src="http://cdn.mathjax.org/mathjax/latest/MathJax.js?config=TeX-AMS-MML_HTMLorMML"></script>


Taylor flow is a two-dimensional analytical solution to the Navier-Stokes equations. The domain is [0, 2] x [0, 2] and the solution is periodic in both x- and y-directions. An interesting feature of the Taylor Green solution is that the pressure and convective terms exactly balance leaving a viscous decay of the initial condition. The velocities and pressure are given at all times as

<p align="center">
  <img src="https://raw.github.com/mikaem/Oasis/master/figs/taylorsolution.png" alt="Taylor-Green solution"/>
</p>

where ![nu](<img src="http://www.sciweavers.org/tex2img.php?eq=%5Cnu&bc=White&fc=Black&im=jpg&fs=12&ff=modern&edit=0" align="center" border="0" alt="\nu" width="13" height="10" />)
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
