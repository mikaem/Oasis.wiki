
```python
from Oasis import *

# Create a mesh here
mesh = UnitSquareMesh(50, 50)
scale = 2*(mesh.coordinates() - 0.5)*pi
mesh.coordinates()[:, :] = scale
```
