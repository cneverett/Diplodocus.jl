# Forces 

These structs define which forces to include when solving the transport equations and depend on the spatial coordinates of the system.

The currently implemented forces include:

| External Force    | Force Struct | Implemented Spatial Coordinates | Implemented Momentum Space Anisotropies |
| ----------------- | ------------ | ------------------------------- | --------------------------------------- |
| Ricci Rotation coefficients   | `CoordinateForce()`     |   `Cartesian()`, `Cylindrical()`, `Spherical()`   |  N/A | 
| Lorentz Force (Uniform and Orthogonal ``E`` and ``B`` Fields)      | `ExB()`     |     `Cartesian()`   |  N/A | 
| Synchrotron Radiation Reaction | `SyncRadReact()`   |             `Cartesian()`, `Cylindrical()`, `Spherical()`   | `Ani()`,`Axi()`,`Iso()` | 
| Grad B. Force due to 1/z B Field | `InvGradB()`   |            `Cylindrical()`   | N/A |