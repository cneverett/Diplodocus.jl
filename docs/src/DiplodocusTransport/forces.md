# Forces 

These structs define which forces to include when solving the transport equations.

The currently implemented forces include:

| External Force    | Force Struct | Comment | Implemented Momentum Space Anisotropies |
| ----------------- | ------------ | ------------------------------- | --------------------------------------- |
| Ricci Rotation coefficients   | `CoordinateForce()`   | Coordinate forces due to non-inertial nature of local observer. For force-free tetrads this term typically includes magnetic mirroring, ``\nabla B`` drift and curvature drift (the latter two only if charge particle distributions are non-axisymmetric) |  N/A | 
| Lorentz Force (Uniform and Orthogonal ``E`` and ``B`` Fields)      | `ExB()`     |    |  N/A | 
| Local Lorentz Force | `LocalLorentzForce()` | Assumes a force-free field structure and observer tetrad moving with the ``ExB`` velocity so locally ``B=Be_3`` and ``E=0`` | N/A |
| Synchrotron Radiation Reaction | `SyncRadReact()`  | Radiation reaction force assuming  ``B=Be_3`` for local observer. `Iso()` option converts this to a locally isotropic field. | `Ani()`,`Axi()`,`Iso()` | 