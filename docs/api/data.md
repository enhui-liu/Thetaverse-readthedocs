# thetaverse.data

The public import path for the data objects.

```python
from thetaverse.data import ThetaData, SparseThetaData, MuThetaData, Artifact

print([cls.__module__ for cls in (ThetaData, SparseThetaData, MuThetaData, Artifact)])
```

Types are implemented in {mod}`thetaverse.core` and re-exported here.
The stable public names are `thetaverse.data.ThetaData`,
`thetaverse.data.SparseThetaData`, `thetaverse.data.MuThetaData`, `thetaverse.data.Artifact`,
`thetaverse.data.AlignedMapping`, and `thetaverse.data.ARTIFACT_KINDS`.

## Data objects

See the detailed {doc}`core` reference for the data-object methods and
attributes; the stable import paths remain
`thetaverse.data.ThetaData`, `thetaverse.data.SparseThetaData`,
`thetaverse.data.MuThetaData`, `thetaverse.data.Artifact`,
`thetaverse.data.AlignedMapping` and `thetaverse.data.ARTIFACT_KINDS`.

Project-level sample selection and copying are documented on the corresponding
data-object pages in {doc}`core`.
