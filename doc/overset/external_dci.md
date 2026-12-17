# Static two-stage external connectivity

Use the Python option `externalDCIFile` with real, steady, single-grid flow, frozen overset updates and a stationary mesh. Disable internal cut callbacks, zipper and NK. The solver accepts a single cell in the spanwise direction. The two-stage interpolation uses cell values to form vertex data, then interpolates to the receptor. The implicit preconditioner uses the corresponding combined weights.

## HDF5 contract

- Set `mode=two_stage`, `schema=adflow_two_stage_v1`, `index_base=1`, `pointer_base=0` and `mesh_sha256` to the hex SHA-256 of the input CGNS file. Older version-one schema identifiers with an alphanumeric mesh label are accepted with the same layout.
- Set `slot_order` to `host,i-,i+,j-,j+,00,10,01,11`. Name zones Zone1, Zone2 and so on in the original physical numbering.
- `dims` contains positive cell counts per block in i, j, k order. `block_ptr` is the prefix sum of block sizes starting at zero. Within each block i varies fastest.
- `iblank` uses 1 for active cells, 0 for holes and −1 for fringe cells. Each fringe has one row in each of `receptor`, `host`, `slot_id0` and `param`.
- `receptor` and `host` use one-based block, i, j, k tuples. The nine entries of `slot_id0` are zero-based physical cell indices. The first entry identifies the host. All supplied slots must identify active cells. A missing diagonal at a block corner uses −1 and takes half of each adjacent face value.
- `param` contains three local coordinates per receptor in [0, 1], with the spanwise coordinate fixed at 0.5.

Connectivity is loaded once. After partitioning the solver builds exchange routes from physical cell indices and updates receptor data with the current state. Reuse a connectivity file only with the corresponding mesh. A change to the mesh file, including its metadata, changes the digest.
