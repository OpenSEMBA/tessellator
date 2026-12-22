# Tessellator mesher

[![License](https://img.shields.io/badge/License-GPL_3.0-blue.svg)](https://opensource.org/licenses/gpl-3.0) 
[![License](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/mit) 

[![Build and test](https://github.com/OpenSEMBA/tessellator/actions/workflows/build-and-test.yml/badge.svg)](https://github.com/OpenSEMBA/tessellator/actions/workflows/build-and-test.yml)

## Features

Tessellator is a mesher focused on generate meshes and data structures which are suitable for FDTD algorithms. It includes the following capabilities:

- Generate staircased meshes from lines, surfaces, and volumes.
- Support for rectilinear (graded) grids.
- Import/Export in STL or VTK formats.
- Conflict resolution between different layers using a predefined hierarchy.
- Generate conformal meshes with fixed distance intersection with grid planes.

## Compilation

When using presets, make sure to define the environment variable `VCPKG_ROOT` to your `vcpkg` installation.
The standard presets build without CGAL; use the `gnu-cgal` preset for the optional CGAL algorithms.
The launcher application is enabled by default (`TESSELLATOR_ENABLE_APP=ON`) and
requires VTK 7.1 or newer. CMake fails during configuration when the launcher is enabled but VTK is unavailable. To build the mesh library and its non-app tests without VTK, configure with `-DTESSELLATOR_ENABLE_APP=OFF`.
Meshing runs in parallel with OpenMP when the compiler supports it (`TESSELLATOR_ENABLE_OPENMP=ON` by default); the output is the same for any number of threads. Set the `OMP_NUM_THREADS` environment variable to limit the threads, or configure with `-DTESSELLATOR_ENABLE_OPENMP=OFF` to build without OpenMP.

For a clean build with the launcher enabled:

```shell
cmake --preset gnu -S . -B build
cmake --build build -j
ctest --test-dir build --output-on-failure
```

`ctest` automatically runs from the source directory, so no `testData` symlinks
are required.

The launcher prints its build version, commit, compiler, and flags on startup.
For source bundles built without Git, generate `git_info.txt` in a checkout and
include it at the source root before packaging:

```shell
./scripts/write_git_info.sh
```

This can be done using a `CMakeUserPreset.json` file, for example:

```json
{
  "version": 4,

  "include": ["CMakePresets.json"],
  "configurePresets": [
    {
      "name": "gnu-local",
      "displayName": "GNU local",
      "environment": {
        "VCPKG_ROOT": "~/workspace/vcpkg/"
      },
      "cacheVariables": {
        "TESSELLATOR_ENABLE_CGAL": false
      },
      "inherits": "gnu"
    }
  ]
}
```

## Usage

The main binary is `tessellator`, which uses a tessellator json format, which will be explained below.

```shell
    tessellator -i MESH_NAME.tessellator.json
```

While meshing, the launcher logs the group being meshed, the time spent on each
staircase-mesher stage, and a final timing summary per object.

## JSON Format
The main entries are as follows:

### `<grid>`
This object must always be present and contains the structure of the grid, which will be used to slice and adjust the mesh provided. It must contain one of these two sets of entries:

- `<numberOfCells>`: is an array of three positive integers which indicate the number of cells in each Cartesian direction. In case of having this entry, it also must contain a `<boundingBox>`:
  - `<boundingBox>` is represented by an array which contains two triplets of integers, representing the minimum and maximum values of the grid in each cartesian direction.

```json
  "grid": {
    "numberOfCells": [20, 20, 30],
    "boundingBox": [
        [-1, -1, -1],
        [ 1,  1,  2]
    ]
  }
```

- `planes`: This array contains other three arrays of floating point numbers. Each number must be in sequential order, from lowest to highest, each value representing the position of every plane forming the cells of the grid. This allows the definition of a non-uniform (rectilinear) grid.

```json
  "grid": {
    "planes": [
        [600, 603.25],
        [25.0, 30.5, 92, 130, 1000],
        [1000, 1111, 1111.1]
    ]
  }
```

### `<object>` or `<objects>`
This contains the information about the mesh file(s). You can specify a single object or multiple objects:

**Single object:**
- `filename`: A string containing the name of the mesh file. Its location is relative to that of the json file.
- `volume`: (optional boolean, default: `false`) Treats the object as a volume.
  A volume may be supplied as a closed triangle/quad surface or as
  tetrahedral/hexahedral cells. Its input boundary is validated before
  meshing. Conformal volume components that collapse geometrically to a
  surface, line, or point are selectively staircased and remain valid. The
  output may therefore contain a different number of closed volume regions,
  together with surface, line, or point remnants.

  A volume supplied as a surface may also contain open faces, such as fins
  attached to the solid or separate sheets. The closed part is meshed as a
  volume and the open faces are meshed as surfaces, all in the same output
  group. The object is rejected if it has no closed part, if closed parts touch
  along a shared edge or at a single vertex, or if it has internal walls.
  Surface faces and tetrahedral/hexahedral cells cannot be mixed in the same
  volume object.

```json
  "object": {"filename": "thinCylinder.stl", "volume": true}
```

**Multiple objects:**
- `objects`: An array of object definitions. Each object can have:
  - `filename`: (required) The mesh file name, relative to the JSON file location
  - `group`: (optional) Group name for the object (defaults to filename without extension)
  - `volume`: (optional boolean, default: `false`) Applies the same volume
    validation and meshing behavior as the single-object form
  - `ghost`: (optional boolean, default: false) Excludes the object from cross-object decisions while still meshing and exporting it normally
  - `mesher`: (optional) Override the global mesher settings for this specific object

```json
  "objects": [
    {"filename": "object1.stl", "group": "group1", "volume": true, "ghost": true},
    {"filename": "object2.stl", "group": "group2", "mesher": {"type": "conformal"}}
  ]
```

### `<mesher>`
This optional entry configures the meshing algorithm and its options. If not specified, the staircase mesher is used with default options.

**Mesher types:**
- `staircase` (default): Generates staircased meshes from geometric inputs
- `conformal`: Creates conformal meshes with fixed-distance grid plane intersections

**Mesher options:**

For **staircase** mesher:
- `compress`: (boolean, default: true) Merges compatible adjacent surfaces and lines to minimize exported element counts. In volume objects it also merges the hexahedra that fill the volume into fewer, larger boxes: hexahedra that have the same cross-section along one axis and touch along it are merged, so the cells they fill do not change. Merged hexahedra can span several grid cells and do not necessarily share whole faces with their neighbors.
- `splitHexahedra`: (boolean, default: false) Splits filled volumes into one conforming hexahedron per occupied grid cell. Volume hexahedra are not merged when it is enabled, regardless of `compress`.
- `decimalPlacesInCollapser`: (non-negative integer, default: `4`) Number of decimal places used when collapsing nearby vertices after slicing
- `embedded`: (optional string, default: unset) Enables embedded line or embedded surface processing for a line object. Use `"line"` to keep the line output and require it to be embedded in a staircase surface, or `"surface"` to replace the line with a continuous one-quad-wide strip of surface quads. The line must lie on a non-ghost staircase surface object. Surface mode repairs short one-cell staircasing mismatches by snapping the path to nearby host edges and selects strip quads on the side closest to the original polyline; line mode remains strict. Invalid values and lines that cannot be embedded produce an error.
- `embeddedAllowOnSurfacePerimeter`: (boolean, default: `false`) When false, an embedded line running along the perimeter of its host surface produces an error. Set to true to allow it.

Embedded options can be set in the global `mesher.options` block or overridden per object. They only apply to staircase line objects. Embedded geometry cannot be applied to volume objects: a global `embedded` option therefore fails if the input contains any volume object, so use a per-object override when only some objects are embedded. An inherited global option is ignored for ghost objects; explicitly setting `embedded` on a ghost line object remains an error. Compressed host surfaces are supported: the line and strip are checked against the underlying cell-aligned surface without modifying the host output. Example:

```json
  "objects": [
    {"filename": "surface.vtu"},
    {
      "filename": "line.vtu",
      "mesher": {
        "type": "staircase",
        "options": {"embedded": "line"}
      }
    }
  ]
```

For **conformal** mesher:
- `edgePoints`: (non-negative integer, default: `0`) Number of evenly spaced
  candidate snap points added along each grid edge.
  These points are placed in the portion of the edge outside the endpoint exclusion regions defined by
  `forbiddenLength`. Set to `0` to add no interior edge points.
- `forbiddenLength`: (number, default: `0.0`) Fraction of each grid edge kept
  clear next to both endpoints when placing or snapping to edge points. It must be between `0.0` and `0.5`, inclusive.
- `compress`: (boolean, default: true) Applies final surface and line compression after conformal validation and any selective staircasing
- `mergeAxisAlignedTriangles`: (boolean, default: true) Merges two triangles that form a cell-sized quad parallel to a grid plane

### Cross-object behavior (conformal meshes)

In multi-object runs, after each object is meshed independently, Tessellator
selectively staircases the cells shared by more than one object so the combined
output can be used with conformal FDTD. The pass runs only when there are at
least two non-ghost objects and at least one non-ghost conformal object. It
detects cells occupied by more than one non-ghost group and restructures them in
every non-ghost conformal object.

| Object setting | Counts for shared-cell detection | May trigger staircasing of other objects | Gets staircased itself |
| --- | --- | --- | --- |
| Conformal (non-ghost) | yes | yes | yes |
| `"ghost": true` | no | no | no |

`ghost` is for objects that should not couple to the rest of the model, such as
boundary-condition sheets or probes: they are still meshed and exported, but are
invisible to both detection and restructuring.

The pass is orchestrated by the launcher. Using `ConformalMesher` as a library
performs per-object structuring of non-conformal cells, but no cross-object
coupling.

**Global options:**
- `exportGrid`: (boolean, default: true) Controls whether to export the grid file

Example with staircase mesher and compression disabled:
```json
  "mesher": {
    "type": "staircase",
    "options": {
      "compress": false,
      "exportGrid": true
    }
  }
```

### `<output>`
This optional entry controls how multi-object results are written:

Object group names must be unique in every output mode. Duplicate group names
are rejected before meshing because per-object outputs are named from the group
and would otherwise overwrite one another.

- `singleFile`: (boolean, default: false) Writes all objects to one
  `{basename}.tessellator.vtk` file instead of separate per-object mesh files.
  Object groups remain identifiable through the `group` and `groupNames` cell
  attributes.

```json
  "output": {
    "singleFile": true
  }
```

Example with conformal mesher:
```json
  "mesher": {
    "type": "conformal",
    "options": {
      "edgePoints": 3,
      "forbiddenLength": 0.001
    }
  }
```

### Output Files
The tessellator generates output files with the following naming convention:
- `{group_name}.tessellator.str.vtk` - Staircase meshed object
- `{group_name}.tessellator.cmsh.vtk` - Conformal meshed object
- `{basename}.tessellator.vtk` - Combined multi-object mesh when `output.singleFile` is true
- `{basename}.tessellator.grid.vtk` - Grid file (if `exportGrid` is true)

### Complete Example
```json
{
  "grid": {
    "numberOfCells": [50, 50, 50],
    "boundingBox": [
      [-100.0, -100.0, -100.0],
      [ 100.0,  100.0,  100.0]
    ]
  },
  "objects": [
    {"filename": "sphere.stl"},
    {"filename": "cylinder.stl", "mesher": {"type": "conformal"}}
  ],
  "mesher": {
    "type": "staircase",
    "options": {
      "compress": true,
      "exportGrid": true
    }
  }
}
```

## Contributing

## Citing this work
If you use this software, please give proper attribution by citing it as indicated in the [citation](CITATION.cff) file. 


## Copyright and license
This code and its copyright is property of to the University of Granada (UGR), CIF: Q1818002F, www.ugr.es. UGR has licensed its distribution under terms of the GPL-3.0 and MIT licenses (see [LICENSE](LICENSE) file) with the name of `meshlib` 

testData/cervezas_alhambra logo has been downloaded from https://cults3d.com/es/modelo-3d/arte/celosia-alhambra-logo-cervezas-alhambra where is available with license CC BY-NC-SA.

## Funding

- Spanish Ministry of Science and Innovation (MICIN/AEI) (Grant Number: PID2022-137495OB-C31)
- European Union, HECATE project. (HE-HORIZON-JU-Clean-Aviation-2022-01)
- iSense Project. In-Situ Monitoring of Electromagnetic Interference. (HE-HORIZON-MSCA-2023-DN-01)
