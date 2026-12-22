#include "StaircaseMesher.h"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <unordered_map>
#include <cstdint>
#include <tuple>

#include "core/Slicer.h"
#include "core/Collapser.h"
#include "core/Staircaser.h"
#include "core/Compressor.h"
#include "core/VolumeFiller.h"
#include "core/VolumeShellExtractor.h"

#include "utils/RedundancyCleaner.h"
#include "utils/MeshTools.h"
#include "utils/GridTools.h"
#include "utils/FlatHashMap.h"

namespace meshlib::meshers {

using namespace utils;
using namespace core;
using namespace meshTools;

namespace {

using PhaseClock = std::chrono::steady_clock;

double elapsedSeconds(PhaseClock::time_point start)
{
    return std::chrono::duration<double>(PhaseClock::now() - start).count();
}

std::string formatSeconds(double seconds)
{
    std::ostringstream output;
    output << std::fixed << std::setprecision(3) << seconds << " s";
    return output.str();
}

std::string describeGroups(const Groups& groups)
{
    if (groups.empty()) {
        return "<none>";
    }
    std::ostringstream output;
    for (std::size_t i = 0; i < groups.size(); ++i) {
        if (i > 0) {
            output << ", ";
        }
        output << (groups[i].name.empty()
            ? "<unnamed " + std::to_string(i) + ">"
            : groups[i].name);
    }
    return output.str();
}

}

void StaircaseMesher::addTiming(
    const std::string& phase,
    const std::string& description,
    double seconds,
    std::size_t level) const
{
    timings_.push_back({phase, seconds});
    log(description + " (" + formatSeconds(seconds) + ")", level);
}

void StaircaseMesher::logTimings() const
{
    double total = 0.0;
    log("Timings.", 0);
    for (const auto& timing : timings_) {
        total += timing.seconds;
        log(timing.phase + ": " + formatSeconds(timing.seconds), 1);
    }
    log("Total: " + formatSeconds(total), 0);
}

std::vector<std::string> getGroupNames(const Groups& groups);
void copyGroupNames(Mesh& mesh, const std::vector<std::string>& names);

/*
  tessellator was providing duplicated nodes for quadrilaterals and hexahedra,so we must collapse them to act like old zmesher
  must remove in coordinates the duplicated nodes (same x,y,z) and renumber the connectivities of the elements in groups vertices
*/
// Custom hash for a 3D grid cell coordinate tuple
struct GridKey {
  int64_t x;
  int64_t y;
  int64_t z;

  bool operator==(const GridKey& other) const {
    return x == other.x && y == other.y && z == other.z;
  }
};

struct GridKeyHash {
  std::size_t operator()(const GridKey& k) const noexcept {
    // Spatial hashing / bit-mixing (prime multipliers for 3D coordinates)
    std::size_t h1=std::hash<int64_t>{}(k.x);
    std::size_t h2=std::hash<int64_t>{}(k.y);
    std::size_t h3=std::hash<int64_t>{}(k.z);
    return h1 ^ (h2 + 0x9e3779b9 + (h1 << 6) + (h1 >> 2)) ^ (h3 * 0x85ebca6b);
  }
};

bool StaircaseMesher::collapse_nodes(Mesh& z_output_mesh,const double tolerance) {
  bool fail=false;

  const size_t num_coordinates=z_output_mesh.coordinates.size();
  if(num_coordinates <= 1) {
    return fail;
  }

  const double inv_tol=1.0 / tolerance;

  // Lambda to map continuous 3D floating-point coords to integer grid indices
  auto make_key=[inv_tol](const Coordinate& coord) -> GridKey {
    return GridKey{
      static_cast<int64_t>(std::round(coord[0] * inv_tol)),
      static_cast<int64_t>(std::round(coord[1] * inv_tol)),
      static_cast<int64_t>(std::round(coord[2] * inv_tol))
    };
    };

  std::vector<CoordinateId> old_to_new_coordinate_id(num_coordinates);

  // Flat hash map for fast, allocation-free lookups
  utils::FlatHashMap<GridKey,CoordinateId,GridKeyHash> unique_coordinates(num_coordinates);

  std::vector<Coordinate> collapsed_coordinates;
  collapsed_coordinates.reserve(num_coordinates);

  for(size_t i_coordinate=0; i_coordinate < num_coordinates; ++i_coordinate) {
    const auto& coordinate=z_output_mesh.coordinates[i_coordinate];
    GridKey key=make_key(coordinate);

    const CoordinateId next_id=static_cast<CoordinateId>(collapsed_coordinates.size());
    auto [it,inserted]=unique_coordinates.emplace(key,next_id);

    if(inserted) {
      old_to_new_coordinate_id[i_coordinate]=next_id;
      collapsed_coordinates.push_back(coordinate);
    } else {
      old_to_new_coordinate_id[i_coordinate]=*it;
    }
  }

  // Early return if no duplicates were found and collapsed
  if(collapsed_coordinates.size() == num_coordinates) {
    return fail;
  }

  // Update element connectivity referencing new coordinate IDs
  for(auto& group : z_output_mesh.groups) {
    for(auto& element : group.elements) {
      for(auto& vertex_id : element.vertices) {
        const auto old_id=static_cast<size_t>(vertex_id);
        if(old_id >= num_coordinates) {
          fail=true;
        } else {
          vertex_id=old_to_new_coordinate_id[old_id];
        }
      }
    }
  }

  z_output_mesh.coordinates.swap(collapsed_coordinates);

  return fail;
}

StaircaseMesher::StaircaseMesher(const Mesh& inputMesh, StaircaseMesherOptions opts) :
    MesherBase(inputMesh),
    opts_(opts)
{
    log(std::string("Meshing ") + (inputMesh.groups.size() == 1 ? "group: " : "groups: ")
        + describeGroups(inputMesh.groups), 0);

    auto phaseStart = PhaseClock::now();
    surfaceMesh_ = MesherBase::buildSurfaceMesh(inputMesh, opts_.volumeGroups);
    addTiming("buildSurfaceMesh", "Preparing surfaces.", elapsedSeconds(phaseStart), 0);

    phaseStart = PhaseClock::now();
    volumeMesh_ = MesherBase::buildVolumeMesh(inputMesh, opts_.volumeGroups);
    addTiming("buildVolumeMesh", "Preparing volumes.", elapsedSeconds(phaseStart), 0);

    if (!volumeMesh_.emptyOfElements()) {
        phaseStart = PhaseClock::now();
        const VolumeShellExtractor extractor(volumeMesh_);
        volumeMesh_ = extractor.getMesh();
        // Open faces attached to or lying beside a volume are meshed as
        // surfaces of the same group.
        const Mesh openSurfaces = extractor.getOpenSurfaceMesh();
        if (!openSurfaces.emptyOfElements()) {
            logOpenSurfacesInVolumeGroups(openSurfaces);
            mergeMesh(surfaceMesh_, openSurfaces);
            RedundancyCleaner::cleanCoords(surfaceMesh_);
        }
        addTiming("volumeShellExtractor", "Extracting volume shell.", elapsedSeconds(phaseStart), 0);
    }

    process(surfaceMesh_, opts_.compress, "surface");

    if (!volumeMesh_.emptyOfElements()) {
        process(volumeMesh_, false, "volumeShell");

        phaseStart = PhaseClock::now();
        volumeMesh_ = VolumeFiller(volumeMesh_, opts_.splitHexahedra).getMesh();
        addTiming("volumeFiller", "Filling volume shell with hexahedra.", elapsedSeconds(phaseStart), 0);
        logNumberOfHexahedra(countMeshElementsIf(volumeMesh_, isHexahedron));

        // Splitting asks for one hexahedron per cell, which is the opposite of compressing.
        if (opts_.compress && !opts_.splitHexahedra) {
            phaseStart = PhaseClock::now();
            const std::size_t beforeHexahedra = countMeshElementsIf(volumeMesh_, isHexahedron);
            // Compression only reconnects existing vertices, and grid vertices
            // convert to relative coordinates and back without any change.
            convertToRelativeCoordinates(volumeMesh_);
            const std::size_t merged = Compressor::compressVolumesInMesh(volumeMesh_);
            convertToAbsoluteCoordinates(volumeMesh_);
            addTiming("compressVolumes", "Compressing volumes.", elapsedSeconds(phaseStart), 0);
            log("Compressed " + std::to_string(beforeHexahedra) +
                " -> " + std::to_string(countMeshElementsIf(volumeMesh_, isHexahedron)) +
                " hexahedra (merged " + std::to_string(merged) + " volumes)", 1);
        }
    }

    phaseStart = PhaseClock::now();
    mergeMesh(surfaceMesh_, volumeMesh_);
    RedundancyCleaner::cleanCoords(surfaceMesh_);
    addTiming("mergeAndClean", "Merging and cleaning.", elapsedSeconds(phaseStart), 0);

    phaseStart = PhaseClock::now();
    collapse_nodes(surfaceMesh_,1e-8);
    addTiming("collapseNodes", "Collapsing nodes.", elapsedSeconds(phaseStart), 0);

    logTimings();
    log("Mesh built successfully.", 1);
}

Mesh StaircaseMesher::buildSurfaceMesh(const Mesh& inputMesh, const Mesh & volumeSurface)
{
    auto resultMesh = buildMeshFilteringElements(inputMesh, isNotTetrahedron);
    mergeMesh(resultMesh, volumeSurface);
    return resultMesh;
}

std::vector<std::string> getGroupNames(const Groups& groups){
    std::vector<std::string> names;
    names.reserve(groups.size());
    for (auto gId{0}; gId < groups.size(); ++gId) {        
        names.push_back(groups[gId].name);
    }
    return names;
}

void copyGroupNames(Mesh& m, const std::vector<std::string>& names){
    for (auto gId{0}; gId < m.groups.size(); ++gId) {        
        m.groups[gId].name = names[gId];
    }
}

static Mesh toAbsolute(const Mesh& m) 
{
    auto r{ m };
    r.coordinates = 
        utils::GridTools{ m.grid }.relativeToAbsolute(m.coordinates);
    return r;
}

void StaircaseMesher::process(Mesh& mesh) const
{
    process(mesh, opts_.compress, "mesh");
}

void StaircaseMesher::process(Mesh& mesh, bool compress) const
{
    process(mesh, compress, "mesh");
}

void StaircaseMesher::process(Mesh& mesh, bool compress, const std::string& label) const
{
    const std::string prefix = label.empty() ? std::string() : label + ".";
    const auto groupNames = getGroupNames(mesh.groups);
    const auto slicingGrid{ buildSlicingGrid(originalGrid_, enlargedGrid_) };
    if (mesh.countElems() == 0) {
        // mesh.grid = slicingGrid;
        return;
    }

    log("Processing " + label + " groups: " + describeGroups(mesh.groups) + ".", 0);

    auto dimensions = getHighestDimensionByGroup(mesh);
    auto phaseStart = PhaseClock::now();

    mesh.grid = slicingGrid;
    mesh = Slicer{ mesh, dimensions }.getMesh();
    addTiming(prefix + "slicing", "Slicing.", elapsedSeconds(phaseStart));
    
    logNumberOfTriangles(countMeshElementsIf(mesh, isTriangle));

    phaseStart = PhaseClock::now();
    mesh = Collapser(mesh, opts_.decimalPlacesInCollapser, dimensions).getMesh();
    addTiming(prefix + "collapsing", "Collapsing.", elapsedSeconds(phaseStart));

    logNumberOfTriangles(countMeshElementsIf(mesh, isTriangle));
    
    phaseStart = PhaseClock::now();
    mesh = Staircaser(mesh).getMesh();
    addTiming(prefix + "staircasing", "Staircasing.", elapsedSeconds(phaseStart));

    logNumberOfQuads(countMeshElementsIf(mesh, isQuad));
    logNumberOfLines(countMeshElementsIf(mesh, isLine));

    phaseStart = PhaseClock::now();
    RedundancyCleaner::removeOverlappedElementsByDimension(mesh, dimensions);
    addTiming(prefix + "removeOverlapped", "Removing repeated and overlapping elements.", elapsedSeconds(phaseStart));

    logNumberOfQuads(countMeshElementsIf(mesh, isQuad));
    logNumberOfLines(countMeshElementsIf(mesh, isLine));

    if (compress) {
        phaseStart = PhaseClock::now();
        std::size_t beforeQuads = countMeshElementsIf(mesh, isQuad);
        std::size_t merged = Compressor::compressSurfacesInMesh(mesh);
        std::size_t afterQuads = countMeshElementsIf(mesh, isQuad);
        addTiming(prefix + "compressSurfaces", "Compressing surfaces.", elapsedSeconds(phaseStart));
        log("Compressed " + std::to_string(beforeQuads) + 
            " -> " + std::to_string(afterQuads) + 
            " quads (merged " + std::to_string(merged) + " surfaces)", 1);
        
        phaseStart = PhaseClock::now();
        std::size_t beforeLines = countMeshElementsIf(mesh, isLine);
        merged = Compressor::compressLinesInMesh(mesh, dimensions);
        std::size_t afterLines = countMeshElementsIf(mesh, isLine);
        addTiming(prefix + "compressLines", "Compressing lines.", elapsedSeconds(phaseStart));
        log("Compressed " + std::to_string(beforeLines) + 
            " -> " + std::to_string(afterLines) + 
            " lines (merged " + std::to_string(merged) + " segments)", 1);
    }
    
    phaseStart = PhaseClock::now();
    reduceGrid(mesh, originalGrid_);
    utils::meshTools::convertToAbsoluteCoordinates(mesh);
    addTiming(prefix + "reduceGridAndToAbsolute", "Recovering original grid size.", elapsedSeconds(phaseStart));
    
    logNumberOfQuads(countMeshElementsIf(mesh, isQuad));
    logNumberOfLines(countMeshElementsIf(mesh, isLine));

    copyGroupNames(mesh, groupNames);

}


Mesh StaircaseMesher::mesh() const
{
    return surfaceMesh_;
}

}
