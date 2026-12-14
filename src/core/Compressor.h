#pragma once

#include "types/Mesh.h"
#include "utils/Types.h"

#include <set>
#include <vector>

namespace meshlib::core {

class Compressor {
public:
    // Compress only quad surfaces (4 vertices) that are coplanar and adjacent
    // Returns number of surfaces merged (original_count - compressed_count)
    static std::size_t compressSurfacesInMesh(Mesh& mesh);

    // Compress collinear line segments that are adjacent
    // Returns number of lines merged (original_count - compressed_count)
    static std::size_t compressLinesInMesh(Mesh& mesh, const std::vector<Element::Type> & dimensionPolicy = {});

    // Merge hexahedra that fill whole grid cells into fewer, larger boxes.
    // Coordinates must be relative, as for the other compressions. Only
    // hexahedra whose eight vertices are the corners of a box of grid cells,
    // in the usual hexahedron vertex order, are merged; any other element is
    // left untouched. Boxes of a group are merged when they have the same
    // cross-section along one axis and touch or overlap along it, so the
    // occupied cells never change. Groups are compressed independently.
    // Merged boxes reuse the vertex ids of the hexahedra they replace, so no
    // coordinates are added.
    // Returns number of hexahedra merged (original_count - compressed_count)
    static std::size_t compressVolumesInMesh(Mesh& mesh);

private:
    // Group surfaces by (grid_plane, sign, axis) and compress each group
    static std::vector<Element> compressSurfaces_(
        std::vector<Relative>& coords,
        std::vector<Element>& surfs);

    // Compress surfaces with same normal direction and sign
    static std::vector<Element> compressSurfacesWithSameNormal_(
        std::vector<Relative>& coords,
        const std::pair<Sign, Axis>& signDir,
        const std::vector<Element>& surfs);

    // Connected components of surfaces sharing edges, by ascending smallest id
    static std::vector<std::vector<ElementId>> connectedComponents_(
        const std::vector<Element>& surfaces);

    // Maximal rectangles covering connected coplanar surfaces
    static std::vector<PlaneSurface> maximalRectanglesOf_(
        const std::vector<Relative>& coords,
        const std::pair<Sign, Axis>& signDir,
        const std::vector<Element>& surfs);

    // Surfaces of the rectangles, reusing the coordinates of the surfaces
    static std::vector<Element> buildSurfacesFromRectangles_(
        std::vector<Relative>& coords,
        const std::pair<Sign, Axis>& signDir,
        const std::vector<Element>& surfs,
        const std::vector<PlaneSurface>& maximalRectangles);

    // Compress connected coplanar surfaces using contour detection
    static std::vector<Element> compressConnectedSurfaces_(
        std::vector<Relative>& coords,
        const std::pair<Sign, Axis>& signDir,
        const std::vector<Element>& surfs);

    // Group lines by (grid_line, sign, axis) and compress each group
    static std::vector<Element> compressLines_(
        const std::vector<Relative>& coords,
        const std::vector<Element>& lines);

    // Compress lines with same direction and sign
    static std::vector<Element> compressDirSignLines_(
        const std::vector<Relative>& coords,
        const std::pair<Sign, Axis>& signDir,
        const std::vector<Element>& lines);

    // Merge adjacent surfels into maximal rectangles
    static std::vector<PlaneSurface> compressSurfelsIntoMaximalRectangles_(
        const std::set<PlaneSurfel>& surfs);

    // Detect boundary contours of surfel set
    static std::vector<Contour> getContours_(const std::set<PlaneSurfel>& surfs);

    // Trace a single contour from starting edge
    static Contour getContourFromStartingEdge_(
        const PlaneLinel& from,
        const std::set<PlaneSurfel>& surfs,
        std::set<PlaneLinel>& visited);

    // Get edge of a surfel in given direction
    static PlaneLinel getSurfaceEdge_(
        const PlaneSurfel& surf,
        const CellDir& diff,
        const Axis& dir);

    // Find lines crossing between contours
    static std::array<std::vector<CrossLine>, 2> getCrossingLines_(
        const std::set<PlaneSurfel>& surfs,
        const std::vector<Contour>& contours);

    // Select the set of crossing lines with maximum count
    static std::array<std::vector<CrossLine>, 2> getMaxCompactedLines_(
        const std::array<std::vector<CrossLine>, 2>& cross);

    // Get linels between two points
    static std::set<PlaneLinel> getLinelsBetween_(
        const PlanePoint& ini,
        const PlanePoint& end);

    // Add linels at concave corners
    static void addConcaveLinels_(
        const std::set<PlaneSurfel>& surfs,
        const std::vector<Contour>& contours,
        std::set<PlaneLinel>& lines);
};

}
