#include "gtest/gtest.h"
#include "MeshFixtures.h"
#include "Snapper.h"
#include "Slicer.h"
#include "Smoother.h"
#include "utils/Tools.h"
#include "utils/Geometry.h"
#include "utils/MeshTools.h"

#include <algorithm>
#include <array>


#if APP_LOADED
    #include "app/vtkIO.h"
#endif

using namespace meshlib;
using namespace core;
using namespace utils;
using namespace meshFixtures;

class SnapperTest : public ::testing::Test {
protected:
};

TEST_F(SnapperTest, similar_results_for_each_plane)
{
    SnapperOptions opts;
    opts.edgePoints = 7;
    opts.forbiddenLength = 0.1;

    for (auto z: {0.0, 1.0}) {

        Mesh m;
        m.grid = buildUnitLengthGrid(1.0);
        m.coordinates = {
            Relative({0.80, 1.00, z}),
            Relative({1.00, 1.00, z}),
            Relative({0.80, 0.00, z}),
            Relative({1.00, 0.00, z})
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 2}),
            Element({2, 1, 3})
        };
                
        auto res = Snapper(m, opts).getMesh();
        EXPECT_EQ(res.coordinates, m.coordinates);

    }
}

TEST_F(SnapperTest, edgeSnapsDoNotPreferExistingCoordinates)
{
    const auto snappedPoint = [](double position, const Coordinates& existing) {
        Mesh mesh;
        mesh.grid = Grid{
            std::vector<double>{ 0.0, 3.0, 5.0 },
            std::vector<double>{ 0.0, 1.0 },
            std::vector<double>{ 0.0, 1.0 }
        };
        mesh.coordinates = { Relative({ position, 0.0, 0.0 }) };
        mesh.coordinates.insert(
            mesh.coordinates.end(), existing.begin(), existing.end());
        mesh.groups = { Group() };
        for (CoordinateId i = 0; i < mesh.coordinates.size(); ++i) {
            mesh.groups[0].elements.emplace_back(
                std::vector<CoordinateId>{ i }, Element::Type::Node);
        }

        SnapperOptions options;
        options.edgePoints = 3;
        const Mesh result = Snapper(mesh, options).getMesh();
        return result.coordinates[result.groups[0].elements[0].vertices[0]];
    };

    const Coordinate first({ 1.0, 0.0, 0.0 });
    const Coordinate second({ 1.25, 0.0, 0.0 });
    EXPECT_EQ(snappedPoint(1.125, { second }), first);
    EXPECT_EQ(snappedPoint(1.125, {}), first);
    EXPECT_EQ(snappedPoint(1.125, { first, second }), first);
    EXPECT_EQ(snappedPoint(1.0625, { second }), first);
}

TEST_F(SnapperTest, snappedCoordinatePrefersMeshCoordinate)
{
    SnapperOptions options;
    options.edgePoints = 7;
    options.forbiddenLength = 0.1;

    for (auto i = 1; i < 10; i++) {
        const auto diagonal = 0.1*i;
        auto mesh = buildLShapedMesh(diagonal);
        Coordinate targetSnappedCoordinate({ 0.0, 0.0, 0.0 });
        if (diagonal < 0.5) {
            targetSnappedCoordinate[0] = diagonal;
        } else {
            targetSnappedCoordinate[0] = 1.0;
            targetSnappedCoordinate[1] = diagonal;
        }
        const Mesh result = Snapper(mesh, options).getMesh();
        for (int ax : {0, 1, 2}){
            EXPECT_TRUE(std::abs(result.coordinates[result.groups[0].elements[0].vertices[0]][ax] - targetSnappedCoordinate[ax]) < 1e-5);
        }
    }
}

TEST_F(SnapperTest, interiorSnapsPreferPreviouslySnappedCoordinates)
{
    const auto snappedPoint = [](const Coordinates& coordinates, CoordinateId target) {
        Mesh mesh;
        mesh.grid = Grid{
            std::vector<double>{ 0.0, 1.0 },
            std::vector<double>{ 0.0, 1.0 },
            std::vector<double>{ 0.0, 1.0 }
        };
        mesh.coordinates = coordinates;
        mesh.groups = { Group() };
        for (CoordinateId i = 0; i < coordinates.size(); ++i) {
            mesh.groups[0].elements.emplace_back(
                std::vector<CoordinateId>{ i }, Element::Type::Node);
        }

        const Mesh result = Snapper(mesh).getMesh();
        return result.coordinates[result.groups[0].elements[target].vertices[0]];
    };

    const Coordinate midpoint({ 0.5, 0.5, 0.5 });
    const Coordinate nearUpperCorner({ 0.875, 0.875, 0.875 });
    const Coordinate lowerCorner({ 0.0, 0.0, 0.0 });
    const Coordinate upperCorner({ 1.0, 1.0, 1.0 });
    EXPECT_EQ(snappedPoint({ nearUpperCorner, midpoint }, 0), upperCorner);
    EXPECT_EQ(snappedPoint({ midpoint, nearUpperCorner }, 0), lowerCorner);
}

TEST_F(SnapperTest, snapsAcrossSharedCellEdgeConsistently)
{
    Mesh mesh;
    mesh.grid = Grid{
        std::vector<double>{ 0.0, 1.0, 2.0 },
        std::vector<double>{ 0.0, 1.0 },
        std::vector<double>{ 0.0, 1.0 }
    };
    mesh.coordinates = {
        Relative({ 1.0, 0.05, 0.0 }), // On the edge shared by cells 0 and 1.
        Relative({ 0.8, 0.4, 0.0 }), // Inside the left cell.
        Relative({ 1.0, 0.9, 0.0 }), // On the edge shared by cells 0 and 1.
        Relative({ 0.2, 0.4, 0.0 })  // Inside the left cell.
    };
    mesh.groups = { Group("surface", {
        Element({0, 1}, Element::Type::Line),
        Element({1, 2}, Element::Type::Line),
        Element({1, 3}, Element::Type::Line)
    }) };

    SnapperOptions options;
    options.edgePoints = 3;
    options.forbiddenLength = 0.0;

    const Mesh result = Snapper(mesh, options).getMesh();

    const auto hasCoordinateNear = [&](const Coordinate& expected) {
        return std::any_of(
            result.coordinates.begin(), result.coordinates.end(),
            [&](const Coordinate& coordinate) {
                return (coordinate - expected).norm() < 1e-9;
            });
    };

    EXPECT_TRUE(hasCoordinateNear(Coordinate({ 1.0, 0.0, 0.0 })));
    EXPECT_FALSE(hasCoordinateNear(Coordinate({ 1.0, 0.5, 0.0 })));
}

TEST_F(SnapperTest, rejectsSnapsThatInvertIncidentTriangles)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.328, 0.499, 0.0}),
        Relative({0.206, 0.935, 0.0}),
        Relative({0.355, 0.190, 0.0}),
        Relative({0.466, 0.718, 0.0}),
    };
    mesh.groups = {Group("surface", {
        Element({0, 1, 2}),
        Element({1, 0, 3}),
    })};
    SnapperOptions options;
    options.edgePoints = 4;
    options.forbiddenLength = 0.25;

    const Snapper snapper(mesh, options);
    const Mesh result = snapper.getMesh();

    ASSERT_EQ(result.groups.size(), 1);
    ASSERT_EQ(result.groups[0].elements.size(), 2);
    for (ElementId elementId = 0; elementId < 2; ++elementId) {
        const Coordinate originalNormal = Geometry::normal(
            Geometry::asTriV(mesh.groups[0].elements[elementId], mesh.coordinates));
        const Coordinate resultNormal = Geometry::normal(
            Geometry::asTriV(
                result.groups[0].elements[elementId], result.coordinates));
        EXPECT_GT(originalNormal * resultNormal, 0.0);
    }
    EXPECT_NO_THROW(meshTools::checkNoOverlaps(result));
    EXPECT_FALSE(hasInvalidSurfaceAdjacency(result));
    EXPECT_EQ(
        snapper.getCellsToStaircase(),
        std::set<Cell>({Cell({0, 0, 0})}));
}

namespace {

// Same fixture as rejectsSnapsThatInvertIncidentTriangles: snapping vertex 0
// from (0.328, 0.499) to the cell edge point (0, 0.45) flips the normal of
// triangle {0, 1, 2} and breaks its orientation against triangle {1, 0, 3}.
const Coordinate invertingVertexOriginal({0.328, 0.499, 0.0});
const Coordinate invertingVertexSnapped({0.0, 0.45, 0.0});

Mesh buildSnapInvertingPair(const std::string& groupName)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        invertingVertexOriginal,
        Relative({0.206, 0.935, 0.0}),
        Relative({0.355, 0.190, 0.0}),
        Relative({0.466, 0.718, 0.0}),
    };
    mesh.groups = {Group(groupName, {
        Element({0, 1, 2}),
        Element({1, 0, 3}),
    })};
    return mesh;
}

bool groupUsesCoordinate(
    const Mesh& mesh, GroupId groupId, const Coordinate& position)
{
    for (const Element& element : mesh.groups[groupId].elements) {
        for (CoordinateId vertex : element.vertices) {
            if ((mesh.coordinates[vertex] - position).norm() < 1e-9) {
                return true;
            }
        }
    }
    return false;
}

SnapperOptions invertingPairOptions()
{
    SnapperOptions options;
    options.edgePoints = 4;
    options.forbiddenLength = 0.25;
    return options;
}

} // namespace

TEST_F(SnapperTest, volumeGroupKeepsSnapsThatInvertIncidentTriangles)
{
    const Mesh mesh = buildSnapInvertingPair("volume");

    const Snapper surfaceSnapper(mesh, invertingPairOptions());
    EXPECT_EQ(
        surfaceSnapper.getCellsToStaircase(),
        std::set<Cell>({Cell({0, 0, 0})}));
    EXPECT_TRUE(groupUsesCoordinate(
        surfaceSnapper.getMesh(), 0, invertingVertexOriginal));
    EXPECT_FALSE(groupUsesCoordinate(
        surfaceSnapper.getMesh(), 0, invertingVertexSnapped));

    SnapperOptions volumeOptions = invertingPairOptions();
    volumeOptions.volumeGroups = {0};
    const Snapper volumeSnapper(mesh, volumeOptions);
    const Mesh volumeResult = volumeSnapper.getMesh();
    EXPECT_TRUE(volumeSnapper.getCellsToStaircase().empty());
    EXPECT_FALSE(groupUsesCoordinate(volumeResult, 0, invertingVertexOriginal));
    EXPECT_TRUE(groupUsesCoordinate(volumeResult, 0, invertingVertexSnapped));
    ASSERT_EQ(2, volumeResult.groups[0].elements.size());
    const Coordinate originalNormal = Geometry::normal(
        Geometry::asTriV(mesh.groups[0].elements[0], mesh.coordinates));
    const Coordinate snappedNormal = Geometry::normal(Geometry::asTriV(
        volumeResult.groups[0].elements[0], volumeResult.coordinates));
    EXPECT_LT(originalNormal * snappedNormal, 0.0);
}

TEST_F(SnapperTest, volumeGroupRelaxationDoesNotAffectSurfaceGroups)
{
    // Group 0 is a surface and group 1 a volume with identical geometry.
    // Only the volume group may keep the inverting snap.
    Mesh mesh = buildSnapInvertingPair("surface");
    const Mesh volumeCopy = buildSnapInvertingPair("volume");
    const CoordinateId offset = mesh.coordinates.size();
    mesh.coordinates.insert(
        mesh.coordinates.end(),
        volumeCopy.coordinates.begin(), volumeCopy.coordinates.end());
    Group volumeGroup = volumeCopy.groups[0];
    for (Element& element : volumeGroup.elements) {
        for (CoordinateId& vertex : element.vertices) {
            vertex += offset;
        }
    }
    mesh.groups.push_back(volumeGroup);

    SnapperOptions options = invertingPairOptions();
    options.volumeGroups = {1};
    const Snapper snapper(mesh, options);
    const Mesh result = snapper.getMesh();

    EXPECT_EQ(
        snapper.getCellsToStaircase(),
        std::set<Cell>({Cell({0, 0, 0})}));
    EXPECT_TRUE(groupUsesCoordinate(result, 0, invertingVertexOriginal));
    EXPECT_FALSE(groupUsesCoordinate(result, 0, invertingVertexSnapped));
    EXPECT_FALSE(groupUsesCoordinate(result, 1, invertingVertexOriginal));
    EXPECT_TRUE(groupUsesCoordinate(result, 1, invertingVertexSnapped));
}

namespace {

// With forbiddenLength = 0.25 and edgePoints = 4 the surface solver points
// along a cell edge are {0, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 1}. Volumes
// continue the 0.1 lattice into the end segments: {0.05, 0.15, 0.85, 0.95}.
SnapperOptions endSegmentOptions()
{
    SnapperOptions options;
    options.edgePoints = 4;
    options.forbiddenLength = 0.25;
    return options;
}

// Snaps a node placed at (x, 0, 0) on a cell edge. Group 0 is a surface and
// group 1 a volume (if declared), each owning its own copy of the node.
std::pair<double, double> snapOnCellEdge(double x, bool declareVolume)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = { Relative({ x, 0.0, 0.0 }), Relative({ x, 0.0, 0.0 }) };
    mesh.groups = {
        Group("surface", { Element({ 0 }, Element::Type::Node) }),
        Group("volume", { Element({ 1 }, Element::Type::Node) }),
    };
    SnapperOptions options = endSegmentOptions();
    if (declareVolume) {
        options.volumeGroups = { 1 };
    }
    const Mesh result = Snapper(mesh, options).getMesh();
    const auto snappedX = [&](GroupId g) {
        return result.coordinates[result.groups[g].elements[0].vertices[0]][X];
    };
    return { snappedX(0), snappedX(1) };
}

bool isInForbiddenEndSegment(double x)
{
    return (x > 1e-9 && x < 0.25 - 1e-9) || (x > 0.75 + 1e-9 && x < 1.0 - 1e-9);
}

} // namespace

TEST_F(SnapperTest, volumeGroupSnapsInsideForbiddenEndSegments)
{
    // {position, expected surface snap, expected volume snap}
    const std::vector<std::array<double, 3>> cases = {
        { 0.07, 0.00, 0.05 },
        { 0.16, 0.25, 0.15 },
        { 0.36, 0.35, 0.35 }, // Inner points are unchanged.
        { 0.88, 1.00, 0.85 },
        { 0.97, 1.00, 0.95 },
        // Closer than half a step to a corner: volumes snap to the corner
        // instead of creating a degenerate edge segment.
        { 0.02, 0.00, 0.00 },
        { 0.99, 1.00, 1.00 },
    };
    for (const auto& [position, expectedSurface, expectedVolume] : cases) {
        SCOPED_TRACE("position=" + std::to_string(position));
        const auto [surfaceX, volumeX] = snapOnCellEdge(position, true);
        EXPECT_NEAR(expectedSurface, surfaceX, 1e-9);
        EXPECT_NEAR(expectedVolume, volumeX, 1e-9);
    }
}

TEST_F(SnapperTest, surfaceKeepsForbiddenEndSegmentsWithoutVolumeGroups)
{
    // Without declared volumes, both groups keep the surface restriction.
    for (const double position : { 0.07, 0.16, 0.88, 0.97 }) {
        SCOPED_TRACE("position=" + std::to_string(position));
        const auto [first, second] = snapOnCellEdge(position, false);
        EXPECT_FALSE(isInForbiddenEndSegment(first)) << first;
        EXPECT_FALSE(isInForbiddenEndSegment(second)) << second;
        EXPECT_NEAR(first, second, 1e-9);
    }
}

TEST_F(SnapperTest, coordinateSharedWithSurfaceKeepsSurfaceRestriction)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = { Relative({ 0.16, 0.0, 0.0 }) };
    mesh.groups = {
        Group("surface", { Element({ 0 }, Element::Type::Node) }),
        Group("volume", { Element({ 0 }, Element::Type::Node) }),
    };
    SnapperOptions options = endSegmentOptions();
    options.volumeGroups = { 1 };

    const Mesh result = Snapper(mesh, options).getMesh();

    for (GroupId g : { 0, 1 }) {
        EXPECT_NEAR(0.25,
            result.coordinates[result.groups[g].elements[0].vertices[0]][X],
            1e-9);
    }
}

TEST_F(SnapperTest, surfaceInteriorPointsDoNotReuseVolumeOnlySnaps)
{
    // A volume coordinate on the cell edge snaps to (0.15, 0, 0), which is
    // forbidden for surfaces. A nearby interior surface point must not reuse
    // it, while an interior volume point at the same place may.
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({ 0.16, 0.00, 0.00 }), // Volume, on cell edge.
        Relative({ 0.18, 0.02, 0.02 }), // Surface, cell interior.
        Relative({ 0.18, 0.02, 0.02 }), // Volume, cell interior.
    };
    mesh.groups = {
        Group("surface", { Element({ 1 }, Element::Type::Node) }),
        Group("volume", { Element({ 0 }, Element::Type::Node) }),
        Group("volumeInterior", { Element({ 2 }, Element::Type::Node) }),
    };
    SnapperOptions options = endSegmentOptions();
    options.volumeGroups = { 1, 2 };

    const Mesh result = Snapper(mesh, options).getMesh();

    const auto snapped = [&](GroupId g) {
        return result.coordinates[result.groups[g].elements[0].vertices[0]];
    };
    EXPECT_LT((snapped(0) - Coordinate({ 0.25, 0.0, 0.0 })).norm(), 1e-9);
    EXPECT_LT((snapped(1) - Coordinate({ 0.15, 0.0, 0.0 })).norm(), 1e-9);
    EXPECT_LT((snapped(2) - Coordinate({ 0.15, 0.0, 0.0 })).norm(), 1e-9);
}

TEST_F(SnapperTest, acceptsForbiddenLengthBoundaryValues)
{
    for (const double forbiddenLength : {0.0, 0.5}) {
        SnapperOptions options;
        options.forbiddenLength = forbiddenLength;
        EXPECT_NO_THROW(Snapper(buildPlane45Mesh(1.0), options));
    }
}

TEST_F(SnapperTest, rejectsInvalidForbiddenLength)
{
    for (const double forbiddenLength : {-0.1, 0.6}) {
        SnapperOptions options;
        options.forbiddenLength = forbiddenLength;
        EXPECT_THROW(Snapper(buildPlane45Mesh(1.0), options), std::logic_error);
    }
}


#if APP_LOADED

TEST_F(SnapperTest, preserves_topological_closedness_for_sphere)
{
    auto m = vtkIO::readInputMesh("testData/cases/sphere/sphere.stl");
    for (auto x: {X,Y,Z}) {
        m.grid[x] = utils::GridTools::linspace(-50.0, 50.0, 26); 
    }

    auto slicedMesh = Slicer{m}.getMesh();
    
	SmootherOptions smootherOpts;
    smootherOpts.featureDetectionAngle = 30;
    smootherOpts.contourAlignmentAngle = 0;
	auto smoothedMesh = Smoother{slicedMesh}.getMesh();

    SnapperOptions snapperOpts;
    snapperOpts.edgePoints = 3;
    snapperOpts.forbiddenLength = 0.3;
    auto snappedMesh = Snapper{smoothedMesh}.getMesh();

    EXPECT_TRUE(meshTools::isAClosedTopology(m.groups[0].elements));
    EXPECT_TRUE(meshTools::isAClosedTopology(slicedMesh.groups[0].elements));
    EXPECT_TRUE(meshTools::isAClosedTopology(smoothedMesh.groups[0].elements));
    EXPECT_TRUE(meshTools::isAClosedTopology(snappedMesh.groups[0].elements));

    // //For debugging.
	// meshTools::convertToAbsoluteCoordinates(slicedMesh);
	// vtkIO::exportMeshToVTU("testData/cases/sphere/sphere.sliced.vtk", slicedMesh);

	// auto contourMesh = meshTools::buildMeshFromContours(slicedMesh);
	// vtkIO::exportMeshToVTU("testData/cases/sphere/sphere.contour.vtk", contourMesh);
}

# endif

// TEST_F(SnapperTest, triangles_convert_to_lines)
// {
//     SnapperOptions opts;
//     opts.edgePoints = 0;
//     opts.forbiddenLength = 0.5;
   
//     Mesh m;
//     m.grid = buildUnitLengthGrid(1.0);
//     m.coordinates = {
//         Relative({0.0, 0.0, 0.0}),
//         Relative({0.5, 0.0, 0.0}),
//         Relative({1.0, 0.0, 0.0})
//     };
//     m.groups = { Group() };
//     m.groups[0].elements = {
//         Element({0, 1, 2}),
//     };
                
//     auto res = Snapper(m, opts).getMesh();
    
//     Relatives expectedCoords = {Relative({0.0, 0.0, 0.0}), Relative({1.0, 0.0, 0.0})};
//     Element expectedElement({0, 1}, Element::Type::Line);    
    
//     EXPECT_EQ(expectedCoords, res.coordinates);
//     ASSERT_EQ(1, res.groups.size());
//     ASSERT_EQ(1, res.groups[0].elements.size());
//     EXPECT_EQ(expectedElement, res.groups[0].elements[0]);
// }

// TEST_F(SnapperTest, triangles_convert_to_nodes)
// {
//     SnapperOptions opts;
//     opts.edgePoints = 0;
//     opts.forbiddenLength = 0.5;
   
//     Mesh m;
//     m.grid = buildUnitLengthGrid(1.0);
//     m.coordinates = {
//         Relative({0.0, 0.0, 0.0}),
//         Relative({0.1, 0.0, 0.0}),
//         Relative({0.2, 0.0, 0.0})
//     };
//     m.groups = { Group() };
//     m.groups[0].elements = {
//         Element({0, 1, 2}),
//     };
                
//     auto res = Snapper(m, opts).getMesh();
    
//     Relatives expectedCoords = {Relative({0.0, 0.0, 0.0})};
//     Element expectedElement({0}, Element::Type::Node);    
    
//     EXPECT_EQ(expectedCoords, res.coordinates);
//     ASSERT_EQ(1, res.groups.size());
//     ASSERT_EQ(1, res.groups[0].elements.size());
//     EXPECT_EQ(expectedElement, res.groups[0].elements[0]);
// }
