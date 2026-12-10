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
#include <limits>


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

// With forbiddenLength = 0.25 and edgePoints = 4 the surface solver points
// along a cell edge are {0, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 1}. Volumes
// continue the 0.1 lattice into the end segments covered by the volume:
// {0.05, 0.15} next to the corner at 0 and {0.85, 0.95} next to the one at 1.
SnapperOptions endSegmentOptions()
{
    SnapperOptions options;
    options.edgePoints = 4;
    options.forbiddenLength = 0.25;
    return options;
}

// Closed box [xIni, xEnd] x [0, 1] x [0, 1] with outward facing triangles.
// The faces x = xIni and x = xEnd hold vertices on the cell edges with
// y, z in {0, 1}, which is where the end segment snaps happen.
Mesh buildBoxShell(double xIni, double xEnd)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({ xIni, 0.0, 0.0 }),
        Relative({ xIni, 1.0, 0.0 }),
        Relative({ xIni, 1.0, 1.0 }),
        Relative({ xIni, 0.0, 1.0 }),
        Relative({ xEnd, 0.0, 0.0 }),
        Relative({ xEnd, 1.0, 0.0 }),
        Relative({ xEnd, 1.0, 1.0 }),
        Relative({ xEnd, 0.0, 1.0 }),
    };
    mesh.groups = { Group("volume", {
        Element({ 0, 3, 2 }), Element({ 0, 2, 1 }),
        Element({ 4, 5, 6 }), Element({ 4, 6, 7 }),
        Element({ 0, 4, 7 }), Element({ 0, 7, 3 }),
        Element({ 1, 2, 6 }), Element({ 1, 6, 5 }),
        Element({ 0, 1, 5 }), Element({ 0, 5, 4 }),
        Element({ 3, 7, 6 }), Element({ 3, 6, 2 }),
    }) };
    return mesh;
}

std::pair<double, double> groupXRange(const Mesh& mesh, GroupId groupId)
{
    std::pair<double, double> range{
        std::numeric_limits<double>::max(),
        -std::numeric_limits<double>::max() };
    for (const Element& element : mesh.groups[groupId].elements) {
        for (CoordinateId vertex : element.vertices) {
            range.first = std::min(range.first, mesh.coordinates[vertex][X]);
            range.second = std::max(range.second, mesh.coordinates[vertex][X]);
        }
    }
    return range;
}

Coordinate snappedNode(const Mesh& mesh, GroupId groupId)
{
    return mesh.coordinates[mesh.groups[groupId].elements[0].vertices[0]];
}

} // namespace

TEST_F(SnapperTest, volumeGroupSnapsInsideEndSegmentsOnlyTowardsTheVolume)
{
    struct Case
    {
        double xIni;
        double xEnd;
        std::pair<double, double> expectedSurface;
        std::pair<double, double> expectedVolume;
    };
    const std::vector<Case> cases = {
        // The corner at x = 0 is covered by the volume, so the x = 0.13 face
        // may use the end segment points {0.05, 0.15}; 0.15 is the nearest.
        { 0.00, 0.13, { 0.00, 0.25 }, { 0.00, 0.15 } },
        // The corner at x = 1 is covered by the volume, so the x = 0.87 face
        // may use the end segment points {0.85, 0.95}; 0.85 is the nearest.
        { 0.87, 1.00, { 0.75, 1.00 }, { 0.85, 1.00 } },
        // The corner at x = 1 is not covered by the volume: snapping the
        // x = 0.87 face to 0.85 or 0.95 would leave a PEC-free segment
        // shorter than forbiddenLength.
        { 0.00, 0.87, { 0.00, 0.75 }, { 0.00, 0.75 } },
        // Same on the other side: the corner at x = 0 is not covered.
        { 0.13, 1.00, { 0.25, 1.00 }, { 0.25, 1.00 } },
    };
    for (const Case& c : cases) {
        const std::string trace = "box [" + std::to_string(c.xIni) + ", "
            + std::to_string(c.xEnd) + "]";
        const Mesh box = buildBoxShell(c.xIni, c.xEnd);

        {
            SCOPED_TRACE(trace + " as surface");
            const std::pair<double, double> surface =
                groupXRange(Snapper(box, endSegmentOptions()).getMesh(), 0);
            EXPECT_NEAR(c.expectedSurface.first, surface.first, 1e-9);
            EXPECT_NEAR(c.expectedSurface.second, surface.second, 1e-9);
        }
        {
            SCOPED_TRACE(trace + " as volume");
            SnapperOptions options = endSegmentOptions();
            options.volumeGroups = { 0 };
            const std::pair<double, double> volume =
                groupXRange(Snapper(box, options).getMesh(), 0);
            EXPECT_NEAR(c.expectedVolume.first, volume.first, 1e-9);
            EXPECT_NEAR(c.expectedVolume.second, volume.second, 1e-9);
        }
    }
}

TEST_F(SnapperTest, faceSharedWithSurfaceKeepsSurfaceRestriction)
{
    // The x = 0.13 face of a box whose corner at x = 0 is covered by the
    // volume may use the end segment point 0.15. Coordinates also used by a
    // surface keep the surface restriction.
    Mesh mesh = buildBoxShell(0.0, 0.13);
    mesh.groups.push_back(Group("surface", {
        Element({ 4 }, Element::Type::Node),
        Element({ 5 }, Element::Type::Node),
        Element({ 6 }, Element::Type::Node),
        Element({ 7 }, Element::Type::Node),
    }));
    SnapperOptions options = endSegmentOptions();
    options.volumeGroups = { 0 };

    const std::pair<double, double> range =
        groupXRange(Snapper(mesh, options).getMesh(), 0);

    EXPECT_NEAR(0.00, range.first, 1e-9);
    EXPECT_NEAR(0.25, range.second, 1e-9);
}

TEST_F(SnapperTest, surfaceInteriorPointsDoNotReuseVolumeOnlySnaps)
{
    // The x = 0.13 face of the box snaps to (0.15, 0, 0), which is forbidden
    // for surfaces. An interior surface point must not reuse that position,
    // while an interior volume point at the same place may.
    Mesh mesh = buildBoxShell(0.0, 0.13);
    mesh.coordinates.push_back(Relative({ 0.16, 0.02, 0.02 }));
    mesh.coordinates.push_back(Relative({ 0.16, 0.02, 0.02 }));
    mesh.groups.push_back(
        Group("surface", { Element({ 8 }, Element::Type::Node) }));
    mesh.groups.push_back(
        Group("volumeInterior", { Element({ 9 }, Element::Type::Node) }));
    SnapperOptions options = endSegmentOptions();
    options.volumeGroups = { 0, 2 };

    const Mesh result = Snapper(mesh, options).getMesh();

    EXPECT_NEAR(0.15, groupXRange(result, 0).second, 1e-9);
    EXPECT_LT(
        (snappedNode(result, 1) - Coordinate({ 0.25, 0.0, 0.0 })).norm(),
        1e-9);
    EXPECT_LT(
        (snappedNode(result, 2) - Coordinate({ 0.15, 0.0, 0.0 })).norm(),
        1e-9);
}

TEST_F(SnapperTest, conflictingVolumeNormalsKeepSurfaceRestriction)
{
    // Two volume triangles meeting at a coordinate on the cell edge with
    // opposite normals along x. The covered side cannot be told from them, so
    // the coordinate keeps the surface restriction.
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({ 0.13, 0.0, 0.0 }),
        Relative({ 0.90, 0.4, 0.4 }),
        Relative({ 0.90, 0.0, 0.4 }),
        Relative({ 0.90, 0.4, 0.0 }),
    };
    mesh.groups = { Group("volume", {
        Element({ 0, 1, 2 }),
        Element({ 0, 1, 3 }),
    }) };
    SnapperOptions options = endSegmentOptions();
    options.volumeGroups = { 0 };

    const Mesh result = Snapper(mesh, options).getMesh();

    ASSERT_FALSE(result.groups[0].elements.empty());
    EXPECT_NEAR(0.25, snappedNode(result, 0)[X], 1e-9);
}

TEST_F(SnapperTest, volumeWithoutIncidentTrianglesKeepsSurfaceRestriction)
{
    // Without volume triangles the covered side of the edge cannot be told,
    // so the coordinate keeps the surface restriction.
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = { Relative({ 0.16, 0.0, 0.0 }) };
    mesh.groups = { Group("volume", { Element({ 0 }, Element::Type::Node) }) };
    SnapperOptions options = endSegmentOptions();
    options.volumeGroups = { 0 };

    const Mesh result = Snapper(mesh, options).getMesh();

    EXPECT_NEAR(0.25, snappedNode(result, 0)[X], 1e-9);
}

TEST_F(SnapperTest, volumeVertexOnCellFaceKeepsSurfaceRestriction)
{
    // A vertex on the z = 0 cell face is snapped onto a cell edge, but which
    // edge, and so which side of it is covered, is only known after snapping.
    // It keeps the surface solver points: the end segment point (1, 0.05, 0)
    // is nearer, but would leave a PEC-free segment shorter than
    // forbiddenLength if that end of the edge is not covered by the volume.
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = { Relative({ 0.96, 0.08, 0.0 }) };
    mesh.groups = { Group("volume", { Element({ 0 }, Element::Type::Node) }) };
    SnapperOptions options = endSegmentOptions();
    options.volumeGroups = { 0 };

    const Mesh result = Snapper(mesh, options).getMesh();

    EXPECT_LT(
        (snappedNode(result, 0) - Coordinate({ 1.0, 0.0, 0.0 })).norm(),
        1e-9);
}

TEST_F(SnapperTest, smoothContourArcInsideACellCollapsesOntoItsChord)
{
    // Regression test for issue #128. This is the cell where a circular hole
    // of radius 2.15 cells, centred at (2, -1), cuts a plate corner. The arc
    // enters the cell face through the bottom edge at x = 0.097 and leaves
    // through the right edge at y = 0.903, both next to a grid corner, and its
    // seven vertices in between lie strictly inside the face, far from every
    // snap point. They must not be spread over the cell edges one by one,
    // which would leave several vertices on the same edge: the arc collapses
    // onto the chord between the snapped entry and exit points.
    // The grid has two cells per axis so that the arc exits on an interior
    // grid line, as it does when the mesher slices on its enlarged grid.
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(0.5);
    mesh.coordinates = {
        Relative({0.0,        1.0,        0.0}),  // 0: plate corners
        Relative({0.0,        0.0,        0.0}),  // 1
        Relative({1.0,        1.0,        0.0}),  // 2
        Relative({0.09671337, 0.0,        0.0}),  // 3: arc entry, bottom edge
        Relative({0.13804538, 0.07500000, 0.0}),  // 4..10: arc inside the face
        Relative({0.23882310, 0.23318934, 0.0}),
        Relative({0.35300445, 0.38199336, 0.0}),
        Relative({0.47972042, 0.52027958, 0.0}),
        Relative({0.61800664, 0.64699555, 0.0}),
        Relative({0.76681066, 0.76117690, 0.0}),
        Relative({0.92500000, 0.86195462, 0.0}),
        Relative({1.0,        0.90328663, 0.0}),  // 11: arc exit, right edge
    };
    mesh.groups = { Group("plate", {
        Element({0, 1, 3}),
        Element({0, 3, 4}),
        Element({0, 4, 5}),
        Element({0, 5, 6}),
        Element({0, 6, 7}),
        Element({0, 7, 8}),
        Element({0, 8, 9}),
        Element({0, 9, 10}),
        Element({0, 10, 11}),
        Element({0, 11, 2}),
    }) };

    struct Case {
        double forbiddenLength;
        // Snapped arc entry and exit: grid corners when the snap points
        // reach them, otherwise the edge points closest to the arc.
        Coordinate entry;
        Coordinate exit;
        std::size_t numberOfTriangles;
    };
    const std::vector<Case> cases = {
        { 0.0, Coordinate({0.0, 0.0, 0.0}), Coordinate({1.0, 1.0, 0.0}), 1 },
        { 0.1, Coordinate({0.1, 0.0, 0.0}), Coordinate({1.0, 0.9, 0.0}), 3 },
    };
    for (const auto& c : cases) {
        SCOPED_TRACE("forbiddenLength=" + std::to_string(c.forbiddenLength));
        SnapperOptions options;
        options.edgePoints = 2;
        options.forbiddenLength = c.forbiddenLength;

        const Snapper snapper(mesh, options);
        const Mesh result = snapper.getMesh();

        ASSERT_EQ(result.groups.size(), 1);
        EXPECT_EQ(result.groups[0].elements.size(), c.numberOfTriangles);
        EXPECT_TRUE(snapper.getCellsToStaircase().empty());
        EXPECT_FALSE(hasInvalidSurfaceAdjacency(result));

        // Only the corners of the plate and the snapped entry and exit are
        // left. The Collapser rounds coordinates to four decimals.
        const std::vector<Coordinate> expected = {
            Coordinate({0.0, 1.0, 0.0}), Coordinate({0.0, 0.0, 0.0}),
            Coordinate({1.0, 1.0, 0.0}), c.entry, c.exit };
        for (const Coordinate& vertex : result.coordinates) {
            EXPECT_TRUE(std::any_of(
                expected.begin(), expected.end(), [&](const Coordinate& e) {
                    return (vertex - e).norm() < 2e-4;
                })) << "unexpected vertex " << vertex.str();
        }
        for (const Element& element : result.groups[0].elements) {
            EXPECT_GT(Geometry::normal(Geometry::asTriV(
                element, result.coordinates))[Z], 0.0);
        }
    }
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
