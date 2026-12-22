#include "gtest/gtest.h"
#include "MeshFixtures.h"
#include "MeshTools.h"

#include "meshers/ConformalMesher.h"
#include "utils/Geometry.h"
#include "utils/GridTools.h"
#include "utils/MeshTools.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <utility>
#include <vector>

#if APP_LOADED
    #include "app/vtkIO.h"
#endif

namespace meshlib::meshers {
using namespace meshFixtures;
using namespace utils::meshTools;

namespace {

bool groupHasVertexWithX(const Mesh& mesh, double x)
{
    for (const Element& element : mesh.groups[0].elements) {
        for (CoordinateId vertex : element.vertices) {
            if (std::abs(mesh.coordinates[vertex][X] - x) < 1e-6) {
                return true;
            }
        }
    }
    return false;
}

bool hasMixedSurfaceAndLowerDimensionalElements(const Mesh& mesh)
{
    utils::GridTools gridTools(mesh.grid);
    for (const Group& group : mesh.groups) {
        const auto cellElements = gridTools.buildCellElemMap(
            group.elements, mesh.coordinates);
        for (const auto& [cell, elements] : cellElements) {
            const bool hasSurface = std::any_of(
                elements.begin(), elements.end(), [](const Element* element) {
                    return element->isTriangle() || element->isQuad();
                });
            const bool hasLowerDimensionalElement = std::any_of(
                elements.begin(), elements.end(), [](const Element* element) {
                    return element->isLine() || element->isNode();
                });
            if (hasSurface && hasLowerDimensionalElement) {
                return true;
            }
        }
    }
    return false;
}

std::set<std::pair<CellDir, CellDir>> occupiedCellColumns(const Mesh& mesh)
{
    utils::GridTools gridTools(mesh.grid);
    Mesh relative = mesh;
    relative.coordinates = gridTools.absoluteToRelative(mesh.coordinates);

    std::set<std::pair<CellDir, CellDir>> occupied;
    for (const Group& group : relative.groups) {
        for (const auto& entry :
             gridTools.buildCellElemMap(group.elements, relative.coordinates)) {
            occupied.emplace(entry.first[X], entry.first[Y]);
        }
    }
    return occupied;
}

bool isHalfTurnSymmetric(
    const std::set<std::pair<CellDir, CellDir>>& occupied,
    const Grid& grid)
{
    const Cell numCells = utils::GridTools(grid).numCells();
    std::set<std::pair<CellDir, CellDir>> mirrored;
    for (const auto& [x, y] : occupied) {
        mirrored.emplace(numCells[X] - 1 - x, numCells[Y] - 1 - y);
    }
    return occupied == mirrored;
}

bool hasSymmetricHoleCornerCoordinates(const Mesh& mesh)
{
    // The issue's plate has a circular hole of radius 21 centered at (50, 50).
    // Check the four corners where the hole meets the 45-degree diagonals.
    constexpr double cornerRegionRadius = 8.0;
    constexpr long long coordinateScale = 10000;
    const std::array<Coordinate, 4> holeCorners = {{
        Coordinate({ 35.0, 35.0, 0.0 }),
        Coordinate({ 65.0, 35.0, 0.0 }),
        Coordinate({ 35.0, 65.0, 0.0 }),
        Coordinate({ 65.0, 65.0, 0.0 })
    }};

    const auto key = [coordinateScale](const Coordinate& coordinate) {
        return std::make_pair(
            std::llround(coordinate[X] * coordinateScale),
            std::llround(coordinate[Y] * coordinateScale));
    };

    std::set<std::pair<long long, long long>> coordinates;
    for (const Coordinate& coordinate : mesh.coordinates) {
        coordinates.insert(key(coordinate));
    }

    for (const Coordinate& coordinate : mesh.coordinates) {
        const bool nearHoleCorner = std::any_of(
            holeCorners.begin(), holeCorners.end(),
            [&](const Coordinate& holeCorner) {
                return (coordinate - holeCorner).norm() <= cornerRegionRadius;
            });
        if (!nearHoleCorner) {
            continue;
        }

        const auto original = key(coordinate);
        const auto mirrored = std::make_pair(
            100 * coordinateScale - original.first,
            100 * coordinateScale - original.second);
        if (coordinates.count(mirrored) == 0) {
            return false;
        }
    }
    return true;
}

// Corners of the outline of a hole in a plate that lies in the z = 0 plane:
// the vertices where the boundary of the surface, leaving out the border of
// the plate, changes direction.
std::vector<Coordinate> holeOutlineCorners(const Mesh& mesh, double plateSide)
{
    using Point = std::pair<long long, long long>;
    constexpr double scale = 1e4;
    const auto toPoint = [&](const Coordinate& coordinate) {
        return Point{ std::llround(coordinate[X] * scale),
                      std::llround(coordinate[Y] * scale) };
    };
    const auto isOnPlateBorder = [&](const Point& first, const Point& second) {
        for (const long long border : { 0LL, std::llround(plateSide * scale) }) {
            if ((first.first == border && second.first == border)
                || (first.second == border && second.second == border)) {
                return true;
            }
        }
        return false;
    };

    std::map<std::pair<Point, Point>, int> uses;
    for (const Group& group : mesh.groups) {
        for (const Element& element : group.elements) {
            if (!element.isTriangle() && !element.isQuad()) {
                continue;
            }
            const std::size_t size = element.vertices.size();
            for (std::size_t k = 0; k < size; ++k) {
                const Point first = toPoint(mesh.coordinates[element.vertices[k]]);
                const Point second = toPoint(
                    mesh.coordinates[element.vertices[(k + 1) % size]]);
                if (first != second) {
                    ++uses[first < second ? std::make_pair(first, second)
                                          : std::make_pair(second, first)];
                }
            }
        }
    }

    std::map<Point, std::vector<Point>> neighbours;
    for (const auto& [edge, count] : uses) {
        if (count == 1 && !isOnPlateBorder(edge.first, edge.second)) {
            neighbours[edge.first].push_back(edge.second);
            neighbours[edge.second].push_back(edge.first);
        }
    }

    std::vector<Coordinate> corners;
    for (const auto& [vertex, adjacent] : neighbours) {
        bool isCorner = adjacent.size() != 2;
        if (!isCorner) {
            const double inX = double(vertex.first - adjacent[0].first);
            const double inY = double(vertex.second - adjacent[0].second);
            const double outX = double(adjacent[1].first - vertex.first);
            const double outY = double(adjacent[1].second - vertex.second);
            isCorner = std::abs(inX * outY - inY * outX)
                > 1e-4 * std::hypot(inX, inY) * std::hypot(outX, outY);
        }
        if (isCorner) {
            corners.push_back(Coordinate(
                { double(vertex.first) / scale, double(vertex.second) / scale, 0.0 }));
        }
    }
    return corners;
}

// True if the points are invariant under the eight symmetries of a square
// plate with the given side.
bool isInvariantUnderPlateSymmetries(
    const std::vector<Coordinate>& points, double plateSide)
{
    constexpr double tolerance = 1e-3;
    for (int swapAxes = 0; swapAxes < 2; ++swapAxes) {
        for (int flipX = 0; flipX < 2; ++flipX) {
            for (int flipY = 0; flipY < 2; ++flipY) {
                for (const Coordinate& point : points) {
                    double x = point[X];
                    double y = point[Y];
                    if (swapAxes) {
                        std::swap(x, y);
                    }
                    if (flipX) {
                        x = plateSide - x;
                    }
                    if (flipY) {
                        y = plateSide - y;
                    }
                    const bool found = std::any_of(
                        points.begin(), points.end(), [&](const Coordinate& other) {
                            return std::abs(other[X] - x) < tolerance
                                && std::abs(other[Y] - y) < tolerance;
                        });
                    if (!found) {
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

} // namespace

#if APP_LOADED
    using namespace vtkIO;
#endif

class ConformalMesherTest : public ::testing::Test {
protected:

#if APP_LOADED
    Mesh launchConformalMesher(const std::string& inputFilename, const Mesh& inputMesh)
    {
        ConformalMesherOptions opts;
        opts.snapperOptions.edgePoints = 3;
        opts.snapperOptions.forbiddenLength = 0.3;
        
        ConformalMesher mesher{inputMesh, opts};

        Mesh res = mesher.mesh();
    
        std::filesystem::path outputFolder = getFolder(inputFilename);
        auto basename = getBasename(inputFilename);
        exportMeshToVTU(outputFolder / (basename + ".tessellator.cmsh.vtk"), res);
        exportGridToVTU(outputFolder / (basename + ".tessellator.grid.vtk"), res.grid);

        return res;
    }
#endif
};

TEST_F(ConformalMesherTest, findsCellOccupiedByDifferentGroups)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(0.5);
    mesh.coordinates = {
        Relative({0.25, 0.25, 0.25}),
        Relative({0.75, 0.75, 0.75}),
        Relative({1.25, 0.25, 0.25})
    };
    mesh.groups = {
        Group("first", {Element({0}, Element::Type::Node)}),
        Group("second", {Element({1}, Element::Type::Node)}),
        Group("third", {Element({2}, Element::Type::Node)})
    };

    const auto result = ConformalMesher::cellsSharedByGroups(mesh);

    EXPECT_EQ(result, std::set<Cell>({Cell({0, 0, 0})}));
}

TEST_F(ConformalMesherTest, includesBothCellsWhenGroupsMeetOnCellFace)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(0.5);
    mesh.coordinates = {
        Relative({1.0, 0.25, 0.25}),
        Relative({1.0, 0.75, 0.75})
    };
    mesh.groups = {
        Group("first", {Element({0}, Element::Type::Node)}),
        Group("second", {Element({1}, Element::Type::Node)})
    };

    const auto result = ConformalMesher::cellsSharedByGroups(mesh);

    EXPECT_EQ(result, std::set<Cell>({Cell({0, 0, 0}), Cell({1, 0, 0})}));
}

TEST_F(ConformalMesherTest, ignoresSelectedGroupsWhenFindingSharedCells)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(0.5);
    mesh.coordinates = {
        Relative({0.25, 0.25, 0.25}),
        Relative({0.75, 0.75, 0.75}),
        Relative({1.25, 0.25, 0.25}),
        Relative({1.75, 0.75, 0.75})
    };
    mesh.groups = {
        Group("first", {Element({0}, Element::Type::Node)}),
        Group("ghost", {Element({1}, Element::Type::Node)}),
        Group("second", {Element({2}, Element::Type::Node)}),
        Group("third", {Element({3}, Element::Type::Node)})
    };

    const auto result = ConformalMesher::cellsSharedByGroups(mesh, {1});

    EXPECT_EQ(result, std::set<Cell>({Cell({1, 0, 0})}));
}

TEST_F(ConformalMesherTest, faceBoundSurfaceDoesNotShareCellsWithInteriorSurface)
{
    // Lower plate on the z=1 face and upper plate interior to cell (0,0,1)
    // must not be treated as shared (capacitor-style parallel plates).
    Mesh mesh;
    mesh.grid = utils::GridTools::buildCartesianGrid(0.0, 2.0, 3);
    mesh.coordinates = {
        Relative({0.0, 0.0, 1.0}),
        Relative({1.0, 0.0, 1.0}),
        Relative({1.0, 1.0, 1.0}),
        Relative({0.0, 1.0, 1.0}),
        Relative({0.0, 0.0, 1.6}),
        Relative({1.0, 0.0, 1.6}),
        Relative({1.0, 1.0, 1.6}),
        Relative({0.0, 1.0, 1.6})
    };
    mesh.groups = {
        Group("lower", {Element({0, 1, 2, 3}, Element::Type::Surface)}),
        Group("upper", {Element({4, 5, 6, 7}, Element::Type::Surface)})
    };

    EXPECT_TRUE(ConformalMesher::cellsSharedByGroups(mesh).empty());
}

TEST_F(ConformalMesherTest, interiorSurfaceSharesCellsWithLineOnCellEdge)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.0, 0.0, 0.6}),
        Relative({1.0, 0.0, 0.6}),
        Relative({1.0, 1.0, 0.6}),
        Relative({0.0, 1.0, 0.6}),
        Relative({1.0, 1.0, 0.0}),
        Relative({1.0, 1.0, 1.0})
    };
    mesh.groups = {
        Group("plate", {Element({0, 1, 2, 3}, Element::Type::Surface)}),
        Group("source", {Element({4, 5}, Element::Type::Line)})
    };

    const auto result = ConformalMesher::cellsSharedByGroups(mesh);

    EXPECT_EQ(result, std::set<Cell>({Cell({0, 0, 0})}));
}

TEST_F(ConformalMesherTest, marksCellsContainingLinesOrNodesAsNonConformal)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.0, 0.0, 0.25}),
        Relative({1.0, 0.0, 0.25}),
        Relative({0.0, 1.0, 0.25}),
        Relative({0.25, 0.25, 0.5}),
        Relative({0.75, 0.25, 0.5}),
        Relative({0.5, 0.5, 0.75}),
    };
    mesh.groups = {Group("surface", {
        Element({0, 1, 2}),
        Element({3, 4}, Element::Type::Line),
        Element({5}, Element::Type::Node),
    })};

    EXPECT_EQ(
        ConformalMesher::cellsContainingNodeOrLineElements(mesh),
        std::set<Cell>({Cell({0, 0, 0})}));
    EXPECT_EQ(
        ConformalMesher::findNonConformalCells(mesh),
        std::set<Cell>({Cell({0, 0, 0})}));
}

TEST_F(ConformalMesherTest, doesNotMarkCellsWithStructuredWires)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.0, 0.0, 0.0}),
        Relative({1.0, 0.0, 0.0}),
        Relative({1.0, 1.0, 0.0}),
        Relative({0.0, 1.0, 0.0}),
    };
    // A staircased wire next to a structured quad.
    mesh.groups = {Group("wire", {
        Element({0, 1}, Element::Type::Line),
        Element({1, 2}, Element::Type::Line),
        Element({2}, Element::Type::Node),
        Element({0, 1, 2, 3}),
    })};

    EXPECT_TRUE(ConformalMesher::cellsContainingNodeOrLineElements(mesh).empty());
}

TEST_F(ConformalMesherTest, marksCellsWithStructuredWiresNextToConformalSurfaces)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.0, 0.0, 0.0}),
        Relative({1.0, 0.0, 0.0}),
        Relative({0.0, 0.0, 0.5}),
        Relative({1.0, 0.0, 0.5}),
        Relative({0.0, 1.0, 0.5}),
    };
    mesh.groups = {Group("surface", {
        Element({0, 1}, Element::Type::Line),
        Element({2, 3, 4}),
    })};

    EXPECT_EQ(
        ConformalMesher::cellsContainingNodeOrLineElements(mesh),
        std::set<Cell>({Cell({0, 0, 0})}));
}

TEST_F(ConformalMesherTest, consolidateRemovesTrianglesOnFacesWithStructuredQuads)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.0, 0.0, 1.0}),
        Relative({1.0, 0.0, 1.0}),
        Relative({1.0, 1.0, 1.0}),
        Relative({0.0, 1.0, 1.0}),
    };
    const Element quad({0, 1, 2, 3});
    mesh.groups = {Group("surface", {
        quad,
        Element({0, 1, 2}),
        Element({2, 1, 0}),
    })};

    ConformalMesher::consolidateGridFaceTriangles(mesh);

    EXPECT_EQ(Elements({quad}), mesh.groups[0].elements);
}

TEST_F(ConformalMesherTest, consolidateReplacesTrianglesCoveringAFaceByAQuad)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.0, 0.0, 1.0}),
        Relative({1.0, 0.0, 1.0}),
        Relative({1.0, 1.0, 1.0}),
        Relative({0.0, 1.0, 1.0}),
    };
    // Both diagonals: the face covered twice.
    mesh.groups = {Group("surface", {
        Element({0, 1, 2}),
        Element({0, 2, 3}),
        Element({0, 1, 3}),
        Element({1, 2, 3}),
    })};

    ConformalMesher::consolidateGridFaceTriangles(mesh);

    ASSERT_EQ(1, mesh.groups[0].elements.size());
    const Element& quad = mesh.groups[0].elements[0];
    ASSERT_TRUE(quad.isQuad());
    const Coordinate normal =
        (mesh.coordinates[quad.vertices[1]] - mesh.coordinates[quad.vertices[0]])
        ^ (mesh.coordinates[quad.vertices[2]] - mesh.coordinates[quad.vertices[0]]);
    EXPECT_GT(normal[Z], 0.0);
}

TEST_F(ConformalMesherTest, consolidateKeepsPartialFacesAndVolumeGroups)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.0, 0.0, 1.0}),
        Relative({1.0, 0.0, 1.0}),
        Relative({1.0, 1.0, 1.0}),
        Relative({0.0, 1.0, 1.0}),
    };
    mesh.groups = {
        Group("half", {Element({0, 1, 2})}),
        Group("volume", {Element({0, 1, 2}), Element({0, 2, 3})}),
    };
    const Mesh original = mesh;

    ConformalMesher::consolidateGridFaceTriangles(mesh, {1});

    EXPECT_EQ(original.groups, mesh.groups);
}

TEST_F(ConformalMesherTest, marksCellsWithInconsistentlyOrientedSurfaces)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.2, 0.5, 0.5}),
        Relative({0.8, 0.5, 0.5}),
        Relative({0.2, 0.8, 0.5}),
        Relative({0.8, 0.2, 0.5}),
    };
    mesh.groups = {Group("surface", {
        Element({0, 1, 2}),
        Element({0, 1, 3}),
    })};

    EXPECT_EQ(
        ConformalMesher::cellsWithInvalidSurfaceOrientations(mesh),
        std::set<Cell>({Cell({0, 0, 0})}));
}

TEST_F(ConformalMesherTest, doesNotMarkCellsWithBackToBackStructuredQuads)
{
    // A thin wall staircases into two coincident quads facing opposite ways.
    // That is valid staircased output and restructuring cannot change it.
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.0, 0.0, 1.0}),
        Relative({1.0, 0.0, 1.0}),
        Relative({1.0, 1.0, 1.0}),
        Relative({0.0, 1.0, 1.0}),
    };
    mesh.groups = {Group("surface", {
        Element({0, 1, 2, 3}),
        Element({0, 3, 2, 1}),
    })};

    EXPECT_TRUE(ConformalMesher::cellsWithInvalidSurfaceOrientations(mesh).empty());
}

TEST_F(ConformalMesherTest, marksCellsWithBackToBackTriangles)
{
    Mesh mesh;
    mesh.grid = buildUnitLengthGrid(1.0);
    mesh.coordinates = {
        Relative({0.0, 0.0, 0.5}),
        Relative({1.0, 0.0, 0.5}),
        Relative({1.0, 1.0, 0.5}),
    };
    mesh.groups = {Group("surface", {
        Element({0, 1, 2}),
        Element({0, 2, 1}),
    })};

    EXPECT_EQ(
        ConformalMesher::cellsWithInvalidSurfaceOrientations(mesh),
        std::set<Cell>({Cell({0, 0, 0})}));
}

TEST_F(ConformalMesherTest, mergesCellSizedAxisAlignedTrianglesByDefault)
{
    Mesh input;
    input.grid = utils::GridTools::buildCartesianGrid(0.0, 1.0, 2);
    input.coordinates = {
        Coordinate({0.0, 0.0, 0.25}),
        Coordinate({1.0, 0.0, 0.25}),
        Coordinate({1.0, 1.0, 0.25}),
        Coordinate({0.0, 1.0, 0.25})
    };
    input.groups = {Group("surface", {
        Element({0, 1, 2}),
        Element({0, 2, 3}),
        Element({0, 1}, Element::Type::Line),
        Element({0}, Element::Type::Node)
    })};

    const Mesh result = ConformalMesher(input).mesh();

    EXPECT_EQ(1, countMeshElementsIf(result, isQuad));
    EXPECT_EQ(0, countMeshElementsIf(result, isLine));
    EXPECT_EQ(0, countMeshElementsIf(result, isNode));
}

TEST_F(ConformalMesherTest, canDisableCellSizedAxisAlignedTriangleMerging)
{
    Mesh input;
    input.grid = utils::GridTools::buildCartesianGrid(0.0, 1.0, 2);
    input.coordinates = {
        Coordinate({0.0, 0.0, 0.25}),
        Coordinate({1.0, 0.0, 0.25}),
        Coordinate({1.0, 1.0, 0.25}),
        Coordinate({0.0, 1.0, 0.25})
    };
    input.groups = {Group("surface", {
        Element({0, 1, 2}),
        Element({0, 2, 3})
    })};
    ConformalMesherOptions options;
    options.mergeAxisAlignedTriangles = false;

    const Mesh result = ConformalMesher(input, options).mesh();

    EXPECT_EQ(0, countMeshElementsIf(result, isQuad));
    EXPECT_EQ(2, countMeshElementsIf(result, isTriangle));
}

#if APP_LOADED
TEST_F(ConformalMesherTest, solenoidSnappingLeavesNoMixedDimensionalCells)
{
    Mesh input = vtkIO::readInputMesh(
        "testData/cases/solenoid/solenoid.vtu");
    input.grid = Grid{
        utils::GridTools::linspace(-34.141999999999996, 39.858, 75),
        utils::GridTools::linspace(-25.756999999999998, 49.243, 76),
        utils::GridTools::linspace(-20.0, 40.0, 61),
    };

    for (const auto& [edgePoints, forbiddenLength] :
         std::vector<std::pair<std::size_t, double>>{
             {0, 0.0}, {1, 0.1}, {4, 0.25}, {7, 0.3}}) {
        SCOPED_TRACE("edgePoints=" + std::to_string(edgePoints)
            + ", forbiddenLength=" + std::to_string(forbiddenLength));
        ConformalMesherOptions options;
        options.snapperOptions.edgePoints = edgePoints;
        options.snapperOptions.forbiddenLength = forbiddenLength;
        const Mesh result = ConformalMesher(input, options).mesh();

        const auto output = std::filesystem::temp_directory_path()
            / "tessellator_solenoid_conformal_regression.vtk";
        exportMeshToVTU(output, result);
        Mesh exported = vtkIO::readInputMesh(output);
        exported.grid = input.grid;
        std::filesystem::remove(output);

        EXPECT_EQ(countMeshElementsIf(result, isNode), 0);
        EXPECT_EQ(countMeshElementsIf(exported, isNode), 0);
        EXPECT_FALSE(hasMixedSurfaceAndLowerDimensionalElements(result));
        EXPECT_FALSE(hasMixedSurfaceAndLowerDimensionalElements(exported));
        EXPECT_FALSE(meshFixtures::hasInvalidSurfaceAdjacency(result));
        EXPECT_FALSE(meshFixtures::hasInvalidSurfaceAdjacency(exported));
    }
}
#endif

TEST_F(ConformalMesherTest, cellsWithMoreThanAVertexPerEdge_1)
{
    // This is non-conformal.
    //  4  _
    //  |\\ \
    //  | \ \ \
    //  0=1==2=3
    
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.1);
        m.coordinates = {
            Relative({1.00, 1.00, 1.00}),
            Relative({1.25, 1.00, 1.00}),
            Relative({1.75, 1.00, 1.00}),
            Relative({2.00, 1.00, 1.00}),
            Relative({1.00, 2.00, 1.00})
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 4}),
            Element({1, 2, 4}),
            Element({2, 3, 4})
        };
    }
    
    auto res = ConformalMesher::cellsWithMoreThanAVertexInsideEdge(m);

    EXPECT_EQ(4, res.size());
}

TEST_F(ConformalMesherTest, cellsWithMoreThanAVertexPerEdge_2)
{
    // Triangles forming a patch in a cell face with a single boundary crossing the cell face.
    // It is conformal.
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.1); // 10 x 10 x 10 grid
        m.coordinates = {
            Relative({0.0, 0.5, 1.0}),
            Relative({0.0, 1.0, 1.0}),
            Relative({1.0, 1.0, 1.0}),
            Relative({1.0, 0.0, 1.0}),
            Relative({0.5, 0.0, 1.0}),
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 2}),
            Element({2, 3, 0}),
            Element({3, 4, 0}),
        };
    }
    
    auto res = ConformalMesher::cellsWithMoreThanAVertexInsideEdge(m);

    EXPECT_EQ(0, res.size());
}

TEST_F(ConformalMesherTest, cellsWithMoreThanAPathPerFace_1)
{
    // Triangle in a cell face with vertices on edges.
    //  2-- 
    //   \ -- 1 
    //    \ / 
    //     0  
    
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.1);
        m.coordinates = {
            Relative({1.25, 1.00, 1.00}),
            Relative({2.00, 1.50, 1.00}),
            Relative({1.00, 2.00, 1.00})
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 2})
        };
    }
    
    auto res = ConformalMesher::cellsWithMoreThanAPathPerFace(m);

    EXPECT_EQ(2, res.size());
}

TEST_F(ConformalMesherTest, cellsWithMoreThanAPathPerFace_2)
{
    // Triangles forming a patch in a cell face with a single boundary 
    // crossing the cell face.
    //  1 ----- 2
    //  | ____/ |
    //  0 ___   |
    //    \   \ |
    //      4 - 3
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.1); // 10 x 10 x 10 grid
        m.coordinates = {
            Relative({0.0, 0.5, 1.0}),
            Relative({0.0, 1.0, 1.0}),
            Relative({1.0, 1.0, 1.0}),
            Relative({1.0, 0.0, 1.0}),
            Relative({0.5, 0.0, 1.0}),
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 2}),
            Element({2, 3, 0}),
            Element({3, 4, 0}),
        };
    }
    
    auto res = ConformalMesher::cellsWithMoreThanAPathPerFace(m);

    EXPECT_EQ(0, res.size());
}

TEST_F(ConformalMesherTest, cellsWithMoreThanAPathPerFace_3)
{
    // Triangle in a cell face with two vertices in corner and on edge.
    //  2--1 
    //  | / 
    //  0  
    
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.1);
        m.coordinates = {
            Relative({1.00, 1.00, 1.00}),
            Relative({1.50, 2.00, 1.00}),
            Relative({1.00, 2.00, 1.00})
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 2})
        };
    }
    
    auto res = ConformalMesher::cellsWithMoreThanAPathPerFace(m);

    EXPECT_EQ(0, res.size());
}

TEST_F(ConformalMesherTest, cellsWithMoreThanAPathPerFace_4)
{
    // Patch with two triangles on face and two triangles within the cell.
    //  1---2 
    //  |  /   - -  -5
    //  |/ _ - -4
    //  0 ----- 3
    
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.1); // 10 x 10 x 10 grid
        m.coordinates = {
            Relative({1.0, 1.0, 1.0}),
            Relative({1.0, 2.0, 1.0}),
            Relative({1.5, 2.0, 1.0}),
            Relative({2.0, 1.0, 1.0}),
            Relative({2.0, 1.5, 1.0}),
            Relative({1.5, 1.5, 1.5}),
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 2}),
            Element({2, 5, 0}),
            Element({0, 5, 4}),
            Element({4, 3, 0}),
        };
    }
    
    auto res = ConformalMesher::cellsWithMoreThanAPathPerFace(m);

    EXPECT_EQ(2, res.size());
}

TEST_F(ConformalMesherTest, cellsWithMoreThanAPathPerFace_5)
{
    // Patch with one triangles on face and one triangles within the cell.
    //  1---2 
    //  |  /   - -  -5
    //  |/ _ ---
    //  0 
    
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.1); // 10 x 10 x 10 grid
        m.coordinates = {
            Relative({1.0, 1.0, 1.0}),
            Relative({1.0, 2.0, 1.0}),
            Relative({1.5, 2.0, 1.0}),
            Relative({1.5, 1.5, 1.5}),
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 2}),
            Element({2, 3, 0}),
        };
    }
    
    auto res = ConformalMesher::cellsWithMoreThanAPathPerFace(m);

    EXPECT_EQ(0, res.size());
}

TEST_F(ConformalMesherTest, cellsWithMoreThanAPathPerFace_6)
{
    // Triangles forming a patch in a cell face with a single boundary 
    // crossing the cell face. And two triangles across cell.
    //  1 ----- 2
    //  | ____/ |
    // 0,5 ___  |
    //    \   \ |
    //    4,6 - 3
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.1); // 10 x 10 x 10 grid
        m.coordinates = {
            Relative({0.0, 0.5, 1.0}), // 0 
            Relative({0.0, 1.0, 1.0}), // 1
            Relative({1.0, 1.0, 1.0}), // 2
            Relative({1.0, 0.0, 1.0}), // 3
            Relative({0.5, 0.0, 1.0}), // 4
            Relative({0.0, 0.5, 2.0}), // 5
            Relative({0.5, 0.0, 2.0}), // 6
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 2}),
            Element({2, 3, 0}),
            Element({3, 4, 0}),
            Element({0, 4, 5}),
            Element({5, 4, 6})
        };
    }

    auto res = ConformalMesher::cellsWithMoreThanAPathPerFace(m);

    EXPECT_EQ(0, res.size());
}

TEST_F(ConformalMesherTest, cellsWithMoreThanAPathPerFace_7)
{
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.01); // 100 x 100 x 100 grid
        m.coordinates = {
            Relative({34.0, 35.0, 1.0}), // 0 
            Relative({35.0, 35.0, 1.0}), // 1
            Relative({34.0, 35.5, 1.0}), // 2
            Relative({35.0, 36.0, 1.0}), // 3
            Relative({34.3, 36.0, 1.0}), // 4
            Relative({34.3, 36.0, 2.0}), // 5
            Relative({34.0, 35.5, 2.0}), // 6
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 2, 1}),
            Element({1, 2, 3}),
            Element({2, 4, 3}),
            Element({2, 5, 4}),
            Element({5, 2, 6})
        };
    }

    auto res = ConformalMesher::cellsWithMoreThanAPathPerFace(m);

    EXPECT_EQ(0, res.size());
}

TEST_F(ConformalMesherTest, cellsWithMoreThanAPathPerFace_8)
{
    // 2 Disconnected triangles on cell face.
    //  1 ----- 2
    //  | ____/ 
    //  0 ___   
    //    \   \ 
    //      4 - 3
    Mesh m;
    {
        m.grid = buildUnitLengthGrid(0.1); // 10 x 10 x 10 grid
        m.coordinates = {
            Relative({0.0, 0.5, 1.0}),
            Relative({0.0, 1.0, 1.0}),
            Relative({1.0, 1.0, 1.0}),
            Relative({1.0, 0.0, 1.0}),
            Relative({0.5, 0.0, 1.0}),
        };
        m.groups = { Group() };
        m.groups[0].elements = {
            Element({0, 1, 2}),
            Element({3, 4, 0}),
        };
    }
    
    auto res = ConformalMesher::cellsWithMoreThanAPathPerFace(m);

    EXPECT_EQ(2, res.size());
}

TEST_F(ConformalMesherTest, preservesClosedMarkedVolume)
{
    Mesh input = buildCubeSurfaceMesh(0.5);
    ConformalMesherOptions options;
    options.volumeGroups = {0};
    options.snapperOptions.edgePoints = 4;
    options.snapperOptions.forbiddenLength = 0.25;

    const Mesh result = ConformalMesher(input, options).mesh();

    ASSERT_FALSE(result.groups[0].elements.empty());
    EXPECT_TRUE(isAClosedTopology(result.groups[0].elements));
}

TEST_F(ConformalMesherTest, rejectsOpenMarkedVolume)
{
    Mesh input = buildTetSurfaceMesh(0.5);
    input.groups[0].elements.pop_back();
    ConformalMesherOptions options;
    options.volumeGroups = {0};

    EXPECT_THROW(
        ConformalMesher(input, options).mesh(),
        std::runtime_error);
}

TEST_F(ConformalMesherTest, meshesFinOfMarkedVolumeAsSurfaceOfTheSameGroup)
{
    Mesh input = buildCubeSurfaceMeshWithFin(0.5);
    ConformalMesherOptions options;
    options.volumeGroups = {0};
    options.snapperOptions.edgePoints = 4;
    options.snapperOptions.forbiddenLength = 0.25;

    Mesh result;
    ASSERT_NO_THROW(result = ConformalMesher(input, options).mesh());

    ASSERT_EQ(1, result.groups.size());
    bool hasFin = false;
    for (const Element& element : result.groups[0].elements) {
        for (CoordinateId vertex : element.vertices) {
            hasFin |= result.coordinates[vertex][X] > 1.0 + 1e-6;
        }
    }
    EXPECT_TRUE(hasFin);
}

TEST_F(ConformalMesherTest, meshesQuadFinOfMarkedVolumeAsSurfaceOfTheSameGroup)
{
    Mesh input = buildCubeSurfaceMeshWithQuadFin(0.5);
    ConformalMesherOptions options;
    options.volumeGroups = {0};
    options.snapperOptions.edgePoints = 4;
    options.snapperOptions.forbiddenLength = 0.25;

    Mesh result;
    ASSERT_NO_THROW(result = ConformalMesher(input, options).mesh());

    ASSERT_EQ(1, result.groups.size());
    bool hasFin = false;
    for (const Element& element : result.groups[0].elements) {
        if (!element.isTriangle() && !element.isQuad()) {
            continue;
        }
        for (CoordinateId vertex : element.vertices) {
            hasFin |= result.coordinates[vertex][X] > 1.0 + 1e-6;
        }
    }
    EXPECT_TRUE(hasFin);
}

TEST_F(ConformalMesherTest, meshWithFinIsTheSameForAnyNumberOfThreads)
{
    const Mesh input = buildCubeSurfaceMeshWithFin(0.5);
    ConformalMesherOptions options;
    options.volumeGroups = {0};
    options.snapperOptions.edgePoints = 4;
    options.snapperOptions.forbiddenLength = 0.25;

    const Mesh reference = withNumberOfThreads(1, [&] {
        return ConformalMesher(input, options).mesh();
    });
    for (const int threads : {2, 7}) {
        SCOPED_TRACE("threads = " + std::to_string(threads));
        EXPECT_EQ(reference, withNumberOfThreads(threads, [&] {
            return ConformalMesher(input, options).mesh();
        }));
    }
}

TEST_F(ConformalMesherTest, meshesDetachedOpenSurfaceOfMarkedVolume)
{
    Mesh input = buildCubeSurfaceMesh(0.5);
    const CoordinateId first = input.coordinates.size();
    input.coordinates.insert(input.coordinates.end(), {
        Coordinate({-0.75, -0.75, 1.75}),
        Coordinate({ 1.75, -0.75, 1.75}),
        Coordinate({ 1.75,  1.75, 1.75}),
        Coordinate({-0.75,  1.75, 1.75})});
    input.groups[0].elements.push_back(Element({first, first + 1, first + 2}));
    input.groups[0].elements.push_back(Element({first, first + 2, first + 3}));
    ConformalMesherOptions options;
    options.volumeGroups = {0};
    options.snapperOptions.edgePoints = 4;
    options.snapperOptions.forbiddenLength = 0.25;

    Mesh result;
    ASSERT_NO_THROW(result = ConformalMesher(input, options).mesh());

    ASSERT_EQ(1, result.groups.size());
    bool hasSheet = false;
    for (const Element& element : result.groups[0].elements) {
        bool onSheet = true;
        for (CoordinateId vertex : element.vertices) {
            onSheet &= result.coordinates[vertex][Z] > 1.5;
        }
        hasSheet |= onSheet;
    }
    EXPECT_TRUE(hasSheet);
}

TEST_F(ConformalMesherTest, acceptsMultipleRegionsWithoutPreservingTheirCount)
{
    Mesh input = buildCubeSurfaceMesh(0.5);
    for (Coordinate& coordinate : input.coordinates) {
        coordinate *= 0.4;
    }
    const CoordinateId coordinateOffset = input.coordinates.size();
    const Coordinates firstCoordinates = input.coordinates;
    const Elements firstCube = input.groups[0].elements;
    for (Coordinate coordinate : firstCoordinates) {
        coordinate[X] += 1.0;
        input.coordinates.push_back(coordinate);
    }
    for (Element element : firstCube) {
        for (CoordinateId& vertex : element.vertices) {
            vertex += coordinateOffset;
        }
        input.groups[0].elements.push_back(std::move(element));
    }

    ConformalMesherOptions options;
    options.volumeGroups = {0};
    options.snapperOptions.edgePoints = 4;
    options.snapperOptions.forbiddenLength = 0.25;

    const Mesh result = ConformalMesher(input, options).mesh();

    EXPECT_GT(result.countElems(), 0);
}

TEST_F(ConformalMesherTest, staircasesPlanarVolumeDegeneration)
{
    Mesh input = buildSlabSurfaceMesh(1.0, 0.01);
    ConformalMesherOptions options;
    options.volumeGroups = {0};
    options.snapperOptions.edgePoints = 4;
    options.snapperOptions.forbiddenLength = 0.25;

    const Mesh result = ConformalMesher(input, options).mesh();

    EXPECT_GT(countMeshElementsIf(result, isQuad), 0);
    EXPECT_NO_THROW(checkNoCellsAreCrossed(result));
}

TEST_F(ConformalMesherTest, volumeKeepsEndSegmentsNotCoveredByTheVolume)
{
    // Unit cube whose x = 1 face is moved to x = 0.87. With
    // forbiddenLength = 0.25 and edgePoints = 4, the volume lies on the
    // x < 0.87 side, so the end segment next to the corner at x = 1 is
    // PEC-free: snapping that face to 0.85 or 0.95 would leave a PEC-free
    // segment shorter than forbiddenLength. Both surface and volume snap it
    // to x = 0.75.
    Mesh input = buildCubeSurfaceMesh(1.0);
    for (Coordinate& coordinate : input.coordinates) {
        if (coordinate[X] == 1.0) {
            coordinate[X] = 0.87;
        }
    }

    ConformalMesherOptions surfaceOptions;
    surfaceOptions.snapperOptions.edgePoints = 4;
    surfaceOptions.snapperOptions.forbiddenLength = 0.25;
    const Mesh surface = ConformalMesher(input, surfaceOptions).mesh();
    EXPECT_TRUE(groupHasVertexWithX(surface, 0.75));
    EXPECT_FALSE(groupHasVertexWithX(surface, 0.85));
    EXPECT_NO_THROW(checkNoCellsAreCrossed(surface));

    ConformalMesherOptions volumeOptions = surfaceOptions;
    volumeOptions.volumeGroups = {0};
    const Mesh volume = ConformalMesher(input, volumeOptions).mesh();
    ASSERT_FALSE(volume.groups[0].elements.empty());
    EXPECT_TRUE(isAClosedTopology(volume.groups[0].elements));
    EXPECT_TRUE(groupHasVertexWithX(volume, 0.75));
    EXPECT_FALSE(groupHasVertexWithX(volume, 0.85));
    EXPECT_NO_THROW(checkNoCellsAreCrossed(volume));
    EXPECT_NO_THROW(checkNoNullAreasExist(volume));
}

TEST_F(ConformalMesherTest, volumeSnapsInsideEndSegmentsCoveredByTheVolume)
{
    // Same cube with the x = 0 face moved to x = 0.87, so the volume lies on
    // the x > 0.87 side. The end segment next to the corner at x = 1 is now
    // covered by the volume and the volume may snap the x = 0.87 face to
    // x = 0.85, while a surface snaps it to x = 0.75.
    Mesh input = buildCubeSurfaceMesh(1.0);
    for (Coordinate& coordinate : input.coordinates) {
        if (coordinate[X] == 0.0) {
            coordinate[X] = 0.87;
        }
    }

    ConformalMesherOptions surfaceOptions;
    surfaceOptions.snapperOptions.edgePoints = 4;
    surfaceOptions.snapperOptions.forbiddenLength = 0.25;
    const Mesh surface = ConformalMesher(input, surfaceOptions).mesh();
    EXPECT_TRUE(groupHasVertexWithX(surface, 0.75));
    EXPECT_FALSE(groupHasVertexWithX(surface, 0.85));
    EXPECT_NO_THROW(checkNoCellsAreCrossed(surface));

    ConformalMesherOptions volumeOptions = surfaceOptions;
    volumeOptions.volumeGroups = {0};
    const Mesh volume = ConformalMesher(input, volumeOptions).mesh();
    ASSERT_FALSE(volume.groups[0].elements.empty());
    EXPECT_TRUE(isAClosedTopology(volume.groups[0].elements));
    EXPECT_TRUE(groupHasVertexWithX(volume, 0.85));
    EXPECT_FALSE(groupHasVertexWithX(volume, 0.75));
    EXPECT_NO_THROW(checkNoCellsAreCrossed(volume));
    EXPECT_NO_THROW(checkNoNullAreasExist(volume));
}

TEST_F(ConformalMesherTest, staircasesLinearVolumeDegeneration)
{
    Mesh input = buildCubeSurfaceMesh(1.0);
    for (Coordinate& coordinate : input.coordinates) {
        for (Axis axis : {Y, Z}) {
            if (coordinate[axis] == 1.0) {
                coordinate[axis] = 0.01;
            }
        }
    }
    ConformalMesherOptions options;
    options.volumeGroups = {0};
    options.snapperOptions.edgePoints = 4;
    options.snapperOptions.forbiddenLength = 0.25;

    const Mesh result = ConformalMesher(input, options).mesh();

    EXPECT_GT(countMeshElementsIf(result, isLine), 0);
    EXPECT_NO_THROW(checkNoCellsAreCrossed(result));
}

TEST_F(ConformalMesherTest, staircasesPointVolumeDegeneration)
{
    Mesh input = buildCubeSurfaceMesh(1.0);
    for (Coordinate& coordinate : input.coordinates) {
        for (Axis axis : {X, Y, Z}) {
            if (coordinate[axis] == 1.0) {
                coordinate[axis] = 0.01;
            }
        }
    }
    ConformalMesherOptions options;
    options.volumeGroups = {0};
    options.snapperOptions.edgePoints = 4;
    options.snapperOptions.forbiddenLength = 0.25;

    const Mesh result = ConformalMesher(input, options).mesh();

    EXPECT_GT(countMeshElementsIf(result, isNode), 0);
    EXPECT_NO_THROW(checkNoCellsAreCrossed(result));
}

#if APP_LOADED

TEST_F(ConformalMesherTest, meshIsTheSameForAnyNumberOfThreads)
{
    Mesh inputMesh = vtkIO::readInputMesh("testData/cases/alhambra/alhambra.stl");
    inputMesh.grid[X] = utils::GridTools::linspace(-60.0, 60.0, 61);
    inputMesh.grid[Y] = utils::GridTools::linspace(-60.0, 60.0, 61);
    inputMesh.grid[Z] = utils::GridTools::linspace(-9.36367, 18.72734, 16);
    ConformalMesherOptions options;
    options.snapperOptions.edgePoints = 10;
    options.snapperOptions.forbiddenLength = 0.05;

    const Mesh reference = withNumberOfThreads(1, [&] {
        return ConformalMesher(inputMesh, options).mesh();
    });
    for (const int threads : {2, 7, 48}) {
        SCOPED_TRACE("threads = " + std::to_string(threads));
        EXPECT_EQ(reference, withNumberOfThreads(threads, [&] {
            return ConformalMesher(inputMesh, options).mesh();
        }));
    }
}

TEST_F(ConformalMesherTest, sphere)
{
    // Input
    const std::string inputFilename = "testData/cases/sphere/sphere.stl";
    auto inputMesh = vtkIO::readInputMesh(inputFilename);

    for (auto x: {X,Y,Z}) {
        inputMesh.grid[x] = utils::GridTools::linspace(-50.0, 50.0, 26); 
    }

    Mesh mesh;
    EXPECT_NO_THROW(mesh = launchConformalMesher(inputFilename, inputMesh));

    // For Debugging.
    mesh.coordinates = utils::GridTools{mesh.grid}.absoluteToRelative(mesh.coordinates);
    {
        auto cells = ConformalMesher::cellsWithMoreThanAVertexInsideEdge(mesh);
        auto dbgMesh = utils::meshTools::buildMeshFromSelectedCells(mesh, cells);
        utils::meshTools::convertToAbsoluteCoordinates(dbgMesh);
        exportMeshToVTU("testData/cases/sphere/sphere.breaksRuleNo1.vtk", dbgMesh);
    }
    {
        auto cells = ConformalMesher::cellsWithMoreThanAPathPerFace(mesh);
        auto dbgMesh = utils::meshTools::buildMeshFromSelectedCells(mesh, cells);
        // utils::meshTools::convertToAbsoluteCoordinates(dbgMesh);
        exportMeshToVTU("testData/cases/sphere/sphere.breaksRuleNo2.vtk", dbgMesh);
    }
} 

TEST_F(ConformalMesherTest, alhambra)
{
    // Input
    const std::string inputFilename = "testData/cases/alhambra/alhambra.stl";
    auto inputMesh = vtkIO::readInputMesh(inputFilename);

    inputMesh.grid[X] = utils::GridTools::linspace(-60.0, 60.0, 61); 
    inputMesh.grid[Y] = utils::GridTools::linspace(-60.0, 60.0, 61); 
    inputMesh.grid[Z] = utils::GridTools::linspace(-1.872734, 11.236404, 8);
    
    // Mesh
    auto mesh = launchConformalMesher(inputFilename, inputMesh);

    // For Debugging.
    mesh.coordinates = utils::GridTools{mesh.grid}.absoluteToRelative(mesh.coordinates);
    {
        auto cells = ConformalMesher::cellsWithMoreThanAVertexInsideEdge(mesh);
        auto dbgMesh = utils::meshTools::buildMeshFromSelectedCells(mesh, cells);
        utils::meshTools::convertToAbsoluteCoordinates(dbgMesh);
        exportMeshToVTU("testData/cases/alhambra/alhambra.breaksRuleNo1.vtk", dbgMesh);
    }
    {
        auto cells = ConformalMesher::cellsWithMoreThanAPathPerFace(mesh);
        auto dbgMesh = utils::meshTools::buildMeshFromSelectedCells(mesh, cells);
        utils::meshTools::convertToAbsoluteCoordinates(dbgMesh);
        exportMeshToVTU("testData/cases/alhambra/alhambra.breaksRuleNo2.vtk", dbgMesh);
    }
}

TEST_F(ConformalMesherTest, cone)
{
    // Input
    const std::string inputFilename = "testData/cases/cone/cone.stl";
    auto inputMesh = vtkIO::readInputMesh(inputFilename);

    inputMesh.grid[X] = utils::GridTools::linspace(-2.0,  2.0,  41); 
    inputMesh.grid[Y] = utils::GridTools::linspace(-2.0,  2.0,  41); 
    inputMesh.grid[Z] = utils::GridTools::linspace(-1.0, 11.0, 121);
    
    // Mesh
    auto mesh = launchConformalMesher(inputFilename, inputMesh);
}

TEST_F(ConformalMesherTest, thinCylinder)
{
    // Input
    const std::string inputFilename = "testData/cases/thinCylinder/thinCylinder.stl";
    auto inputMesh = vtkIO::readInputMesh(inputFilename);

    inputMesh.grid[X] = utils::GridTools::linspace(-1.0,  1.0, 21); 
    inputMesh.grid[Y] = utils::GridTools::linspace(-1.0,  1.0, 21); 
    inputMesh.grid[Z] = utils::GridTools::linspace(-1.0,  2.0, 31);
    
    // Mesh
    auto mesh = launchConformalMesher(inputFilename, inputMesh);

    EXPECT_NE(0, mesh.countElems());
}

TEST_F(ConformalMesherTest, plateWithHole)
{
    // Regression test for issue #116: the bottom-left corner of the hole was
    // staircased while the other three corners were chamfered.
    const std::string inputFilename =
        "testData/cases/plateWithHole/plate_with_hole.stl";
    Mesh inputMesh = vtkIO::readInputMesh(inputFilename);
    inputMesh.grid[X] = utils::GridTools::linspace(0.0, 100.0, 21);
    inputMesh.grid[Y] = utils::GridTools::linspace(0.0, 100.0, 21);
    inputMesh.grid[Z] = utils::GridTools::linspace(-10.0, 10.0, 3);

    ConformalMesherOptions options;
    options.snapperOptions.forbiddenLength = 0.0;
    options.compress = false;

    for (const std::size_t edgePoints : { 5, 0 }) {
        SCOPED_TRACE("edgePoints=" + std::to_string(edgePoints));
        options.snapperOptions.edgePoints = edgePoints;

        const Mesh mesh = ConformalMesher(inputMesh, options).mesh();

        EXPECT_NE(0, mesh.countElems());
        EXPECT_TRUE(hasSymmetricHoleCornerCoordinates(mesh));

        const auto occupied = occupiedCellColumns(mesh);
        EXPECT_FALSE(occupied.empty());
        EXPECT_TRUE(isHalfTurnSymmetric(occupied, mesh.grid));
    }
}

TEST_F(ConformalMesherTest, alhambraWithEdgePointsHasNoNonConformalCells)
{
    // Regression test for issue #94: cells breaking the conformal rules were
    // left in the output after selective structuring.
    // The issue's grid and one with twice its resolution.
    for (const std::size_t refinement : {1, 2}) {
        SCOPED_TRACE("refinement " + std::to_string(refinement));
        const std::string inputFilename = "testData/cases/alhambra/alhambra.stl";
        Mesh inputMesh = vtkIO::readInputMesh(inputFilename);
        inputMesh.grid[X] = utils::GridTools::linspace(-60.0, 60.0, 60 * refinement + 1);
        inputMesh.grid[Y] = utils::GridTools::linspace(-60.0, 60.0, 60 * refinement + 1);
        inputMesh.grid[Z] = utils::GridTools::linspace(-9.36367, 18.72734, 15 * refinement + 1);

        ConformalMesherOptions options;
        options.snapperOptions.edgePoints = 10;
        options.snapperOptions.forbiddenLength = 0.05;
        options.compress = false;

        Mesh mesh = ConformalMesher(inputMesh, options).mesh();
        ASSERT_NE(0, mesh.countElems());

        mesh.coordinates = utils::GridTools{mesh.grid}.absoluteToRelative(mesh.coordinates);
        EXPECT_EQ(0, ConformalMesher::cellsWithMoreThanAVertexInsideEdge(mesh).size());
        EXPECT_EQ(0, ConformalMesher::cellsWithMoreThanAPathPerFace(mesh).size());
        EXPECT_EQ(0, ConformalMesher::cellsContainingNodeOrLineElements(mesh).size());
        EXPECT_EQ(0, ConformalMesher::cellsWithInvalidSurfaceOrientations(mesh).size());
    }
}

TEST_F(ConformalMesherTest, plateWithCircularHoleIsNotStaircased)
{
    // Regression test for issue #128: a 100 mm plate with a centred circular
    // hole of radius 21.5 mm, meshed on a 10 mm grid, had cells around the
    // hole structured whenever the forbidden length or the number of edge
    // points allowed the snapper to move the arc of the hole, which left the
    // corners of the hole as a staircase. The plate is triangulated cell by
    // cell, so the only vertices on cell edges are the crossings of the hole.
    constexpr double plateSide = 100.0;
    constexpr double holeRadius = 21.5;
    constexpr double cellSize = 10.0;

    Mesh inputMesh = vtkIO::readInputMesh(
        "testData/cases/plateWithHole/plate_with_hole_r21p5.stl");
    inputMesh.grid[X] = utils::GridTools::linspace(0.0, plateSide, 11);
    inputMesh.grid[Y] = utils::GridTools::linspace(0.0, plateSide, 11);
    inputMesh.grid[Z] = utils::GridTools::linspace(-10.0, 10.0, 3);

    for (const double forbiddenLength : { 0.0, 0.1, 0.2 }) {
        for (const std::size_t edgePoints : { 2, 3, 5 }) {
            SCOPED_TRACE("forbiddenLength=" + std::to_string(forbiddenLength)
                + ", edgePoints=" + std::to_string(edgePoints));
            ConformalMesherOptions options;
            options.snapperOptions.forbiddenLength = forbiddenLength;
            options.snapperOptions.edgePoints = edgePoints;
            options.compress = false;

            const Mesh mesh = ConformalMesher(inputMesh, options).mesh();

            const std::vector<Coordinate> corners =
                holeOutlineCorners(mesh, plateSide);
            ASSERT_FALSE(corners.empty());

            // Snapping moves a crossing along its cell edge by at most half
            // the largest gap between snap points. A staircased corner cell
            // leaves a corner of the outline on a grid node 6.8 mm away from
            // the circle.
            const double largestGap = std::max(
                forbiddenLength,
                (1.0 - 2.0 * forbiddenLength) / double(edgePoints + 1));
            const double tolerance = 0.5 * largestGap * cellSize + 0.5;
            for (const Coordinate& corner : corners) {
                const double distanceToCircle = std::abs(
                    std::hypot(corner[X] - plateSide / 2, corner[Y] - plateSide / 2)
                    - holeRadius);
                EXPECT_LE(distanceToCircle, tolerance)
                    << "outline corner at " << corner.str();
            }
            EXPECT_TRUE(isInvariantUnderPlateSymmetries(corners, plateSide));
        }
    }
}

#endif

// TEST_F(ConformalMesherTest, plane45_size05_grid_adapted) 
// {
//     ConformalMesher mesher(buildPlane45Mesh(0.5));
    
//     Mesh out;

//     ASSERT_NO_THROW(out = mesher.mesh());
//     EXPECT_EQ(8, out.groups[0].elements.size());
// }

// TEST_F(ConformalMesherTest, plane45_size05_grid_raw)
// {
//     ConformalMesher mesher(buildPlane45Mesh(0.5));

//     Mesh out;

//     ASSERT_NO_THROW(out = mesher.mesh());
//     EXPECT_EQ(12, out.groups[0].elements.size());
// }

// TEST_F(ConformalMesherTest, plane45_size025_grid_adapted) {

//     ConformalMesher mesher(buildPlane45Mesh(0.25));

//     Mesh out;

//     ASSERT_NO_THROW(out = mesher.mesh());
//     EXPECT_EQ(32, countMeshElementsIf(out, isTriangle));
// }

// TEST_F(ConformalMesherTest, plane45_size025_grid_raw) 
// {

//     ConformalMesher mesher(buildPlane45Mesh(0.25));

//     Mesh out;

//     ASSERT_NO_THROW(out = mesher.mesh());
//     EXPECT_EQ(40, countMeshElementsIf(out, isTriangle));
//     EXPECT_TRUE(false); // WIP.
// }

// TEST_F(ConformalMesherTest, slab_surface_treat_as_volume)
// {
//     ConformalMesherOptions opts;
//     opts.snapperOptions.forbiddenLength = 0.25;
//     opts.volumeGroups = { 0 };
    
//     Mesh p;
//     ASSERT_NO_THROW(p = ConformalMesher(buildSlabSurfaceMesh(1.0, 0.01), opts).mesh());
    
//     EXPECT_EQ(4, countMeshElementsIf(p, isTriangle));
// }

}
