#include "gtest/gtest.h"
#include "MeshFixtures.h"

#include <array>
#include <algorithm>
#include <map>
#include <queue>
#include <set>
#include <string>

#include "meshers/StaircaseMesher.h"
#include "StaircaseMesherOptions.h"
#include "Staircaser.h"

#include "core/Slicer.h"
#include "core/Collapser.h"

#include "utils/GridTools.h"
#include "utils/MeshTools.h"
#include "utils/RedundancyCleaner.h"


#if APP_LOADED
    #include "app/vtkIO.h"
#endif

namespace meshlib::meshers {

using namespace meshFixtures;
using namespace utils;
using namespace meshTools;

namespace {

using EdgeKey = std::array<CoordinateId, 2>;
using FaceKey = std::array<CoordinateId, 4>;

EdgeKey edgeKey(CoordinateId first, CoordinateId second)
{
    return first < second ? EdgeKey{first, second} : EdgeKey{second, first};
}

std::size_t countBoundaryEdges(const Elements& faces)
{
    std::map<EdgeKey, std::size_t> edgeFaces;
    for (const Element& face : faces) {
        if (!face.isQuad()) {
            continue;
        }
        for (std::size_t vertex = 0; vertex < face.vertices.size(); ++vertex) {
            ++edgeFaces[edgeKey(
                face.vertices[vertex],
                face.vertices[(vertex + 1) % face.vertices.size()])];
        }
    }
    return std::count_if(edgeFaces.begin(), edgeFaces.end(),
        [](const auto& entry) { return entry.second == 1; });
}

bool isSingleClosedSurface(const Elements& faces)
{
    if (faces.empty()) {
        return false;
    }
    std::map<EdgeKey, std::vector<ElementId>> edgeFaces;
    for (ElementId faceId = 0; faceId < faces.size(); ++faceId) {
        const auto& vertices = faces[faceId].vertices;
        if (vertices.size() < 3) {
            return false;
        }
        for (std::size_t vertex = 0; vertex < vertices.size(); ++vertex) {
            edgeFaces[edgeKey(vertices[vertex], vertices[(vertex + 1) % vertices.size()])]
                .push_back(faceId);
        }
    }

    std::vector<std::set<ElementId>> adjacency(faces.size());
    for (const auto& entry : edgeFaces) {
        if (entry.second.size() != 2) {
            return false;
        }
        const ElementId first = entry.second[0];
        const ElementId second = entry.second[1];
        adjacency[first].insert(second);
        adjacency[second].insert(first);
    }

    std::set<ElementId> visited{0};
    std::queue<ElementId> pending;
    pending.push(0);
    while (!pending.empty()) {
        const ElementId current = pending.front();
        pending.pop();
        for (ElementId neighbor : adjacency[current]) {
            if (visited.insert(neighbor).second) {
                pending.push(neighbor);
            }
        }
    }
    return visited.size() == faces.size();
}

bool isSingleClosedHexahedralVolume(const Mesh& mesh)
{
    static const std::array<std::array<std::size_t, 4>, 6> hexahedronFaces{{
        {{0, 1, 2, 3}}, {{4, 5, 6, 7}},
        {{0, 1, 5, 4}}, {{1, 2, 6, 5}},
        {{2, 3, 7, 6}}, {{3, 0, 4, 7}}
    }};

    std::vector<const Element*> hexahedra;
    for (const auto& group : mesh.groups) {
        for (const auto& element : group.elements) {
            if (!element.isHexahedron()) {
                return false;
            }
            hexahedra.push_back(&element);
        }
    }
    if (hexahedra.empty()) {
        return false;
    }

    struct FaceOccurrence {
        ElementId hexahedron;
        CoordinateIds vertices;
    };
    std::map<FaceKey, std::vector<FaceOccurrence>> faceOccurrences;
    for (ElementId elementId = 0; elementId < hexahedra.size(); ++elementId) {
        for (const auto& face : hexahedronFaces) {
            CoordinateIds vertices;
            FaceKey key;
            for (std::size_t vertex = 0; vertex < face.size(); ++vertex) {
                vertices.push_back(hexahedra[elementId]->vertices[face[vertex]]);
                key[vertex] = vertices.back();
            }
            std::sort(key.begin(), key.end());
            faceOccurrences[key].push_back({elementId, vertices});
        }
    }

    Elements boundary;
    std::vector<std::set<ElementId>> adjacency(hexahedra.size());
    for (const auto& entry : faceOccurrences) {
        if (entry.second.size() == 1) {
            boundary.emplace_back(
                entry.second.front().vertices, Element::Type::Surface);
        } else if (entry.second.size() == 2) {
            const ElementId first = entry.second[0].hexahedron;
            const ElementId second = entry.second[1].hexahedron;
            adjacency[first].insert(second);
            adjacency[second].insert(first);
        } else {
            return false;
        }
    }

    std::set<ElementId> visited{0};
    std::queue<ElementId> pending;
    pending.push(0);
    while (!pending.empty()) {
        const ElementId current = pending.front();
        pending.pop();
        for (ElementId neighbor : adjacency[current]) {
            if (visited.insert(neighbor).second) {
                pending.push(neighbor);
            }
        }
    }
    return visited.size() == hexahedra.size()
        && isSingleClosedSurface(boundary);
}

// Number of hexahedra covering each cell of the grid, x running fastest.
std::vector<unsigned char> countHexahedraCoveringCells(const Mesh& mesh)
{
    const GridTools tools(mesh.grid);
    std::array<std::size_t, 3> size;
    for (Axis axis : {X, Y, Z}) {
        size[axis] = mesh.grid[axis].size() - 1;
    }

    std::vector<unsigned char> coverage(size[X] * size[Y] * size[Z], 0);
    for (const auto& group : mesh.groups) {
        for (const auto& element : group.elements) {
            if (!element.isHexahedron()) {
                continue;
            }
            Cell lower = tools.getCell(mesh.coordinates[element.vertices[0]]);
            Cell upper = lower;
            for (CoordinateId vertex : element.vertices) {
                const Cell cell = tools.getCell(mesh.coordinates[vertex]);
                for (Axis axis : {X, Y, Z}) {
                    lower[axis] = std::min(lower[axis], cell[axis]);
                    upper[axis] = std::max(upper[axis], cell[axis]);
                }
            }
            for (CellDir z = lower[Z]; z < upper[Z]; ++z) {
                for (CellDir y = lower[Y]; y < upper[Y]; ++y) {
                    for (CellDir x = lower[X]; x < upper[X]; ++x) {
                        ++coverage[(z * size[Y] + y) * size[X] + x];
                    }
                }
            }
        }
    }
    return coverage;
}

}


class StaircaseMesherTest : public ::testing::Test {
public:
    static std::size_t countRepeatedElements(const Mesh& mesh)
    {
        std::set<std::set<CoordinateId>> verticesSets;
        std::set<CoordinateIds> lineVerticesSets;
        for (auto const& g : mesh.groups) {
            for (auto const& e : g.elements) {
                if (e.isLine()) {
                    lineVerticesSets.insert(e.vertices);
                }
                else {
                    verticesSets.insert(std::set<CoordinateId>(e.vertices.begin(), e.vertices.end()));  
                }
            }
        }
        return mesh.countElems() - verticesSets.size() - lineVerticesSets.size();
    }

    static void assertMeshEqual(const Mesh& leftMesh, const Mesh& rightMesh) {
        for (Axis axis : { X, Y, Z }) {
            auto& leftGridAxisPlanes = leftMesh.grid[axis];
            auto& rightGridAxisPlanes = rightMesh.grid[axis];

            EXPECT_EQ(leftGridAxisPlanes.size(), rightGridAxisPlanes.size()) << "Current Axis: #" << axis << std::endl;

            for (std::size_t plane = 0; plane != leftGridAxisPlanes.size(); ++plane) {
                EXPECT_EQ(leftGridAxisPlanes[plane], rightGridAxisPlanes[plane])
                    << "Current Axis: #" << axis << std::endl
                    << "Current Plane: #" << plane << std::endl;
            }
        }

        ASSERT_EQ(leftMesh.coordinates.size(), rightMesh.coordinates.size());

        for (CoordinateId id = 0; id < leftMesh.coordinates.size(); ++id) {
            for (auto axis : { X, Y, Z }) {
                EXPECT_EQ(leftMesh.coordinates[id][axis], rightMesh.coordinates[id][axis]);
            }
        }

        ASSERT_EQ(leftMesh.groups.size(), rightMesh.groups.size());

        for (std::size_t g = 0; g < leftMesh.groups.size(); ++g) {
            auto& leftGroup = leftMesh.groups[g];
            auto& rightGroup = rightMesh.groups[g];

            ASSERT_EQ(leftGroup.elements.size(), rightGroup.elements.size()) << "Current Group: #" << g << std::endl;

            for (std::size_t e = 0; e < leftGroup.elements.size(); ++e) {
                auto& resultElement = leftGroup.elements[e];
                auto& expectedElement = rightGroup.elements[e];
                EXPECT_EQ(resultElement.type, expectedElement.type)
                    << "Current Group: #" << g << std::endl
                    << "Current Element: #" << e << std::endl;

                for (CoordinateId v = 0; v != resultElement.vertices.size(); ++v) {
                    EXPECT_EQ(resultElement.vertices[v], expectedElement.vertices[v])
                        << "Current Group: #" << g << std::endl
                        << "Current Element: #" << e << std::endl
                        << "Current Vertex: #" << v << std::endl;
                }

            }
        }
    }
};

TEST_F(StaircaseMesherTest, testStaircaseLinesWithUniformGrid)
{

    const int numberOfCells = 4;
    const float step = 0.25;
    const float offset = 0.5;
    const float lowerCoordinateValue = -0.5;
    const float upperCoordinateValue =  0.5;
    assert((upperCoordinateValue - lowerCoordinateValue) / (numberOfCells) == step);

    Mesh inputMesh;
    inputMesh.grid = GridTools::buildCartesianGrid(lowerCoordinateValue, upperCoordinateValue, numberOfCells + 1);
    inputMesh.coordinates = {
        Coordinate({-0.475, -0.267, 0.452647}),
        Coordinate({ 0.4, 0.1, -0.2}),
    };
    inputMesh.groups.resize(1);
    inputMesh.groups[0].elements = {
        Element({0, 1}, Element::Type::Line),
        Element({1, 0}, Element::Type::Line)
    };

    Mesh expectedMesh;
    expectedMesh.grid = inputMesh.grid;
    expectedMesh.coordinates = {
        Coordinate({0.00, 1.00, 4.00}),     // 0
        Coordinate({1.00, 1.00, 4.00}),     // 1
        Coordinate({1.00, 1.00, 3.00}),     // 2
        Coordinate({1.00, 2.00, 3.00}),     // 3
        Coordinate({2.00, 2.00, 3.00}),     // 4
        Coordinate({2.00, 2.00, 2.00}),     // 5
        Coordinate({3.00, 2.00, 2.00}),     // 6
        Coordinate({3.00, 2.00, 1.00}),     // 7
        Coordinate({4.00, 2.00, 1.00}),     // 8
    };
    for (auto& c: expectedMesh.coordinates) {
        c *= step;
        c -= offset;
    }
    expectedMesh.groups.resize(1);
    expectedMesh.groups[0].elements = {
        Element({0, 1}, Element::Type::Line),
        Element({1, 2}, Element::Type::Line),
        Element({2, 3}, Element::Type::Line),
        Element({3, 4}, Element::Type::Line),
        Element({4, 5}, Element::Type::Line),
        Element({5, 6}, Element::Type::Line),
        Element({6, 7}, Element::Type::Line),
        Element({7, 8}, Element::Type::Line),
        Element({8, 7}, Element::Type::Line),
        Element({7, 6}, Element::Type::Line),
        Element({6, 5}, Element::Type::Line),
        Element({5, 4}, Element::Type::Line),
        Element({4, 3}, Element::Type::Line),
        Element({3, 2}, Element::Type::Line),
        Element({2, 1}, Element::Type::Line),
        Element({1, 0}, Element::Type::Line),
    };

    Mesh resultMesh;
    StaircaseMesherOptions collapserOptions;
    collapserOptions.decimalPlacesInCollapser = 2;
    ASSERT_NO_THROW(resultMesh = StaircaseMesher(inputMesh, collapserOptions).mesh());

    EXPECT_EQ(0, countRepeatedElements(resultMesh));

    assertMeshEqual(resultMesh, expectedMesh);
}


TEST_F(StaircaseMesherTest, testStaircaseLinesWithRectilinearGrid)
{
    Mesh inputMesh;
    inputMesh.grid = Grid(
        {
            std::vector<CoordinateDir>({0.0, 1.0, 2.0}),
            std::vector<CoordinateDir>({-2.0, 0.0, 0.5}),
            std::vector<CoordinateDir>({0.0, 2.0, 6.0})
        }
    );
    inputMesh.coordinates = {
        Coordinate({0.13, -1.3, 0.1}),
        Coordinate({0.9, -0.5, 2.3}),
        Coordinate({1.4, 0.3, 5.5}),
    };

    inputMesh.groups.resize(1);
    inputMesh.groups[0].elements = {
        Element({0, 1}, Element::Type::Line),
        Element({1, 2}, Element::Type::Line),
        Element({2, 1}, Element::Type::Line),
        Element({1, 0}, Element::Type::Line),
    };


    Mesh expectedMesh;
    expectedMesh.grid = inputMesh.grid;
    expectedMesh.coordinates = {
        Coordinate({0.00, 0.00, 0.00}),     // 0
        Coordinate({0.00, 1.00, 0.00}),     // 1
        Coordinate({0.00, 1.00, 1.00}),     // 2
        Coordinate({1.00, 1.00, 1.00}),     // 3
        Coordinate({1.00, 1.00, 2.00}),     // 4
        Coordinate({1.00, 2.00, 2.00}),     // 5
    };
    expectedMesh.coordinates = utils::GridTools{
        expectedMesh.grid}.relativeToAbsolute(expectedMesh.coordinates);
    expectedMesh.groups.resize(1);
    expectedMesh.groups[0].elements = {
        Element({0, 1}, Element::Type::Line),
        Element({1, 2}, Element::Type::Line),
        Element({2, 3}, Element::Type::Line),
        Element({3, 4}, Element::Type::Line),
        Element({4, 5}, Element::Type::Line),
        Element({5, 4}, Element::Type::Line),
        Element({4, 3}, Element::Type::Line),
        Element({3, 2}, Element::Type::Line),
        Element({2, 1}, Element::Type::Line),
        Element({1, 0}, Element::Type::Line),
    };

    Mesh resultMesh;
    StaircaseMesherOptions collapserOptions;
    collapserOptions.decimalPlacesInCollapser = 2;
    ASSERT_NO_THROW(resultMesh = StaircaseMesher(inputMesh, collapserOptions).mesh());

    EXPECT_EQ(0, countRepeatedElements(resultMesh));

    assertMeshEqual(resultMesh, expectedMesh);
}

TEST_F(StaircaseMesherTest, reportsGroupAndPhaseTimings)
{
    Mesh inputMesh = buildTriNonUniformGridMesh();
    inputMesh.groups[0].name = "testGroup";

    StaircaseMesherOptions options;
    options.allow_log = true;

    testing::internal::CaptureStdout();
    StaircaseMesher mesher(inputMesh, options);
    const std::string log = testing::internal::GetCapturedStdout();

    EXPECT_NE(log.find("Meshing group: testGroup"), std::string::npos);
    EXPECT_NE(log.find("Timings."), std::string::npos);
    EXPECT_NE(log.find("surface.slicing:"), std::string::npos);
    EXPECT_NE(log.find("Total:"), std::string::npos);

    const auto& timings = mesher.getTimings();
    ASSERT_EQ(11u, timings.size());
    EXPECT_EQ("buildSurfaceMesh", timings.front().phase);
    EXPECT_EQ("collapseNodes", timings.back().phase);
    for (const auto& timing : timings) {
        EXPECT_GE(timing.seconds, 0.0);
    }
}

TEST_F(StaircaseMesherTest, testTriNonUniformGridStaircase)
{
    Mesh out;
    StaircaseMesherOptions options;
    options.compress = false;
    ASSERT_NO_THROW(out = StaircaseMesher(buildTriNonUniformGridMesh(), options).mesh());

    EXPECT_EQ(0, countRepeatedElements(out));
    EXPECT_EQ(6, out.groups[0].elements.size());
    EXPECT_EQ(4, countMeshElementsIf(out, isQuad));
    EXPECT_EQ(2, countMeshElementsIf(out, isLine));
    EXPECT_EQ(0, countMeshElementsIf(out, isNode));
}

TEST_F(StaircaseMesherTest, testStaircaseTriangleWithUniformGrid)
{

    float lowerCoordinateValue = -0.5;
    float upperCoordinateValue = 0.5;
    int numberOfCells = 4;
    float step = 0.25;
    assert((upperCoordinateValue - lowerCoordinateValue) / (numberOfCells) == step);

    Mesh inputMesh;
    inputMesh.grid = GridTools::buildCartesianGrid(lowerCoordinateValue, upperCoordinateValue, numberOfCells + 1);
    inputMesh.coordinates = {
        Coordinate({-0.475, -0.15, -0.480}),
        Coordinate({ 0.475, -0.15, -0.480}),
        Coordinate({ 0.0, 0.15, 0.30}),
    };
    inputMesh.groups.resize(1);
    inputMesh.groups[0].elements = {  
        Element({0, 1, 2}, Element::Type::Surface)
    };

    Mesh resultMesh;
    StaircaseMesherOptions options;
    options.compress = false;
    options.decimalPlacesInCollapser = 2;
    ASSERT_NO_THROW(resultMesh = StaircaseMesher(inputMesh, options).mesh());

    EXPECT_EQ(0, countRepeatedElements(resultMesh));
    EXPECT_EQ(12, resultMesh.groups[0].elements.size());
    EXPECT_EQ(10, countMeshElementsIf(resultMesh, isQuad));
    EXPECT_EQ(2, countMeshElementsIf(resultMesh, isLine)); 
    EXPECT_EQ(0, countMeshElementsIf(resultMesh, isNode));
}

TEST_F(StaircaseMesherTest, testStaircaseWithCompression)
{
    float lowerCoordinateValue = -0.5;
    float upperCoordinateValue = 0.5;
    int numberOfCells = 4;
    float step = 0.25;
    assert((upperCoordinateValue - lowerCoordinateValue) / (numberOfCells) == step);

    Mesh inputMesh;
    inputMesh.grid = GridTools::buildCartesianGrid(lowerCoordinateValue, upperCoordinateValue, numberOfCells + 1);
    inputMesh.coordinates = {
        Coordinate({ -0.475, -0.15, 0     }),
        Coordinate({  0.475, -0.15, 0     }),
        Coordinate({  0.0  ,  0.15, 0     }),
        Coordinate({  0.0  ,  0.15, 0.475 })
    };
    inputMesh.groups.resize(2);
    inputMesh.groups[0].elements = {  
        Element({0, 1, 2}, Element::Type::Surface),
        Element({2, 3}, Element::Type::Line)
    };
    inputMesh.groups[1].elements = {  
        Element({0, 2}, Element::Type::Line),
        Element({2, 3}, Element::Type::Line)
    };

    StaircaseMesherOptions nonCompressionOption;
    nonCompressionOption.compress = false;
    nonCompressionOption.decimalPlacesInCollapser = 2;
    Mesh nonCompressedMesh = StaircaseMesher(inputMesh, nonCompressionOption).mesh();
    Mesh compressedMesh;
    StaircaseMesherOptions compressOption;
    compressOption.compress = true;
    compressOption.decimalPlacesInCollapser = 2;
    ASSERT_NO_THROW(compressedMesh = StaircaseMesher(inputMesh, compressOption).mesh());

    EXPECT_EQ(3, countRepeatedElements(nonCompressedMesh));
    EXPECT_EQ(7, nonCompressedMesh.groups[0].elements.size());
    EXPECT_EQ(6, nonCompressedMesh.groups[1].elements.size());
    EXPECT_EQ(4, countMeshElementsIf(nonCompressedMesh, isQuad));
    EXPECT_EQ(9, countMeshElementsIf(nonCompressedMesh, isLine)); 
    EXPECT_EQ(0, countMeshElementsIf(nonCompressedMesh, isNode));

    EXPECT_EQ(1, countRepeatedElements(compressedMesh));
    EXPECT_EQ(3, compressedMesh.groups[0].elements.size());
    EXPECT_EQ(6, nonCompressedMesh.groups[1].elements.size());
    EXPECT_EQ(1, countMeshElementsIf(compressedMesh, isQuad));
    EXPECT_EQ(8, countMeshElementsIf(compressedMesh, isLine)); 
    EXPECT_EQ(0, countMeshElementsIf(compressedMesh, isNode));
}

TEST_F(StaircaseMesherTest, mesh_tetrahedron_volume_2x2){

	Mesh m = buildCubeVolumeMesh(0.5);
    meshlib::meshers::StaircaseMesherOptions opts;
    opts.volumeGroups.insert(0);

// #if APP_LOADED
//     vtkIO::exportMeshToVTU("testData/cases/mesh_tetrahedron_volume_2x2_before.vtk", m);
//     vtkIO::exportGridToVTU("testData/cases/mesh_tetrahedron_volume_2x2_before_grid.vtk", m.grid);
// #endif

    auto staircasedMesh = StaircaseMesher{m, opts }.mesh();

// #if APP_LOADED
//     vtkIO::exportMeshToVTU("testData/cases/mesh_tetrahedron_volume_2x2_after.vtk", staircasedMesh);
//     vtkIO::exportGridToVTU("testData/cases/mesh_tetrahedron_volume_2x2_after_grid.vtk", staircasedMesh.grid);
// #endif

    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isTriangle));
    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isQuad));
    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isTetrahedron));
    // The four columns the volume is filled with are compressed into a single box.
    EXPECT_EQ(1, countMeshElementsIf(staircasedMesh, isHexahedron));
    EXPECT_EQ(8, staircasedMesh.coordinates.size());

}

TEST_F(StaircaseMesherTest, mesh_surface_volume_2x2){

	Mesh m = buildCubeSurfaceMesh(0.5);
    meshlib::meshers::StaircaseMesherOptions opts;
    opts.volumeGroups.insert(0);
    // opts.isVolume = true;
    auto staircasedMesh = StaircaseMesher{m, opts }.mesh();

    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isTriangle));
    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isQuad));
    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isTetrahedron));
    EXPECT_EQ(1, countMeshElementsIf(staircasedMesh, isHexahedron));
    EXPECT_EQ(8, staircasedMesh.coordinates.size());

}

TEST_F(StaircaseMesherTest, mesh_surface_volume_2x2_without_compression){

	Mesh m = buildCubeSurfaceMesh(0.5);
    meshlib::meshers::StaircaseMesherOptions opts;
    opts.volumeGroups.insert(0);
    opts.compress = false;
    auto staircasedMesh = StaircaseMesher{m, opts }.mesh();

    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isQuad));
    EXPECT_EQ(4, countMeshElementsIf(staircasedMesh, isHexahedron));
    EXPECT_EQ(18, staircasedMesh.coordinates.size());

}

TEST_F(StaircaseMesherTest, mesh_surface_volume_with_fin_meshes_fin_as_surface){

    Mesh m = buildCubeSurfaceMeshWithFin(0.5);
    m.groups[0].name = "solid_with_fin";
    meshlib::meshers::StaircaseMesherOptions opts;
    opts.volumeGroups.insert(0);
    opts.compress = false;

    Mesh staircasedMesh;
    ASSERT_NO_THROW(staircasedMesh = StaircaseMesher(m, opts).mesh());

    ASSERT_EQ(1, staircasedMesh.groups.size());
    EXPECT_EQ("solid_with_fin", staircasedMesh.groups[0].name);
    // Same hexahedra as the cube alone, plus the staircased fin.
    EXPECT_EQ(4, countMeshElementsIf(staircasedMesh, isHexahedron));
    EXPECT_GT(countMeshElementsIf(staircasedMesh, isQuad), 0);
    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isTriangle));
    for (const Element& element : staircasedMesh.groups[0].elements) {
        if (!element.isQuad()) {
            continue;
        }
        for (CoordinateId vertex : element.vertices) {
            EXPECT_GE(staircasedMesh.coordinates[vertex][X], 1.0);
        }
    }
}

TEST_F(StaircaseMesherTest, mesh_surface_volume_with_quad_fin_meshes_fin_as_surface){

    Mesh m = buildCubeSurfaceMeshWithQuadFin(0.5);
    meshlib::meshers::StaircaseMesherOptions opts;
    opts.volumeGroups.insert(0);
    opts.compress = false;

    Mesh staircasedMesh;
    ASSERT_NO_THROW(staircasedMesh = StaircaseMesher(m, opts).mesh());

    ASSERT_EQ(1, staircasedMesh.groups.size());
    EXPECT_EQ(4, countMeshElementsIf(staircasedMesh, isHexahedron));
    bool hasFin = false;
    for (const Element& element : staircasedMesh.groups[0].elements) {
        if (!element.isQuad()) {
            continue;
        }
        for (CoordinateId vertex : element.vertices) {
            hasFin |= staircasedMesh.coordinates[vertex][X] > 1.0 + 1e-6;
        }
    }
    EXPECT_TRUE(hasFin);
}

TEST_F(StaircaseMesherTest, mesh_surface_volume_without_closed_part_is_rejected){

    Mesh m = buildTetSurfaceMesh(0.5);
    m.groups[0].elements.pop_back();
    meshlib::meshers::StaircaseMesherOptions opts;
    opts.volumeGroups.insert(0);

    EXPECT_THROW(StaircaseMesher(m, opts), std::runtime_error);
}

TEST_F(StaircaseMesherTest, mesh_surface_volume_2x2_does_not_compress_split_hexahedra){

	Mesh m = buildCubeSurfaceMesh(0.5);
    meshlib::meshers::StaircaseMesherOptions opts;
    opts.volumeGroups.insert(0);
    opts.compress = true;
    opts.splitHexahedra = true;
    auto staircasedMesh = StaircaseMesher{m, opts }.mesh();

    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isQuad));
    EXPECT_EQ(8, countMeshElementsIf(staircasedMesh, isHexahedron));
    EXPECT_EQ(27, staircasedMesh.coordinates.size());

}

TEST_F(StaircaseMesherTest, mesh_surface_not_volume_2x2){

	Mesh m = buildCubeSurfaceMesh(0.5);
    meshlib::meshers::StaircaseMesherOptions opts;
    opts.compress = false;
    // opts.isVolume = true;
    auto staircasedMesh = StaircaseMesher{m, opts }.mesh();

    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isTriangle));
    EXPECT_EQ(24, countMeshElementsIf(staircasedMesh, isQuad));
    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isTetrahedron));
    EXPECT_EQ(0, countMeshElementsIf(staircasedMesh, isHexahedron));

}

TEST_F(StaircaseMesherTest, meshesSelectedNonzeroVolumeGroupWithHexahedra)
{
    Mesh mesh = buildCubeSurfaceMesh(0.5);
    mesh.groups[0].name = "surface";
    mesh.groups.push_back(mesh.groups[0]);
    mesh.groups[1].name = "volume";
    StaircaseMesherOptions options;
    options.compress = false;
    options.volumeGroups.insert(1);

    const Mesh result = StaircaseMesher(mesh, options).mesh();

    EXPECT_EQ("surface", result.groups[0].name);
    EXPECT_EQ("volume", result.groups[1].name);
    EXPECT_EQ(24, std::count_if(
        result.groups[0].elements.begin(), result.groups[0].elements.end(), isQuad));
    EXPECT_EQ(4, std::count_if(
        result.groups[1].elements.begin(), result.groups[1].elements.end(), isHexahedron));
    EXPECT_EQ(26, result.coordinates.size());
}

TEST_F(StaircaseMesherTest, compressesSurfaceAndVolumeGroupsIndependently)
{
    Mesh mesh = buildCubeSurfaceMesh(0.5);
    mesh.groups[0].name = "surface";
    mesh.groups.push_back(mesh.groups[0]);
    mesh.groups[1].name = "volume";
    StaircaseMesherOptions options;
    options.volumeGroups.insert(1);

    const Mesh result = StaircaseMesher(mesh, options).mesh();

    EXPECT_EQ("surface", result.groups[0].name);
    EXPECT_EQ("volume", result.groups[1].name);
    EXPECT_EQ(6, std::count_if(
        result.groups[0].elements.begin(), result.groups[0].elements.end(), isQuad));
    EXPECT_EQ(6, result.groups[0].elements.size());
    EXPECT_EQ(1, result.groups[1].elements.size());
    EXPECT_EQ(1, std::count_if(
        result.groups[1].elements.begin(), result.groups[1].elements.end(), isHexahedron));
    EXPECT_EQ(8, result.coordinates.size());
}

#if APP_LOADED

TEST_F(StaircaseMesherTest, meshIsTheSameForAnyNumberOfThreads)
{
    auto mesh = vtkIO::readInputMesh("testData/cases/sphere/sphere.stl");
    for (auto axis : {X, Y, Z}) {
        mesh.grid[axis] = utils::GridTools::linspace(-100.0, 100.0, 101);
    }
    StaircaseMesherOptions surface;
    StaircaseMesherOptions volume;
    volume.volumeGroups.insert(0);

    for (const auto& options : {surface, volume}) {
        const Mesh reference = withNumberOfThreads(1, [&] {
            return StaircaseMesher{mesh, options}.mesh();
        });
        for (const int threads : {2, 7, 48}) {
            SCOPED_TRACE("threads = " + std::to_string(threads));
            EXPECT_EQ(reference, withNumberOfThreads(threads, [&] {
                return StaircaseMesher{mesh, options}.mesh();
            }));
        }
    }
}

TEST_F(StaircaseMesherTest, fillsSphereAsSingleClosedUnitHexahedralVolume)
{
    auto mesh = vtkIO::readInputMesh("testData/cases/sphere/sphere.stl");
    
    mesh.grid[X] = utils::GridTools::linspace(-100.0, 100.0, 51); 
    mesh.grid[Y] = utils::GridTools::linspace(-100.0, 100.0, 51); 
    mesh.grid[Z] = utils::GridTools::linspace(-100.0, 100.0, 51);

    ASSERT_TRUE(isSingleClosedSurface(mesh.groups[0].elements));

    StaircaseMesherOptions options;
    options.volumeGroups.insert(0);
    options.splitHexahedra = true;

    // vtkIO::exportMeshToVTU("testData/cases/sphere/sphere.volume.before.vtk", mesh);
    const Mesh result = StaircaseMesher{mesh, options}.mesh();
    // vtkIO::exportMeshToVTU("testData/cases/sphere/sphere.volume.after.vtk", result);

    EXPECT_EQ(7967, countMeshElementsIf(result, isHexahedron));
    EXPECT_EQ(result.countElems(), countMeshElementsIf(result, isHexahedron));
    EXPECT_TRUE(isSingleClosedHexahedralVolume(result));
}

TEST_F(StaircaseMesherTest, fillsSphereWithStaircaseGapsAsClosedVolume)
{
    struct Resolution {
        int cells;
        std::size_t hexahedra;
    };
    const std::array<Resolution, 3> resolutions{{
        {104, 2096}, {350, 23718}, {400, 30980}}};

    for (const Resolution& resolution : resolutions) {
        SCOPED_TRACE("cells per axis = " + std::to_string(resolution.cells));

        auto mesh = vtkIO::readInputMesh("testData/cases/sphere/sphere.stl");
        for (auto axis : {X, Y, Z}) {
            mesh.grid[axis] = utils::GridTools::linspace(
                -100.0, 100.0, resolution.cells + 1);
        }

        StaircaseMesherOptions options;
        options.volumeGroups.insert(0);
        // One hexahedron for each run of filled cells.
        options.compress = false;

        const Mesh result = StaircaseMesher{mesh, options}.mesh();

        EXPECT_EQ(resolution.hexahedra, countMeshElementsIf(result, isHexahedron));
        EXPECT_EQ(result.countElems(), countMeshElementsIf(result, isHexahedron));
    }
}

TEST_F(StaircaseMesherTest, compressesFilledSphereWithoutChangingTheOccupiedCells)
{
    struct Resolution {
        int cells;
        std::size_t hexahedra;
        std::size_t compressedHexahedra;
    };
    const std::array<Resolution, 2> resolutions{{
        {104, 2096, 1087}, {400, 30980, 18020}}};

    for (const Resolution& resolution : resolutions) {
        SCOPED_TRACE("cells per axis = " + std::to_string(resolution.cells));

        auto mesh = vtkIO::readInputMesh("testData/cases/sphere/sphere.stl");
        for (auto axis : {X, Y, Z}) {
            mesh.grid[axis] = utils::GridTools::linspace(
                -100.0, 100.0, resolution.cells + 1);
        }

        StaircaseMesherOptions options;
        options.volumeGroups.insert(0);
        options.compress = false;
        const Mesh uncompressed = StaircaseMesher{mesh, options}.mesh();
        options.compress = true;
        const Mesh compressed = StaircaseMesher{mesh, options}.mesh();

        EXPECT_EQ(resolution.hexahedra, countMeshElementsIf(uncompressed, isHexahedron));
        EXPECT_EQ(resolution.compressedHexahedra, countMeshElementsIf(compressed, isHexahedron));
        EXPECT_EQ(compressed.countElems(), countMeshElementsIf(compressed, isHexahedron));

        // Each cell stays covered by exactly the same number of hexahedra.
        const bool sameCoverage = countHexahedraCoveringCells(uncompressed)
            == countHexahedraCoveringCells(compressed);
        EXPECT_TRUE(sameCoverage);
    }
}

TEST_F(StaircaseMesherTest, staircasedSphereSurfaceHasNoBoundaryAtFourHundredCells)
{
    auto mesh = vtkIO::readInputMesh("testData/cases/sphere/sphere.stl");
    for (auto axis : {X, Y, Z}) {
        mesh.grid[axis] = utils::GridTools::linspace(-100.0, 100.0, 401);
    }

    StaircaseMesherOptions options;
    options.compress = false;

    const Mesh result = StaircaseMesher{mesh, options}.mesh();

    EXPECT_EQ(0, countBoundaryEdges(result.groups[0].elements));
}

TEST_F(StaircaseMesherTest, fillsAlhambraAsSingleClosedUnitHexahedralVolume)
{
    auto mesh = vtkIO::readInputMesh("testData/cases/alhambra/alhambra.stl");
    mesh.grid[X] = utils::GridTools::linspace(-60.0, 60.0, 61);
    mesh.grid[Y] = utils::GridTools::linspace(-60.0, 60.0, 61);
    mesh.grid[Z] = utils::GridTools::linspace(-1.872734, 11.236404, 8);
    ASSERT_TRUE(isSingleClosedSurface(mesh.groups[0].elements));

    StaircaseMesherOptions options;
    options.volumeGroups.insert(0);
    options.splitHexahedra = true;

    // vtkIO::exportMeshToVTU("testData/cases/alhambra/alhambra.volume.before.vtk", mesh);
    const Mesh result = StaircaseMesher{mesh, options}.mesh();
    // vtkIO::exportMeshToVTU("testData/cases/alhambra/alhambra.volume.after.vtk", result);

    EXPECT_EQ(7255, countMeshElementsIf(result, isHexahedron));
    EXPECT_EQ(result.countElems(), countMeshElementsIf(result, isHexahedron));
    EXPECT_TRUE(isSingleClosedHexahedralVolume(result));

}

TEST_F(StaircaseMesherTest, preserves_topological_closedness_for_alhambra)
{
    auto mesh = vtkIO::readInputMesh("testData/cases/alhambra/alhambra.stl");
    
    mesh.grid[X] = utils::GridTools::linspace(-60.0, 60.0, 61); 
    mesh.grid[Y] = utils::GridTools::linspace(-60.0, 60.0, 61); 
    mesh.grid[Z] = utils::GridTools::linspace(-1.872734, 11.236404, 8);
    StaircaseMesherOptions options;
    options.compress = false;
    auto staircasedMesh = StaircaseMesher{mesh, options}.mesh();
    
    EXPECT_TRUE(meshTools::isAClosedTopology(mesh.groups[0].elements));
    EXPECT_TRUE(meshTools::isAClosedTopology(staircasedMesh.groups[0].elements));
}

TEST_F(StaircaseMesherTest, preserves_topological_closedness_for_sphere)
{
    auto mesh = vtkIO::readInputMesh("testData/cases/sphere/sphere.stl");
    for (auto x: {X,Y,Z}) {
        mesh.grid[x] = utils::GridTools::linspace(-50.0, 50.0, 26); 
    }

    StaircaseMesherOptions options;
    options.compress = false;
    auto staircasedMesh = StaircaseMesher{mesh, options}.mesh();
    
    EXPECT_TRUE(meshTools::isAClosedTopology(mesh.groups[0].elements));
    EXPECT_TRUE(meshTools::isAClosedTopology(staircasedMesh.groups[0].elements));

    // //For debugging.
	// meshTools::convertToAbsoluteCoordinates(staircasedMesh);
	// vtkIO::exportMeshToVTU("testData/cases/sphere/sphere.sliced.vtk", staircasedMesh);

	// auto contourMesh = meshTools::buildMeshFromContours(staircasedMesh);
	// vtkIO::exportMeshToVTU("testData/cases/sphere/sphere.contour.vtk", contourMesh);
}

TEST_F(StaircaseMesherTest, selectiveStaircaser_preserves_topological_closedness_for_sphere)
{
    const std::string inputFilename = "testData/cases/sphere/sphere.stl";
    auto mesh = vtkIO::readInputMesh("testData/cases/sphere/sphere.stl");
    for (auto x: {X,Y,Z}) {
        mesh.grid[x] = utils::GridTools::linspace(-50.0, 50.0, 26); 
    }

    // SurfaceMesh

    auto surfaceMesh = meshlib::utils::meshTools::buildMeshFilteringElements(mesh, meshlib::utils::meshTools::isNotTetrahedron);

    // Slicer

    auto slicedMesh = meshlib::core::Slicer{surfaceMesh}.getMesh();

    // Collapser

    auto collapsedMesh = meshlib::core::Collapser{slicedMesh, 4}.getMesh();

    // Selection the specific cells to staircase and generate the result Mesh

    std::set<Cell> cellSet;

    for (int x = 0; x < 26; ++x) {
        for (int y = 0; y < 26; ++y) {
            for (int z = 0; z < 13; ++z) {  
                cellSet.insert(Cell{x, y, z});
            }
        }
    }

    meshlib::core::Staircaser staircaser{ collapsedMesh };

    auto resultMesh = staircaser.getSelectiveMesh(cellSet, meshlib::core::Staircaser::GapsFillingType::Insert);

    RedundancyCleaner::removeOverlappedDimensionOneAndLowerElementsAndEquivalentSurfaces(resultMesh);
    utils::meshTools::reduceGrid(resultMesh, mesh.grid);
    utils::meshTools::convertToAbsoluteCoordinates(resultMesh);
    
    EXPECT_TRUE(meshTools::isAClosedTopology(mesh.groups[0].elements));
    EXPECT_TRUE(meshTools::isAClosedTopology(resultMesh.groups[0].elements));   
    
    // // For debugging
    // std::filesystem::path outputFolder = meshlib::vtkIO::getFolder(inputFilename);
    // auto basename = meshlib::vtkIO::getBasename(inputFilename);
    // meshlib::vtkIO::exportMeshToVTU(outputFolder / (basename + ".tessellator.selective.vtk"), resultMesh);
    // meshlib::vtkIO::exportGridToVTU(outputFolder / (basename + ".tessellator.selective.grid.vtk"), resultMesh.grid);
}

TEST_F(StaircaseMesherTest, selectiveStaircaser_preserves_topological_closedness_for_alhambra)
{
    const std::string inputFilename = "testData/cases/alhambra/alhambra.stl";
    auto mesh = vtkIO::readInputMesh("testData/cases/alhambra/alhambra.stl");
    
    mesh.grid[X] = utils::GridTools::linspace(-60.0, 60.0, 61); 
    mesh.grid[Y] = utils::GridTools::linspace(-60.0, 60.0, 61); 
    mesh.grid[Z] = utils::GridTools::linspace(-1.872734, 11.236404, 8);
    
    // SurfaceMesh

    auto surfaceMesh = meshlib::utils::meshTools::buildMeshFilteringElements(mesh, meshlib::utils::meshTools::isNotTetrahedron);

    // Slicer

    auto slicedMesh = meshlib::core::Slicer{surfaceMesh}.getMesh();

    // Collapser

    auto collapsedMesh = meshlib::core::Collapser{slicedMesh, 2}.getMesh();

    // Selection the specific cells to staircase and generate the result Mesh

    std::set<Cell> cellSet;

    for (int x = 0; x < 31; ++x) {
        for (int y = 0; y < 61; ++y) {
            for (int z = 0; z < 8; ++z) {  
                cellSet.insert(Cell{x, y, z});
            }
        }
    }

    auto resultMesh = meshlib::core::Staircaser{ collapsedMesh }.getSelectiveMesh(cellSet);

    RedundancyCleaner::removeOverlappedDimensionOneAndLowerElementsAndEquivalentSurfaces(resultMesh);
    utils::meshTools::reduceGrid(resultMesh, mesh.grid);
    utils::meshTools::convertToAbsoluteCoordinates(resultMesh);
    
    EXPECT_TRUE(meshTools::isAClosedTopology(mesh.groups[0].elements));
    EXPECT_TRUE(meshTools::isAClosedTopology(resultMesh.groups[0].elements));

    // // For debugging
    // std::filesystem::path outputFolder = meshlib::vtkIO::getFolder(inputFilename);
    // auto basename = meshlib::vtkIO::getBasename(inputFilename);
    // meshlib::vtkIO::exportMeshToVTU(outputFolder / (basename + ".tessellator.selective.vtk"), resultMesh);
    // meshlib::vtkIO::exportGridToVTU(outputFolder / (basename + ".tessellator.selective.grid.vtk"), resultMesh.grid);
}

TEST_F(StaircaseMesherTest, staircaser_reads_wires_correctly)
{
    const std::string inputFilename = "testData/cases/longPolyline/longPolyline.vtu";
    auto mesh = vtkIO::readInputMesh("testData/cases/longPolyline/longPolyline.vtu");

    mesh.grid[X] = utils::GridTools::linspace(600, 1100.0, 20);
    mesh.grid[Y] = utils::GridTools::linspace(600, 1100.0, 20);
    mesh.grid[Z] = utils::GridTools::linspace(600, 1100.0, 20);

    std::vector<Element::Type> dimensions = { Element::Type::Line };

    // SurfaceMesh

    auto surfaceMesh = meshlib::utils::meshTools::buildMeshFilteringElements(mesh, meshlib::utils::meshTools::isNotTetrahedron);

    // Slicer

    auto slicedMesh = meshlib::core::Slicer{ surfaceMesh, dimensions }.getMesh();

    // Collapser

    auto collapsedMesh = meshlib::core::Collapser{ slicedMesh, 2, dimensions }.getMesh();

    // Selection the specific cells to staircase and generate the result Mesh

    std::set<Cell> cellSet;

    for (int x = 0; x < 20; ++x) {
        for (int y = 0; y < 20; ++y) {
            for (int z = 0; z < 20; ++z) {
                cellSet.insert(Cell{ x, y, z });
            }
        }
    }

    auto resultMesh = meshlib::core::Staircaser{ collapsedMesh }.getMesh();

    RedundancyCleaner::removeOverlappedElementsByDimension(resultMesh, dimensions);
    utils::meshTools::reduceGrid(resultMesh, mesh.grid);
    utils::meshTools::convertToAbsoluteCoordinates(resultMesh);

    assertMeshEqual(StaircaseMesher(mesh).mesh(), resultMesh);

    // // For debugging
    // std::filesystem::path outputFolder = meshlib::vtkIO::getFolder(inputFilename);
    // auto basename = meshlib::vtkIO::getBasename(inputFilename);
    // meshlib::vtkIO::exportMeshToVTU(outputFolder / (basename + ".tessellator.selective.vtk"), resultMesh);
    // meshlib::vtkIO::exportGridToVTU(outputFolder / (basename + ".tessellator.selective.grid.vtk"), resultMesh.grid);
}


#endif

}
