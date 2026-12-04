#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>

#include "core/Compressor.h"
#include "MeshFixtures.h"
#include "utils/MeshTools.h"

using namespace meshlib;
using namespace meshlib::utils::meshTools;

namespace meshlib::tests {

namespace {

using GridIndex = std::array<int, 3>;

GridIndex toGridIndex(const Coordinate& coordinate) {
    return {
        static_cast<int>(std::lround(coordinate[0])),
        static_cast<int>(std::lround(coordinate[1])),
        static_cast<int>(std::lround(coordinate[2]))
    };
}

// Expects the grid is unit spaced, so that coordinates are grid indices.
void expectHexahedronFillsBox(
        const Mesh& mesh, const Element& element,
        const GridIndex& lower, const GridIndex& upper) {
    ASSERT_TRUE(element.isHexahedron());
    const std::array<GridIndex, 8> corners{{
        {{lower[0], lower[1], lower[2]}}, {{upper[0], lower[1], lower[2]}},
        {{upper[0], upper[1], lower[2]}}, {{lower[0], upper[1], lower[2]}},
        {{lower[0], lower[1], upper[2]}}, {{upper[0], lower[1], upper[2]}},
        {{upper[0], upper[1], upper[2]}}, {{lower[0], upper[1], upper[2]}}
    }};
    for (std::size_t k = 0; k < corners.size(); ++k) {
        ASSERT_LT(element.vertices[k], mesh.coordinates.size());
        EXPECT_EQ(corners[k], toGridIndex(mesh.coordinates[element.vertices[k]]))
            << "corner " << k;
    }
}

// Number of hexahedra of the group covering each cell.
std::map<GridIndex, int> cellCoverage(const Mesh& mesh, GroupId groupId) {
    std::map<GridIndex, int> coverage;
    for (const Element& element : mesh.groups[groupId].elements) {
        if (!element.isHexahedron()) {
            continue;
        }
        const GridIndex lower = toGridIndex(mesh.coordinates[element.vertices[0]]);
        const GridIndex upper = toGridIndex(mesh.coordinates[element.vertices[6]]);
        for (int x = lower[0]; x < upper[0]; ++x) {
            for (int y = lower[1]; y < upper[1]; ++y) {
                for (int z = lower[2]; z < upper[2]; ++z) {
                    ++coverage[{x, y, z}];
                }
            }
        }
    }
    return coverage;
}

std::size_t countGroupHexahedra(const Mesh& mesh, GroupId groupId) {
    return std::count_if(
        mesh.groups[groupId].elements.begin(), mesh.groups[groupId].elements.end(),
        [](const Element& element) { return element.isHexahedron(); });
}

}

class CompressorTest : public ::testing::Test {
protected:
    void SetUp() override {
        grid_ = {
            std::vector<double>{0, 1, 2, 3, 4, 5, 6},
            std::vector<double>{0, 1, 2, 3, 4, 5, 6},
            std::vector<double>{0, 1, 2, 3, 4, 5, 6}
        };
    }

    Grid grid_;
};

TEST_F(CompressorTest, Compress2x2QuadsIntoOneSurface) {
    // Create 4 quads arranged in a 2x2 pattern on the same plane
    // They should be merged into a single surface
    
    Mesh mesh;
    mesh.grid = grid_;
    
    // Quad 1: bottom-left (cells 0,0 to 1,1)
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});
    // Quad 2: bottom-right (cells 1,0 to 2,1)
    addQuad(mesh, {1, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 1, 0});
    // Quad 3: top-left (cells 0,1 to 1,2)
    addQuad(mesh, {0, 1, 0}, {1, 1, 0}, {1, 2, 0}, {0, 2, 0});
    // Quad 4: top-right (cells 1,1 to 2,2)
    addQuad(mesh, {1, 1, 0}, {2, 1, 0}, {2, 2, 0}, {1, 2, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 4u);
    
    auto merged = core::Compressor::compressSurfacesInMesh(mesh);
    
    EXPECT_EQ(merged, 3u);
    ASSERT_EQ(mesh.groups.size(), 1u);
    ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
    
    EXPECT_EQ(
        CoordinateIds({0, 4, 8, 7}), 
        mesh.groups[0].elements[0].vertices
    );

}

TEST_F(CompressorTest, CompresRepeatedQuadsIntoOneSurface) {
    // Create 4 quads arranged in a 2x2 pattern on the same plane
    // They should be merged into a single surface
    
    Mesh mesh;
    mesh.grid = grid_;
    
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 2u);
    
    auto merged = core::Compressor::compressSurfacesInMesh(mesh);
    
    EXPECT_EQ(merged, 1u);
    ASSERT_EQ(mesh.groups.size(), 1u);
    ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
    
    EXPECT_EQ(
        CoordinateIds({0, 1, 2, 3}), 
        mesh.groups[0].elements[0].vertices
    );

}

TEST_F(CompressorTest, DoesNotCompressQuadsWithDifferentOrientation) {
    // Create quads on different planes - should not be merged
    
    Mesh mesh;
    mesh.grid = grid_;
    
    // Counter clock-wise quad
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});
    // Adjacent clock-wise quad
    addQuad(mesh, {1, 0, 0}, {1, 1, 0}, {2, 1, 0}, {1, 0, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 2u);
    
    auto merged = core::Compressor::compressSurfacesInMesh(mesh);
    
    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 2u);
}

TEST_F(CompressorTest, DoesNotCompressNonCoplanarQuads) {
    // Create quads on different planes - should not be merged
    
    Mesh mesh;
    mesh.grid = grid_;
    
    // Quad on z=0 plane
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});
    // Quad on z=1 plane (different plane)
    addQuad(mesh, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 2u);
    
    auto merged = core::Compressor::compressSurfacesInMesh(mesh);
    
    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 2u);
}

TEST_F(CompressorTest, DoesNotCompressDisconnectedQuads) {
    // Create quads on same plane but not connected - should not be merged
    
    Mesh mesh;
    mesh.grid = grid_;
    
    // Quad at bottom-left
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});
    // Quad at top-right (disconnected)
    addQuad(mesh, {3, 3, 0}, {4, 3, 0}, {4, 4, 0}, {3, 4, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 2u);
    
    auto merged = core::Compressor::compressSurfacesInMesh(mesh);
    
    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 2u);
}

TEST_F(CompressorTest, CompressWithHoleCreatesInnerContour) {
    // Create 8 quads forming a ring with a hole in the middle
    // The ring decomposes into 4 rectangles (left col, right col, top center, bottom center)
    
    Mesh mesh;
    mesh.grid = grid_;
    
    // Outer ring of quads (leaving center 1,1 to 2,2 empty)
    // Layout:
    //    x=0  x=1   x=2   x=3
    // y=3
    //      [5]   [8]   [6]
    // y=2
    //      [3]   hole  [4]
    // y=1
    //      [1]   [7]   [2]
    // y=0    
    // Bottom row
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});  //  0,  1,  2,  3
    addQuad(mesh, {2, 0, 0}, {3, 0, 0}, {3, 1, 0}, {2, 1, 0});  //  4,  5,  6,  7
    // Middle row (sides only) 
    addQuad(mesh, {0, 1, 0}, {1, 1, 0}, {1, 2, 0}, {0, 2, 0});  //  3,  2,  8,  9
    addQuad(mesh, {2, 1, 0}, {3, 1, 0}, {3, 2, 0}, {2, 2, 0});  //  7,  6, 10, 11
    // Top row 
    addQuad(mesh, {0, 2, 0}, {1, 2, 0}, {1, 3, 0}, {0, 3, 0});  //  9,  8, 12, 13
    addQuad(mesh, {2, 2, 0}, {3, 2, 0}, {3, 3, 0}, {2, 3, 0});  // 11, 10, 14, 15
    // Corners to complete the ring
    addQuad(mesh, {1, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 1, 0});  //  1,  4,  7,  2
    addQuad(mesh, {1, 3, 0}, {1, 2, 0}, {2, 2, 0}, {2, 3, 0});  // 12,  8, 11, 15
    
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 8u);
    
    auto merged = core::Compressor::compressSurfacesInMesh(mesh);

    auto finalCount = countMeshElementsIf(mesh, isQuad);
    
    // Optimal decomposition: 4 rectangles
    // - Bottom row (quads 1,7,2): cells x=0-3, y=0-1
    // - Left center (quad 3): cell x=0-1, y=1-2
    // - Top row (quads 5, 8, 6): cell x=0-3, y=2-3
    // - Right center (quad 4): cell x=2-3, y=1-2
    EXPECT_EQ(finalCount, 4u);
    EXPECT_EQ(merged, 4u); // 8 - 4 = 4 surfaces merged
    
    EXPECT_EQ(
        CoordinateIds({0, 5, 6, 3}), 
        mesh.groups[0].elements[0].vertices
    );
    
    EXPECT_EQ(
        CoordinateIds({3, 2, 8, 9}), 
        mesh.groups[0].elements[1].vertices
    );
    
    EXPECT_EQ(
        CoordinateIds({9, 10, 14, 13}), 
        mesh.groups[0].elements[2].vertices
    );
    
    EXPECT_EQ(
        CoordinateIds({7, 6, 10, 11}), 
        mesh.groups[0].elements[3].vertices
    );
}

TEST_F(CompressorTest, DoesNotCompressQuadsWithDifferentNormals) {
    // Create quads with different normal directions - should not be merged
    
    Mesh mesh;
    mesh.grid = grid_;
    
    // Quad on z=0 plane, normal pointing +z
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});
    // Quad on y=0 plane, normal pointing +y (different orientation)
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 0, 1}, {0, 0, 1});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 2u);
    
    auto merged = core::Compressor::compressSurfacesInMesh(mesh);
    
    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 2u);
}

TEST_F(CompressorTest, CompressRingRoundTrip) {
    // Create ring of 8 quads, compress
    
    Mesh mesh;
    mesh.grid = grid_;
    
    // Outer ring of quads (leaving center 1,1 to 2,2 empty)
    // Layout:
    //    x=0  x=1   x=2   x=3   x=4
    // y=4
    //      [10]   [09]   [08]   [07]
    // y=3                        
    //      [11]                 [06] 
    // y=2                           
    //      [12]                 [05] 
    // y=1                        
    //      [01]   [02]   [03]   [04]
    // y=0    
    // Bottom row
    
    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});  // 01
    addQuad(mesh, {1, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 1, 0});  // 02
    addQuad(mesh, {2, 0, 0}, {3, 0, 0}, {3, 1, 0}, {2, 1, 0});  // 03
    addQuad(mesh, {3, 0, 0}, {4, 0, 0}, {4, 1, 0}, {3, 1, 0});  // 04
    addQuad(mesh, {3, 1, 0}, {4, 1, 0}, {4, 2, 0}, {3, 2, 0});  // 05
    addQuad(mesh, {3, 2, 0}, {4, 2, 0}, {4, 3, 0}, {3, 3, 0});  // 06
    addQuad(mesh, {3, 3, 0}, {4, 3, 0}, {4, 4, 0}, {3, 4, 0});  // 07
    addQuad(mesh, {2, 3, 0}, {3, 3, 0}, {3, 4, 0}, {2, 4, 0});  // 08
    addQuad(mesh, {1, 4, 0}, {1, 3, 0}, {2, 3, 0}, {2, 4, 0});  // 09
    addQuad(mesh, {0, 3, 0}, {1, 3, 0}, {1, 4, 0}, {0, 4, 0});  // 10
    addQuad(mesh, {0, 2, 0}, {1, 2, 0}, {1, 3, 0}, {0, 3, 0});  // 11
    addQuad(mesh, {0, 1, 0}, {1, 1, 0}, {1, 2, 0}, {0, 2, 0});  // 12
    
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 12u);
    
    // Compress: 12 quads -> 4 surfaces ()
    auto merged = core::Compressor::compressSurfacesInMesh(mesh);
    EXPECT_EQ(merged, 8u); // 12 - 4 = 4 surfaces merged
    auto compressedCount = countMeshElementsIf(mesh, isQuad);
    EXPECT_EQ(compressedCount, 4u);
}

TEST_F(CompressorTest, Compress3x3GridRoundTrip) {
    // Create 9 quads in 3x3 grid, compress to 1 surface
    
    Mesh mesh;
    mesh.grid = grid_;
    
    // 3x3 grid of quads
    // Layout:
    //    x=0  x=1   x=2   x=3
    // y=3
    //      [3]   [6]   [9]
    // y=2
    //      [2]   [5]   [8]
    // y=1
    //      [1]   [4]   [7]
    // y=0
    //  
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            addQuad(mesh, 
                {i, j, 0}, {i+1, j, 0}, 
                {i+1, j+1, 0}, {i, j+1, 0});
        }
    }
    
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 9u);
    
    // Compress: 9 quads -> 1 surface
    auto merged = core::Compressor::compressSurfacesInMesh(mesh);
    EXPECT_EQ(merged, 8u);
    EXPECT_EQ(countMeshElementsIf(mesh, isQuad), 1u);
    
    EXPECT_EQ(
        CoordinateIds({0, 12, 15, 7}), 
        mesh.groups[0].elements[0].vertices
    );
}

// ============== Line Compression Tests ==============

TEST_F(CompressorTest, Compress2CollinearLinesIntoOne) {
    Mesh mesh;
    mesh.grid = grid_;
    
    addLine(mesh, {0, 0, 0}, {1, 0, 0});
    addLine(mesh, {1, 0, 0}, {2, 0, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
    
    auto merged = core::Compressor::compressLinesInMesh(mesh);
    
    EXPECT_EQ(merged, 1u);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 1u);
    
    ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
    const auto& line = mesh.groups[0].elements[0];
    EXPECT_EQ(line.type, Element::Type::Line);
    EXPECT_EQ(CoordinateIds({0, 2}), line.vertices);
}

TEST_F(CompressorTest, CompressRepeatedLinesIntoOne) {
    Mesh mesh;
    mesh.grid = grid_;
    
    addLine(mesh, {0, 0, 0}, {1, 0, 0});
    addLine(mesh, {0, 0, 0}, {1, 0, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
    
    auto merged = core::Compressor::compressLinesInMesh(mesh);
    
    EXPECT_EQ(merged, 1u);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 1u);
    
    ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
    const auto& line = mesh.groups[0].elements[0];
    EXPECT_EQ(line.type, Element::Type::Line);
    EXPECT_EQ(CoordinateIds({0, 1}), line.vertices);
}

TEST_F(CompressorTest, DoesNotCompressNonCollinearLines) {
    Mesh mesh;
    mesh.grid = grid_;
    
    addLine(mesh, {0, 0, 0}, {1, 0, 0});
    addLine(mesh, {0, 0, 0}, {0, 1, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
    
    auto merged = core::Compressor::compressLinesInMesh(mesh);
    
    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
}

TEST_F(CompressorTest, DoesNotCompressDisconnectedLines) {
    Mesh mesh;
    mesh.grid = grid_;
    
    addLine(mesh, {0, 0, 0}, {1, 0, 0});
    addLine(mesh, {3, 0, 0}, {4, 0, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
    
    auto merged = core::Compressor::compressLinesInMesh(mesh);
    
    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
}

TEST_F(CompressorTest, DoesNotCompressOverlappingOppositeDirectionLines) {
    Mesh mesh;
    mesh.grid = grid_;
    
    addLine(mesh, {0, 0, 0}, {1, 0, 0});
    addLine(mesh, {1, 0, 0}, {0, 0, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
    
    auto merged = core::Compressor::compressLinesInMesh(mesh);
    
    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
}

TEST_F(CompressorTest, DoesNotCompressConnectedOppositeDirectionLines) {
    Mesh mesh;
    mesh.grid = grid_;
    
    addLine(mesh, {0, 0, 0}, {1, 0, 0});
    addLine(mesh, {2, 0, 0}, {1, 0, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
    
    auto merged = core::Compressor::compressLinesInMesh(mesh);
    
    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 2u);
}

TEST_F(CompressorTest, Compress3LinesIntoOne) {
    Mesh mesh;
    mesh.grid = grid_;
    
    addLine(mesh, {0, 0, 0}, {1, 0, 0});
    addLine(mesh, {1, 0, 0}, {2, 0, 0});
    addLine(mesh, {2, 0, 0}, {3, 0, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 3u);
    
    auto merged = core::Compressor::compressLinesInMesh(mesh);
    
    EXPECT_EQ(merged, 2u);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 1u);
    EXPECT_EQ(CoordinateIds({0, 3}), mesh.groups[0].elements[0].vertices);
}

TEST_F(CompressorTest, Compress5LineRoundTrip) {
    Mesh mesh;
    mesh.grid = grid_;
    
    addLine(mesh, {0, 0, 0}, {0, 1, 0});
    addLine(mesh, {0, 1, 0}, {0, 2, 0});
    addLine(mesh, {0, 2, 0}, {0, 3, 0});
    addLine(mesh, {0, 3, 0}, {0, 4, 0});
    addLine(mesh, {0, 4, 0}, {0, 5, 0});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 5u);
    
    core::Compressor::compressLinesInMesh(mesh);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 1u);
    EXPECT_EQ(CoordinateIds({0, 5}), mesh.groups[0].elements[0].vertices);
}

TEST_F(CompressorTest, CompressMixedDirections) {
    Mesh mesh;
    mesh.grid = grid_;
    
    // Layout:
    //            z
    //           v6
    //            |l6 
    //           v5
    //            |l5     
    //           v0———v1———v2    x
    //        l3 /  l1   l2
    //         v3
    //      l4 /
    //       v4
    //      y

    addLine(mesh, {0, 0, 0}, {1, 0, 0});
    addLine(mesh, {1, 0, 0}, {2, 0, 0});
    addLine(mesh, {0, 0, 0}, {0, 1, 0});
    addLine(mesh, {0, 1, 0}, {0, 2, 0});
    addLine(mesh, {0, 0, 0}, {0, 0, 1});
    addLine(mesh, {0, 0, 1}, {0, 0, 2});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 6u);
    
    auto merged = core::Compressor::compressLinesInMesh(mesh);
    
    EXPECT_EQ(merged, 3u);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 3u);

    EXPECT_EQ(CoordinateIds({0, 2}), mesh.groups[0].elements[0].vertices);
    EXPECT_EQ(CoordinateIds({0, 4}), mesh.groups[0].elements[1].vertices);
    EXPECT_EQ(CoordinateIds({0, 6}), mesh.groups[0].elements[2].vertices);
}

TEST_F(CompressorTest, DoesNotCompressLinesWhenGroupDimensionIsLowerThanSurface) {
    Mesh mesh;
    mesh.grid = grid_;
    
    mesh.groups.resize(3);
    
    for (GroupId g = 0; g < 3; ++g){
        addLine(mesh, {0, 0, 0}, {0, 1, 0}, g);
        addLine(mesh, {0, 1, 0}, {0, 2, 0}, g);
        addLine(mesh, {0, 2, 0}, {0, 3, 0}, g);
        addLine(mesh, {0, 3, 0}, {0, 4, 0}, g);
        addLine(mesh, {0, 4, 0}, {0, 5, 0}, g);
    }
    
    auto dimensions = std::vector<Element::Type>({Element::Type::Volume, Element::Type::Surface, Element::Type::Line});
    
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 15u);
    
    auto merged = core::Compressor::compressLinesInMesh(mesh, dimensions);
    
    EXPECT_EQ(merged, 8u);
    EXPECT_EQ(countMeshElementsIf(mesh, isLine), 7u);

    EXPECT_EQ(1, mesh.groups[0].elements.size());
    EXPECT_EQ(1, mesh.groups[1].elements.size());
    EXPECT_EQ(5, mesh.groups[2].elements.size());
    EXPECT_EQ(CoordinateIds({0, 5}), mesh.groups[0].elements[0].vertices);
    EXPECT_EQ(CoordinateIds({0, 5}), mesh.groups[1].elements[0].vertices);
}

TEST_F(CompressorTest, DoesNotCompressLinesInsideASingleCell) {
    Mesh mesh;
    mesh.grid = grid_;
    mesh.coordinates = {
        Coordinate({0.25, 0.25, 0.25}),
        Coordinate({0.75, 0.25, 0.25}),
        Coordinate({0.75, 0.75, 0.50})
    };
    mesh.groups.resize(1);
    // They have no direction along the grid to be merged along, and the last
    // one has no length at all.
    mesh.groups[0].elements = {
        Element({0, 1}, Element::Type::Line),
        Element({1, 2}, Element::Type::Line),
        Element({0, 0}, Element::Type::Line)
    };
    const auto lines = mesh.groups[0].elements;

    auto merged = core::Compressor::compressLinesInMesh(mesh);

    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(lines, mesh.groups[0].elements);
}

TEST_F(CompressorTest, CompressesLinesNextToLinesInsideASingleCell) {
    Mesh mesh;
    mesh.grid = grid_;

    addLine(mesh, {0, 0, 0}, {0, 0, 1});
    addLine(mesh, {0, 0, 1}, {0, 0, 2});

    mesh.coordinates.push_back(Coordinate({0.25, 0.25, 0.25}));
    mesh.coordinates.push_back(Coordinate({0.75, 0.25, 0.25}));
    const Element lineInsideCell({3, 4}, Element::Type::Line);
    mesh.groups[0].elements.push_back(lineInsideCell);

    auto merged = core::Compressor::compressLinesInMesh(mesh);

    EXPECT_EQ(merged, 1u);
    const auto& elements = mesh.groups[0].elements;
    ASSERT_EQ(elements.size(), 2u);
    EXPECT_NE(std::find(elements.begin(), elements.end(), lineInsideCell), elements.end());
    EXPECT_NE(
        std::find(elements.begin(), elements.end(), Element({0, 2}, Element::Type::Line)),
        elements.end());
}

// ============== Volume Compression Tests ==============

TEST_F(CompressorTest, Compress2x2x2HexahedraIntoOne) {
    Mesh mesh;
    mesh.grid = grid_;

    for (int x = 0; x < 2; ++x) {
        for (int y = 0; y < 2; ++y) {
            for (int z = 0; z < 2; ++z) {
                addHexahedron(mesh, {x, y, z}, {x + 1, y + 1, z + 1});
            }
        }
    }
    const auto numCoordinates = mesh.coordinates.size();

    EXPECT_EQ(countMeshElementsIf(mesh, isHexahedron), 8u);

    auto merged = core::Compressor::compressVolumesInMesh(mesh);

    EXPECT_EQ(merged, 7u);
    ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
    expectHexahedronFillsBox(mesh, mesh.groups[0].elements[0], {0, 0, 0}, {2, 2, 2});
    // Merged boxes reuse the vertices of the boxes they replace.
    EXPECT_EQ(mesh.coordinates.size(), numCoordinates);
}

TEST_F(CompressorTest, CompressColumnsOfTheSameHeightIntoOneBox) {
    Mesh mesh;
    mesh.grid = grid_;

    // Four columns along z, as the volume filler builds them.
    addHexahedron(mesh, {0, 0, 0}, {1, 1, 3});
    addHexahedron(mesh, {1, 0, 0}, {2, 1, 3});
    addHexahedron(mesh, {0, 1, 0}, {1, 2, 3});
    addHexahedron(mesh, {1, 1, 0}, {2, 2, 3});

    auto merged = core::Compressor::compressVolumesInMesh(mesh);

    EXPECT_EQ(merged, 3u);
    ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
    expectHexahedronFillsBox(mesh, mesh.groups[0].elements[0], {0, 0, 0}, {2, 2, 3});
}

TEST_F(CompressorTest, CompressTouchingHexahedraAlongEveryAxis) {
    for (std::size_t axis = 0; axis < 3; ++axis) {
        SCOPED_TRACE("axis " + std::to_string(axis));

        // Two boxes of different lengths along the axis, touching at 2.
        GridIndex firstUpper{1, 1, 1};
        firstUpper[axis] = 2;
        GridIndex secondLower{0, 0, 0};
        secondLower[axis] = 2;
        GridIndex secondUpper{1, 1, 1};
        secondUpper[axis] = 5;

        Mesh mesh;
        mesh.grid = grid_;
        addHexahedron(mesh, {0, 0, 0}, firstUpper);
        addHexahedron(mesh, secondLower, secondUpper);

        auto merged = core::Compressor::compressVolumesInMesh(mesh);

        EXPECT_EQ(merged, 1u);
        ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
        expectHexahedronFillsBox(mesh, mesh.groups[0].elements[0], {0, 0, 0}, secondUpper);
    }
}

TEST_F(CompressorTest, DoesNotCompressHexahedraWithDifferentCrossSections) {
    Mesh mesh;
    mesh.grid = grid_;

    // They share a face, but it is taller on the first one.
    addHexahedron(mesh, {0, 0, 0}, {1, 1, 2});
    addHexahedron(mesh, {1, 0, 0}, {2, 1, 1});

    auto merged = core::Compressor::compressVolumesInMesh(mesh);

    EXPECT_EQ(merged, 0u);
    ASSERT_EQ(mesh.groups[0].elements.size(), 2u);
}

TEST_F(CompressorTest, DoesNotCompressDisconnectedHexahedra) {
    Mesh mesh;
    mesh.grid = grid_;

    addHexahedron(mesh, {0, 0, 0}, {1, 1, 1});
    addHexahedron(mesh, {2, 0, 0}, {3, 1, 1});
    // They only touch along an edge.
    addHexahedron(mesh, {0, 1, 1}, {1, 2, 2});

    auto merged = core::Compressor::compressVolumesInMesh(mesh);

    EXPECT_EQ(merged, 0u);
    ASSERT_EQ(mesh.groups[0].elements.size(), 3u);
}

TEST_F(CompressorTest, CompressLShapeIntoTwoBoxes) {
    Mesh mesh;
    mesh.grid = grid_;

    addHexahedron(mesh, {0, 0, 0}, {1, 1, 1});
    addHexahedron(mesh, {1, 0, 0}, {2, 1, 1});
    addHexahedron(mesh, {0, 1, 0}, {1, 2, 1});

    auto merged = core::Compressor::compressVolumesInMesh(mesh);

    EXPECT_EQ(merged, 1u);
    ASSERT_EQ(mesh.groups[0].elements.size(), 2u);
    expectHexahedronFillsBox(mesh, mesh.groups[0].elements[0], {0, 0, 0}, {2, 1, 1});
    expectHexahedronFillsBox(mesh, mesh.groups[0].elements[1], {0, 1, 0}, {1, 2, 1});
}

TEST_F(CompressorTest, CompressRepeatedHexahedraIntoOne) {
    Mesh mesh;
    mesh.grid = grid_;

    addHexahedron(mesh, {0, 0, 0}, {2, 1, 1});
    addHexahedron(mesh, {0, 0, 0}, {2, 1, 1});

    auto merged = core::Compressor::compressVolumesInMesh(mesh);

    EXPECT_EQ(merged, 1u);
    ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
    expectHexahedronFillsBox(mesh, mesh.groups[0].elements[0], {0, 0, 0}, {2, 1, 1});
}

TEST_F(CompressorTest, CompressOverlappingHexahedraWithTheSameCrossSection) {
    {
        Mesh mesh;
        mesh.grid = grid_;
        addHexahedron(mesh, {0, 0, 0}, {3, 1, 1});
        addHexahedron(mesh, {1, 0, 0}, {2, 1, 1});

        EXPECT_EQ(core::Compressor::compressVolumesInMesh(mesh), 1u);
        ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
        expectHexahedronFillsBox(mesh, mesh.groups[0].elements[0], {0, 0, 0}, {3, 1, 1});
    }
    {
        Mesh mesh;
        mesh.grid = grid_;
        addHexahedron(mesh, {0, 0, 0}, {2, 1, 1});
        addHexahedron(mesh, {1, 0, 0}, {3, 1, 1});

        EXPECT_EQ(core::Compressor::compressVolumesInMesh(mesh), 1u);
        ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
        expectHexahedronFillsBox(mesh, mesh.groups[0].elements[0], {0, 0, 0}, {3, 1, 1});
    }
}

TEST_F(CompressorTest, DoesNotCompressHexahedraOfDifferentGroups) {
    Mesh mesh;
    mesh.grid = grid_;

    addHexahedron(mesh, {0, 0, 0}, {1, 1, 1}, 0);
    addHexahedron(mesh, {1, 0, 0}, {2, 1, 1}, 1);
    addHexahedron(mesh, {0, 0, 0}, {1, 1, 1}, 1);

    auto merged = core::Compressor::compressVolumesInMesh(mesh);

    EXPECT_EQ(merged, 1u);
    ASSERT_EQ(mesh.groups[0].elements.size(), 1u);
    ASSERT_EQ(mesh.groups[1].elements.size(), 1u);
    expectHexahedronFillsBox(mesh, mesh.groups[0].elements[0], {0, 0, 0}, {1, 1, 1});
    expectHexahedronFillsBox(mesh, mesh.groups[1].elements[0], {0, 0, 0}, {2, 1, 1});
}

TEST_F(CompressorTest, LeavesElementsThatAreNotGridBoxesUntouched) {
    Mesh mesh;
    mesh.grid = grid_;

    addHexahedron(mesh, {0, 0, 0}, {1, 1, 1});                     // 0: merged
    addQuad(mesh, {0, 0, 3}, {1, 0, 3}, {1, 1, 3}, {0, 1, 3});     // 1: quad
    addLine(mesh, {0, 0, 4}, {1, 0, 4});                           // 2: line
    addHexahedron(mesh, {1, 0, 0}, {2, 1, 1});                     // 3: merged
    addHexahedron(mesh, {0, 1, 0}, {1, 2, 1});                     // 4: reversed
    addHexahedron(mesh, {0, 2, 0}, {1, 3, 1});                     // 5: off the grid

    auto& elements = mesh.groups[0].elements;
    std::reverse(elements[4].vertices.begin(), elements[4].vertices.end());
    mesh.coordinates.push_back(Coordinate({0.5, 2.0, 0.0}));
    elements[5].vertices[0] = mesh.coordinates.size() - 1;

    const Element quad = elements[1];
    const Element line = elements[2];
    const Element reversed = elements[4];
    const Element offGrid = elements[5];

    auto merged = core::Compressor::compressVolumesInMesh(mesh);

    EXPECT_EQ(merged, 1u);
    ASSERT_EQ(elements.size(), 5u);
    expectHexahedronFillsBox(mesh, elements[0], {0, 0, 0}, {2, 1, 1});
    EXPECT_EQ(quad, elements[1]);
    EXPECT_EQ(line, elements[2]);
    EXPECT_EQ(reversed, elements[3]);
    EXPECT_EQ(offGrid, elements[4]);
}

TEST_F(CompressorTest, IgnoresMeshesWithoutHexahedra) {
    Mesh mesh;
    mesh.grid = grid_;

    addQuad(mesh, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0});
    addLine(mesh, {0, 0, 1}, {1, 0, 1});

    EXPECT_EQ(core::Compressor::compressVolumesInMesh(mesh), 0u);
    EXPECT_EQ(mesh.groups[0].elements.size(), 2u);

    Mesh empty;
    empty.grid = grid_;
    EXPECT_EQ(core::Compressor::compressVolumesInMesh(empty), 0u);
}

TEST_F(CompressorTest, CompressedHexahedraCoverTheSameCellsOnce) {
    Mesh mesh;
    mesh.grid = grid_;

    // A blob in the first group and an irregular pattern in the second.
    for (int x = 0; x < 6; ++x) {
        for (int y = 0; y < 6; ++y) {
            for (int z = 0; z < 6; ++z) {
                const double distance2 =
                    (x - 2.5) * (x - 2.5) + (y - 2.5) * (y - 2.5) + (z - 2.5) * (z - 2.5);
                if (distance2 < 7.5) {
                    addHexahedron(mesh, {x, y, z}, {x + 1, y + 1, z + 1}, 0);
                }
                if ((x * 7 + y * 3 + z * 5) % 3 != 0) {
                    addHexahedron(mesh, {x, y, z}, {x + 1, y + 1, z + 1}, 1);
                }
            }
        }
    }
    const auto coverageBefore = std::array<std::map<GridIndex, int>, 2>{
        cellCoverage(mesh, 0), cellCoverage(mesh, 1)};
    const std::array<std::size_t, 2> hexahedraBefore{
        countGroupHexahedra(mesh, 0), countGroupHexahedra(mesh, 1)};
    const auto numCoordinates = mesh.coordinates.size();

    auto merged = core::Compressor::compressVolumesInMesh(mesh);

    std::size_t hexahedraAfter = 0;
    for (GroupId g = 0; g < 2; ++g) {
        SCOPED_TRACE("group " + std::to_string(g));
        const auto coverageAfter = cellCoverage(mesh, g);
        EXPECT_EQ(coverageBefore[g].size(), coverageAfter.size());
        for (const auto& [cell, count] : coverageAfter) {
            EXPECT_EQ(1, count);
            EXPECT_EQ(1u, coverageBefore[g].count(cell));
        }
        EXPECT_LT(countGroupHexahedra(mesh, g), hexahedraBefore[g]);
        hexahedraAfter += countGroupHexahedra(mesh, g);
    }
    EXPECT_EQ(hexahedraBefore[0] + hexahedraBefore[1] - hexahedraAfter, merged);
    EXPECT_EQ(mesh.coordinates.size(), numCoordinates);
    for (const Group& group : mesh.groups) {
        for (const Element& element : group.elements) {
            for (CoordinateId vertex : element.vertices) {
                EXPECT_LT(vertex, mesh.coordinates.size());
            }
        }
    }

    // Nothing is left to merge.
    EXPECT_EQ(core::Compressor::compressVolumesInMesh(mesh), 0u);
}

}
