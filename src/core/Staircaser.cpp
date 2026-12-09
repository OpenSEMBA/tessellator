#include "Staircaser.h"

#include <unordered_map>

#include "utils/RedundancyCleaner.h"
#include "utils/Parallel.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <iostream>
#include <set>
#include <utility>

namespace meshlib {
namespace core {
using namespace utils;

Staircaser::Staircaser(const Mesh& inputMesh) : GridTools(inputMesh.grid)
{
    inputMesh_ = inputMesh;

    mesh_.grid = inputMesh.grid;

    mesh_.coordinates.reserve(inputMesh.coordinates.size() * 2);

    mesh_.groups.resize(inputMesh.groups.size());
    for (std::size_t groupId = 0; groupId < inputMesh.groups.size(); ++groupId) {
        mesh_.groups[groupId].name = inputMesh.groups[groupId].name;
    }

}

Mesh Staircaser::getMesh()
{
    for (std::size_t g = 0; g < mesh_.groups.size(); ++g) {

        auto& inputGroup = inputMesh_.groups[g];
        auto& meshGroup = mesh_.groups[g];
        meshGroup.elements.reserve(inputGroup.elements.size() * 2);

        // Elements are staircased independently. Each chunk of consecutive
        // elements writes its own coordinates and elements, and the chunks
        // are appended in order, which gives the same result as one loop.
        const auto bounds = utils::parallel::chunkBounds(inputGroup.elements.size());
        const std::size_t numberOfChunks = bounds.size() - 1;
        std::vector<Relatives> chunkRelatives(numberOfChunks);
        std::vector<Group> chunkGroups(numberOfChunks);

        #pragma omp parallel for schedule(dynamic, 1)
        for (std::int64_t c = 0; c < static_cast<std::int64_t>(numberOfChunks); ++c) {
            for (std::size_t e = bounds[c]; e < bounds[c + 1]; ++e) {
                const Element& element = inputGroup.elements[e];
                if (element.isNode()) {
                    this->processNodeAndAddToGroup(element, inputMesh_.coordinates, chunkRelatives[c], chunkGroups[c]);
                }
                else if (element.isLine()) {
                    this->processLineAndAddToGroup(element, inputMesh_.coordinates, chunkRelatives[c], chunkGroups[c]);
                }
                else if (element.isTriangle()) {
                    this->processTriangleAndAddToGroup(element, inputMesh_.coordinates, chunkRelatives[c], chunkGroups[c]);
                }
            }
        }

        for (std::size_t c = 0; c < numberOfChunks; ++c) {
            const CoordinateId offset = mesh_.coordinates.size();
            mesh_.coordinates.insert(mesh_.coordinates.end(),
                chunkRelatives[c].begin(), chunkRelatives[c].end());
            for (Element& element : chunkGroups[c].elements) {
                for (CoordinateId& vertex : element.vertices) {
                    vertex += offset;
                }
                meshGroup.elements.push_back(std::move(element));
            }
        }
    }

    RedundancyCleaner::fuseCoords(mesh_);
    RedundancyCleaner::removeDegenerateElements(mesh_);
    RedundancyCleaner::cleanCoords(mesh_);

    return mesh_;
}

CoordinateMap buildCoordinateMap(const Coordinates& cs) 
{
    CoordinateMap res;
    for (std::size_t c = 0; c < cs.size(); ++c) {
        res[cs[c]] = c;       
    }
    return res;
}

IdSet findCommonNeighborsVertices(const Mesh& mesh, const std::pair<CoordinateId, CoordinateId>& edge)
{
    IdSet commonNeighborsVertices;

    const auto& vertex1 = edge.first;
    const auto& vertex2 = edge.second;

    GridTools gridTools;
    auto cellElemMap = gridTools.buildCellElemMap(mesh.groups[0].elements, mesh.coordinates);
    CoordinateMap coordinateMap = buildCoordinateMap(mesh.coordinates);

    auto cellsCoord1 = gridTools.getTouchingCells(mesh.coordinates[vertex1]);
    auto cellsCoord2 = gridTools.getTouchingCells(mesh.coordinates[vertex2]);

    IdSet neighborsOfVertex1;
    IdSet neighborsOfVertex2;

    for (const auto& c : cellsCoord1) {
        auto it = cellElemMap.find(c);
        if (it == cellElemMap.end()) {
            continue;
        } else {
            for (const auto& e : cellElemMap.at(c)) {
                const auto& elementVertices = e->vertices;
                auto it = std::find(elementVertices.begin(), elementVertices.end(), vertex1);
    
                if (it != elementVertices.end()) {
                    auto pos = std::distance(elementVertices.begin(), it);
                    auto n = elementVertices.size();
    
                    neighborsOfVertex1.insert(elementVertices[(pos + n - 1) % n]); 
                    neighborsOfVertex1.insert(elementVertices[(pos + 1) % n]); 
                }        
            }
        }
    }

    for (const auto& c : cellsCoord2) {
        auto it = cellElemMap.find(c);
        if (it == cellElemMap.end()) {
            continue;
        } else {
            for (const auto& e : cellElemMap.at(c)) {
                const auto& elementVertices = e->vertices;
                auto it = std::find(elementVertices.begin(), elementVertices.end(), vertex2);
    
                if (it != elementVertices.end()) {
                    auto pos = std::distance(elementVertices.begin(), it);
                    auto n = elementVertices.size();
    
                    neighborsOfVertex2.insert(elementVertices[(pos + n - 1) % n]); 
                    neighborsOfVertex2.insert(elementVertices[(pos + 1) % n]); 
                }
            }
        }
    }

    for (const auto& v : neighborsOfVertex1) {
        if (neighborsOfVertex2.count(v)) {
            commonNeighborsVertices.insert(v);
        }
    }

    return commonNeighborsVertices;
}

Elements findTrianglesWithEdge(const Mesh& mesh, const std::pair<CoordinateId, CoordinateId>& edge) {
    Elements foundTriangles;
    const auto& v1 = edge.first;
    const auto& v2 = edge.second;

    for (const auto& element : mesh.groups[0].elements) {
        if (element.vertices.size() == 3) {
            auto it1 = std::find(element.vertices.begin(), element.vertices.end(), v1);
            auto it2 = std::find(element.vertices.begin(), element.vertices.end(), v2);

            if (it1 != element.vertices.end() && it2 != element.vertices.end()) {
                foundTriangles.push_back(element);
            }
        }
    }
    return foundTriangles;
}

Mesh Staircaser::getSelectiveMesh(const std::set<Cell>& cellsToStructure, GapsFillingType type)
{
    fillerType_ = type;

    RelativePairSet boundaryCoordinatePairs;
    std::vector<std::set<ElementId>> toRemove(mesh_.groups.size());
    for (std::size_t g = 0; g < mesh_.groups.size(); ++g) {

        auto& inputGroup = inputMesh_.groups[g];
        auto& meshGroup = mesh_.groups[g];
        meshGroup.elements.reserve(inputGroup.elements.size() * 2);

        auto cellElemMap = buildCellElemMap(inputGroup.elements, inputMesh_.coordinates);
        
        CoordinateMap coordinateMap = buildCoordinateMap(mesh_.coordinates);
        for (const auto& c : cellsToStructure) {
            if (!cellElemMap.count(c)) {
                continue;
            }
            for (const auto e:  cellElemMap.at(c)) {
                if (e->isNode()) {
                    this->processNodeAndAddToGroup(
                        *e, inputMesh_.coordinates, mesh_.coordinates, meshGroup);
                }
                else if (e->isLine()) {
                    this->processLineAndAddToGroup(*e, inputMesh_.coordinates, mesh_.coordinates, meshGroup);
                }
                else if (e->isTriangle()) {
                    this->processTriangleAndAddToGroup(*e, inputMesh_.coordinates, mesh_.coordinates, meshGroup);
                }
                else if (e->isQuad()) {
                    // Cell-sized conformal quads may sit on fractional solver
                    // planes; triangulate so selective staircasing can structure
                    // them. Already grid-aligned quads (all integer coords) are
                    // preserved as structured faces.
                    const bool alreadyStructured = std::all_of(
                        e->vertices.begin(), e->vertices.end(),
                        [&](CoordinateId id) {
                            const Relative& rel = inputMesh_.coordinates[id];
                            for (std::size_t axis = 0; axis < 3; ++axis) {
                                if (!approxDir(rel[axis], std::round(rel[axis]))) {
                                    return false;
                                }
                            }
                            return true;
                        });
                    if (alreadyStructured) {
                        auto [newElement, ignoredBoundaryCoordinates] =
                            obtainNewIndexForElement(*e, {}, coordinateMap);
                        meshGroup.elements.push_back(std::move(newElement));
                    } else {
                        const auto& vertices = e->vertices;
                        const auto firstDiagonal = std::minmax(vertices[0], vertices[2]);
                        const auto secondDiagonal = std::minmax(vertices[1], vertices[3]);
                        Elements triangles;
                        if (firstDiagonal < secondDiagonal) {
                            triangles = {
                                Element({vertices[0], vertices[1], vertices[2]}, Element::Type::Surface),
                                Element({vertices[0], vertices[2], vertices[3]}, Element::Type::Surface)};
                        } else {
                            triangles = {
                                Element({vertices[1], vertices[2], vertices[3]}, Element::Type::Surface),
                                Element({vertices[1], vertices[3], vertices[0]}, Element::Type::Surface)};
                        }
                        for (const Element& triangle : triangles) {
                            this->processTriangleAndAddToGroup(
                                triangle, inputMesh_.coordinates, mesh_.coordinates, meshGroup);
                        }
                    }
                }
                else {
                    auto [newElement, ignoredBoundaryCoordinates] =
                        obtainNewIndexForElement(*e, {}, coordinateMap);
                    meshGroup.elements.push_back(std::move(newElement));
                }
            }
        } 

        meshGroup.elements.reserve(meshGroup.elements.size() + inputGroup.elements.size());
        std::map<Cell, std::vector<const Element*>> cellElemMap_withNewElements;
        coordinateMap = buildCoordinateMap(mesh_.coordinates);

        for (const auto& [cell, elements] : cellElemMap) {
            if (cellsToStructure.count(cell) ) {
                continue;
            }
            for (const auto e : elements) {
                auto [newElement, boundaryCoordinates] = obtainNewIndexForElement(*e, cellsToStructure, coordinateMap);              

                auto allCoordsOnBoundary = isAllCoordinatesOnTheSameCellBoundary(newElement, cellsToStructure);

                if (!allCoordsOnBoundary) {
                    meshGroup.elements.push_back(newElement);
                    cellElemMap_withNewElements[cell].push_back(&meshGroup.elements.back());
    
                    for (size_t i = 0; i < boundaryCoordinates.size(); ++i) {
                        for (size_t j = i + 1; j < boundaryCoordinates.size(); ++j) {
                            boundaryCoordinatePairs.emplace(boundaryCoordinates[i], boundaryCoordinates[j]);
                        }
                    }
                }
            }

            auto itCell = cellElemMap_withNewElements.find(cell);
            if (itCell != cellElemMap_withNewElements.end()) {

                auto elementsConvertedInLines = getElementsConvertedInLines(cell, cellElemMap_withNewElements);
                splitLinesWithNeighborTriangle(g, elementsConvertedInLines, meshGroup, cell, cellElemMap_withNewElements, toRemove);
                
            }
        }
    }
    
    RedundancyCleaner::fuseCoords(mesh_);
    RedundancyCleaner::removeDegenerateElements(mesh_);
    RedundancyCleaner::removeRepeatedElements(mesh_);
    RedundancyCleaner::cleanCoords(mesh_);

    for (auto it = boundaryCoordinatePairs.begin(); it != boundaryCoordinatePairs.end();) {
        const auto& [coord1, coord2] = *it;
        
        bool alignedInXY = (coord1[2] == coord2[2]) && (coord1[0] == coord2[0] || coord1[1] == coord2[1]);
        bool alignedInXZ = (coord1[1] == coord2[1]) && (coord1[0] == coord2[0] || coord1[2] == coord2[2]);
        bool alignedInYZ = (coord1[0] == coord2[0]) && (coord1[1] == coord2[1] || coord1[2] == coord2[2]);


        if (alignedInXY || alignedInXZ || alignedInYZ) {
            it = boundaryCoordinatePairs.erase(it);
        } else {
            ++it;
        }
    }

    fillGaps(boundaryCoordinatePairs);   

    return mesh_;
}

namespace {

CoordinateIds rotatedToSmallest(CoordinateIds vertices)
{
    std::rotate(vertices.begin(), std::min_element(vertices.begin(), vertices.end()), vertices.end());
    return vertices;
}

// The surfaces of a group indexed by vertex, kept up to date as triangles are
// added, so that gap filling does not scan the whole mesh for every edge.
class SurfaceAdjacency {
public:
    explicit SurfaceAdjacency(const Elements& elements)
    {
        for (ElementId e = 0; e < elements.size(); ++e) {
            add(elements, e);
        }
    }

    void add(const Elements& elements, ElementId e)
    {
        for (CoordinateId vertex : elements[e].vertices) {
            auto& ids = elementsByVertex_[vertex];
            if (ids.empty() || ids.back() != e) {
                ids.push_back(e);
            }
        }
        uniqueSurfaces_.insert(rotatedToSmallest(elements[e].vertices));
    }

    bool contains(const CoordinateIds& vertices) const
    {
        return uniqueSurfaces_.count(rotatedToSmallest(vertices)) != 0;
    }

    // The vertices next to the given one in the elements around it.
    IdSet neighbors(const Elements& elements, CoordinateId vertex) const
    {
        IdSet result;
        const auto found = elementsByVertex_.find(vertex);
        if (found == elementsByVertex_.end()) {
            return result;
        }
        for (ElementId e : found->second) {
            const auto& vertices = elements[e].vertices;
            const auto it = std::find(vertices.begin(), vertices.end(), vertex);
            const auto pos = std::distance(vertices.begin(), it);
            const auto n = vertices.size();
            result.insert(vertices[(pos + n - 1) % n]);
            result.insert(vertices[(pos + 1) % n]);
        }
        return result;
    }

    // The triangles with both vertices, in element order.
    std::vector<ElementId> trianglesWithEdge(
        const Elements& elements, CoordinateId first, CoordinateId second) const
    {
        std::vector<ElementId> result;
        const auto found = elementsByVertex_.find(first);
        if (found == elementsByVertex_.end()) {
            return result;
        }
        for (ElementId e : found->second) {
            const auto& vertices = elements[e].vertices;
            if (vertices.size() == 3
                && std::find(vertices.begin(), vertices.end(), second) != vertices.end()) {
                result.push_back(e);
            }
        }
        return result;
    }

private:
    std::unordered_map<CoordinateId, std::vector<ElementId>> elementsByVertex_;
    std::set<CoordinateIds> uniqueSurfaces_;
};

}

void Staircaser::fillGaps(const RelativePairSet boundaryCoordinatePairs) {
    if (fillerType_ == GapsFillingType::Insert) {
        fillGapsByInserting(boundaryCoordinatePairs);
        return;
    }
    std::set<std::vector<ElementId>> uniqueElementsByVertices;
    for (const auto& element : mesh_.groups[0].elements) {
        uniqueElementsByVertices.insert(element.vertices);
    }

    CoordinateMap coordinateMap = buildCoordinateMap(mesh_.coordinates);
    for (const auto& [coord1, coord2] : boundaryCoordinatePairs) {
        auto v1 = coordinateMap.at(coord1);
        auto v2 = coordinateMap.at(coord2);
        std::pair<CoordinateId, CoordinateId> edge = std::make_pair(v1, v2);

        auto commonNeighbors = findCommonNeighborsVertices(mesh_, edge);

        auto triangles = findTrianglesWithEdge(mesh_, edge);
        bool correctOrientation;
        ElementId thirdVertex;

        if (!triangles.empty()) {
            for (const auto& elem : triangles) {
                thirdVertex = -1;

                const auto& verts = elem.vertices; 
                auto it1 = std::find(verts.begin(), verts.end(), v1);
                auto it2 = std::find(verts.begin(), verts.end(), v2);

                int idx1 = std::distance(verts.begin(), it1);
                int idx2 = std::distance(verts.begin(), it2);

                int nextIdx1 = (idx1 + 1) % 3;
                int prevIdx1 = (idx1 + 2) % 3;

                if (idx2 == nextIdx1) {
                    thirdVertex = verts[(idx2 + 1) % 3];
                    correctOrientation = true;
                } else if (idx2 == prevIdx1) {
                    thirdVertex = verts[(idx1 + 1) % 3];
                    correctOrientation = false;
                }
            }
        }

        if (fillerType_ == GapsFillingType::Insert) {
            for (const auto& neighborVertex : commonNeighbors) {
                Element triangle;
                triangle.type = Element::Type::Surface;
                triangle.vertices = { v1, v2, neighborVertex };

                if (!correctOrientation) {
                    std::swap(triangle.vertices[1], triangle.vertices[2]);
                }

                auto minIt = std::min_element(triangle.vertices.begin(), triangle.vertices.end());
                std::rotate(triangle.vertices.begin(), minIt, triangle.vertices.end());

                bool elementAlreadyExists = false;

                for (const auto& existing : uniqueElementsByVertices) {
                    auto existingVerts = existing;
                    auto minItExisting = std::min_element(existingVerts.begin(), existingVerts.end());
                    std::rotate(existingVerts.begin(), minItExisting, existingVerts.end());

                    if (existingVerts == triangle.vertices) {
                        elementAlreadyExists = true;
                        break;
                    }
                }

                if (!elementAlreadyExists) {
                    std::swap(triangle.vertices[1], triangle.vertices[2]);
                    mesh_.groups[0].elements.push_back(triangle);
                    uniqueElementsByVertices.insert(triangle.vertices);
                }
            }
        } else if (fillerType_ == GapsFillingType::Split) {
            for (const auto& neighborVertex : commonNeighbors) {
                if (neighborVertex != thirdVertex) {
                    Element triangleToRemove;
                    triangleToRemove.type = Element::Type::Surface;
                    triangleToRemove.vertices = { v1, v2, thirdVertex };

                    Element triangle1;
                    triangle1.type = Element::Type::Surface;
                    triangle1.vertices = { v1, neighborVertex, thirdVertex };

                    Element triangle2;
                    triangle2.type = Element::Type::Surface;
                    triangle2.vertices = { neighborVertex, v2, thirdVertex };

                    if (!correctOrientation) {
                        std::swap(triangleToRemove.vertices[1], triangleToRemove.vertices[2]);
                        std::swap(triangle1.vertices[1], triangle1.vertices[2]);
                        std::swap(triangle2.vertices[1], triangle2.vertices[2]);
                    }

                    auto minIt = std::min_element(triangleToRemove.vertices.begin(), triangleToRemove.vertices.end());
                    std::rotate(triangleToRemove.vertices.begin(), minIt, triangleToRemove.vertices.end());

                    auto minIt1 = std::min_element(triangle1.vertices.begin(), triangle1.vertices.end());
                    std::rotate(triangle1.vertices.begin(), minIt1, triangle1.vertices.end());

                    auto minIt2 = std::min_element(triangle2.vertices.begin(), triangle2.vertices.end());
                    std::rotate(triangle2.vertices.begin(), minIt2, triangle2.vertices.end());

                    mesh_.groups[0].elements.push_back(triangle1);
                    mesh_.groups[0].elements.push_back(triangle2);

                    std::vector<IdSet> toRemove(mesh_.groups.size());
                    for (GroupId g = 0; g < mesh_.groups.size(); ++g) {
                        const auto& elements = mesh_.groups[g].elements;
                        for (std::size_t i = 0; i < elements.size(); ++i) {
                            if (elements[i].type != Element::Type::Surface) {
                                continue;
                            }

                            auto verts = elements[i].vertices;
                            auto minIt = std::min_element(verts.begin(), verts.end());
                            std::rotate(verts.begin(), minIt, verts.end());

                            if (verts == triangleToRemove.vertices) {
                                toRemove[g].insert(i);
                            }
                        }
                    }

                    RedundancyCleaner::removeElements(mesh_, toRemove);
                }
            }
        } else {
            break;
        }
    }

    RedundancyCleaner::removeDegenerateElements(mesh_);
}

void Staircaser::fillGapsByInserting(const RelativePairSet& boundaryCoordinatePairs) {
    Elements& elements = mesh_.groups[0].elements;
    SurfaceAdjacency adjacency(elements);
    CoordinateMap coordinateMap = buildCoordinateMap(mesh_.coordinates);

    // Edges without a triangle keep the orientation of the previous edge.
    bool correctOrientation = true;
    for (const auto& [coord1, coord2] : boundaryCoordinatePairs) {
        const CoordinateId v1 = coordinateMap.at(coord1);
        const CoordinateId v2 = coordinateMap.at(coord2);

        const IdSet neighbors1 = adjacency.neighbors(elements, v1);
        const IdSet neighbors2 = adjacency.neighbors(elements, v2);
        IdSet commonNeighbors;
        std::set_intersection(
            neighbors1.begin(), neighbors1.end(), neighbors2.begin(), neighbors2.end(),
            std::inserter(commonNeighbors, commonNeighbors.end()));

        for (ElementId e : adjacency.trianglesWithEdge(elements, v1, v2)) {
            const auto& verts = elements[e].vertices;
            const auto idx1 = std::distance(verts.begin(), std::find(verts.begin(), verts.end(), v1));
            const auto idx2 = std::distance(verts.begin(), std::find(verts.begin(), verts.end(), v2));
            if (idx2 == (idx1 + 1) % 3) {
                correctOrientation = true;
            } else if (idx2 == (idx1 + 2) % 3) {
                correctOrientation = false;
            }
        }

        for (const CoordinateId neighborVertex : commonNeighbors) {
            CoordinateIds vertices = { v1, v2, neighborVertex };
            if (!correctOrientation) {
                std::swap(vertices[1], vertices[2]);
            }
            if (adjacency.contains(vertices)) {
                continue;
            }
            vertices = rotatedToSmallest(vertices);
            std::swap(vertices[1], vertices[2]);
            elements.push_back(Element(vertices, Element::Type::Surface));
            adjacency.add(elements, elements.size() - 1);
        }
    }

    RedundancyCleaner::removeDegenerateElements(mesh_);
}

std::pair<Element, Relatives> Staircaser::obtainNewIndexForElement(const Element& e, const std::set<Cell>& cellsToStructure, CoordinateMap& coordinateMap) {
    Element newElement;
    newElement.type = e.type;
    newElement.vertices.reserve(e.vertices.size());

    Relatives boundaryCoordinates;

    for (const auto& vertexIndex : e.vertices) {
        const auto& vertexCoord = inputMesh_.coordinates[vertexIndex];

        bool isOnCellBoundary = false;
        auto touchingCells = GridTools::getTouchingCells(vertexCoord);

        for (const auto& touchingCell : touchingCells) {
            if (cellsToStructure.count(touchingCell)) {
                isOnCellBoundary = true;
                break;
            }
        }

        CoordinateId newIndex;
        if (isOnCellBoundary) {
            auto relCoord = toRelative(calculateStaircasedCell(vertexCoord));
            auto it = coordinateMap.find(relCoord);

            if (it == coordinateMap.end()) {
                mesh_.coordinates.push_back(relCoord);
                newIndex = int(mesh_.coordinates.size() - 1);
                coordinateMap.emplace(relCoord, newIndex);
            } else {
                newIndex = it->second;
            }

            boundaryCoordinates.push_back(relCoord);
        } else {
            auto it = coordinateMap.find(vertexCoord);
            if (it == coordinateMap.end()) {
                mesh_.coordinates.push_back(vertexCoord);
                newIndex = int(mesh_.coordinates.size() - 1);
                coordinateMap.emplace(vertexCoord, newIndex);
            } else {
                newIndex = it->second;
            }
        }

        newElement.vertices.push_back(newIndex);
    }

    return {newElement, boundaryCoordinates};
}

bool Staircaser::isAllCoordinatesOnTheSameCellBoundary(const Element& newElement, const std::set<Cell>& cellsToStructure) {
    std::set<Cell> commonStructuredCells;
    bool firstVertex = true;

    for (const auto& vertex : newElement.vertices) {
        const auto& vertexCoord = mesh_.coordinates[vertex];
        auto touchingCells = GridTools::getTouchingCells(vertexCoord);

        std::set<Cell> structuredTouchingCells;
        for (const auto& c : touchingCells) {
            if (cellsToStructure.count(c)) {
                structuredTouchingCells.insert(c);
            }
        }

        if (firstVertex) {
            commonStructuredCells = std::move(structuredTouchingCells);
            firstVertex = false;
        } else {
            std::set<Cell> intersection;
            std::set_intersection(commonStructuredCells.begin(), commonStructuredCells.end(),
                                structuredTouchingCells.begin(), structuredTouchingCells.end(),
                                std::inserter(intersection, intersection.begin()));
            commonStructuredCells = std::move(intersection);
        }

        if (commonStructuredCells.empty()) break;
    }

    return !commonStructuredCells.empty();
}

std::set<Element> Staircaser::getElementsConvertedInLines(const Cell cell, const std::map<Cell, std::vector<const Element*>>& cellElemMap) {
    std::set<Element> elementsConvertedInLines;

    for (const auto& e : cellElemMap.at(cell)) {
        if (!e->vertices.empty()) {
            bool allVerticesAreEqual = std::all_of(
                e->vertices.begin() + 1,
                e->vertices.end(),
                [&](int v) { return v == e->vertices.front(); }
            );

            if (allVerticesAreEqual) {
                continue;
            }
        }

        if (e->isTriangle()) {
            const auto& firstVertexCoords  = mesh_.coordinates[e->vertices[0]];
            const auto& secondVertexCoords = mesh_.coordinates[e->vertices[1]];
            const auto& thirdVertexCoords  = mesh_.coordinates[e->vertices[2]];

            int equalCoords = 0;

            for (int dim = 0; dim < 3; ++dim) {
                if (firstVertexCoords[dim] == secondVertexCoords[dim] &&
                    secondVertexCoords[dim] == thirdVertexCoords[dim]) {
                    ++equalCoords;
                }
            }

            bool areTwoVerticesEqual =
                (firstVertexCoords == secondVertexCoords) ||
                (secondVertexCoords == thirdVertexCoords) ||
                (firstVertexCoords == thirdVertexCoords);

            if (equalCoords == 2 && !areTwoVerticesEqual) {
                elementsConvertedInLines.insert(*e);
            }
        }
    }

    return elementsConvertedInLines;
}

void Staircaser::splitLinesWithNeighborTriangle(const size_t groupIndex, std::set<Element> elementsConvertedInLines, Group& meshGroup, const Cell cell, const std::map<Cell, std::vector<const Element*>>& cellElemMap, std::vector<std::set<ElementId>> toRemove) {
    for (const auto& e: elementsConvertedInLines) {
        bool processed = false;
        for (const auto& otherElementsInCell: cellElemMap.at(cell)) {
            if (e == *otherElementsInCell) {
                continue;
            }

            IdSet sharedVertices;
            int sharedCount = 0;
            for (int i = 0; i < otherElementsInCell->vertices.size(); ++i) {
                int vOther = otherElementsInCell->vertices[i];

                if (std::find(e.vertices.begin(), e.vertices.end(), vOther) != e.vertices.end()) {
                    sharedVertices.insert(vOther);
                    ++sharedCount;
                }

            }

            bool shareExactlyTwo = (sharedCount == 2);

            if(shareExactlyTwo && otherElementsInCell->isTriangle()) {
                
                auto v1 = *sharedVertices.begin();
                auto v2 = *std::next(sharedVertices.begin());

                auto itV1 = std::find(e.vertices.begin(), e.vertices.end(), v1);
                auto itV2 = std::find(e.vertices.begin(), e.vertices.end(), v2);
                const auto v1Index = std::distance(e.vertices.begin(), itV1);
                const auto v2Index = std::distance(e.vertices.begin(), itV2);
                const bool v2FollowsV1 =
                    (v1Index + 1) % e.vertices.size() == v2Index;

                if (!v2FollowsV1) {
                    std::swap(v1, v2);
                }

                CoordinateId v4 = -1;
                for (const auto& v : e.vertices) {
                    if (v != v1 && v != v2) {
                        v4 = v;
                        break;
                    }
                }

                CoordinateId v3 = -1;
                for (const auto& v : otherElementsInCell->vertices) {
                    if (v != v1 && v != v2) {
                        v3 = v;
                        break;
                    }
                }

                Element triangle1;
                triangle1.type = Element::Type::Surface;
                triangle1.vertices = { v3, v2, v4 };

                Element triangle2;
                triangle2.type = Element::Type::Surface;
                triangle2.vertices = { v4, v1, v3 };
                
                auto itOtherElement = std::find(meshGroup.elements.begin(), meshGroup.elements.end(), *otherElementsInCell);
                if (itOtherElement != meshGroup.elements.end()) {
                    ElementId otherElementId = std::distance(meshGroup.elements.begin(), itOtherElement);
                    toRemove[groupIndex].insert(otherElementId);
                }

                auto itElement      = std::find(meshGroup.elements.begin(), meshGroup.elements.end(), e);
                if (itElement != meshGroup.elements.end()) {
                    ElementId elementId = std::distance(meshGroup.elements.begin(), itElement);
                    toRemove[groupIndex].insert(elementId);
                }

                meshGroup.elements.push_back(triangle1);
                meshGroup.elements.push_back(triangle2);

                RedundancyCleaner::removeElements(mesh_, toRemove);
                toRemove[groupIndex].clear();

                processed = true;
                break;
            }
        }
        if(processed) {continue;}
    }
}

void Staircaser::processTriangleAndAddToGroup(
    const Element& triangle,
    const Relatives& originalRelatives,
    Relatives& resultRelatives,
    Group& group) const
{
    Mesh auxiliarMesh;
    auxiliarMesh.groups = { Group() };
    Group& processedEdges = auxiliarMesh.groups[0];
    auxiliarMesh.groups[0].elements.reserve(9);

    for (std::size_t index = 0; index < 3; ++index) {
        const CoordinateId startVertex = triangle.vertices[index];
        const CoordinateId endVertex = triangle.vertices[(index + 1) % 3];
        this->processLineAndAddToGroup(
            startVertex, endVertex, originalRelatives, auxiliarMesh.coordinates, processedEdges);
    }

    RedundancyCleaner::fuseCoords(auxiliarMesh);
    RedundancyCleaner::removeDegenerateElements(auxiliarMesh);
    RedundancyCleaner::cleanCoords(auxiliarMesh);

    std::map<Surfel, IdSet> idSetByCellSurface;
    std::map<Surfel, RelativeIds> relativeIdsByCellSurface;

    calculateRelativeIdSetByCellSurface(auxiliarMesh.coordinates, idSetByCellSurface);

    filterSurfacesFromRelativeIds(
        idSetByCellSurface,
        relativeIdsByCellSurface);

    if(auxiliarMesh.coordinates.size() == 6 && relativeIdsByCellSurface.size() == 0){
        relativeIdsByCellSurface.clear();
        idSetByCellSurface.clear();

        this->addNewRelativeToGroupUsingBarycentre(triangle.vertices, originalRelatives, auxiliarMesh.coordinates, processedEdges);
        
        calculateRelativeIdSetByCellSurface(auxiliarMesh.coordinates, idSetByCellSurface);

        filterSurfacesFromRelativeIds(
            idSetByCellSurface,
            relativeIdsByCellSurface);
        }

    RelativeId newRelativeId = resultRelatives.size();

    resultRelatives.insert(resultRelatives.end(), auxiliarMesh.coordinates.begin(), auxiliarMesh.coordinates.end());

    std::vector<bool> surfacePresenceList = {false, false};
    std::vector<Surfel> cellSurfacePlanes;
    std::vector<RelativeIds*> cellSurfaceIdsList;

    if (relativeIdsByCellSurface.size() >= 2) {
        surfacePresenceList.clear();
        surfacePresenceList.reserve(3);
        cellSurfacePlanes.reserve(3);
        cellSurfaceIdsList.reserve(3);

        for(auto it = relativeIdsByCellSurface.begin(); it != relativeIdsByCellSurface.end(); ++it){
            surfacePresenceList.push_back(true);
            cellSurfacePlanes.push_back(it->first);
            cellSurfaceIdsList.push_back(&it->second);
        }

        for(std::size_t ceiling = cellSurfacePlanes.size() - 1; ceiling > 0; --ceiling){
            for(std::size_t planeIndex = 0; planeIndex < ceiling; ++planeIndex){
                auto& firstCellSurfacePlane = cellSurfacePlanes[planeIndex];
                auto& secondCellSurfacePlane = cellSurfacePlanes[planeIndex+1];
                auto& firstCellSurfaceIds = cellSurfaceIdsList[planeIndex];
                auto& secondCellSurfaceIds = cellSurfaceIdsList[planeIndex + 1];

                for (std::size_t index = 0; index != firstCellSurfaceIds->size(); ++index) {
                    if (firstCellSurfaceIds[index] < secondCellSurfaceIds[index]) {
                        break;
                    }
                    if (secondCellSurfaceIds[index] < firstCellSurfaceIds[index]) {
                        std::swap(firstCellSurfaceIds, secondCellSurfaceIds);
                        std::swap(firstCellSurfacePlane, secondCellSurfacePlane);
                        break;
                    }
                }
            }
        }
    }
    else if (relativeIdsByCellSurface.size() == 1) {
        auto surfaceRelativeIt = relativeIdsByCellSurface.begin();
        cellSurfacePlanes.resize(2);
        cellSurfaceIdsList.resize(2);

        if (surfaceRelativeIt->second[0] == 0) {
            surfacePresenceList[0] = true;
            cellSurfacePlanes[0] = surfaceRelativeIt->first;
            cellSurfaceIdsList[0] = &surfaceRelativeIt->second;
        }
        else {
            surfacePresenceList[1] = true;
            cellSurfacePlanes[1] = surfaceRelativeIt->first;
            cellSurfaceIdsList[1] = &surfaceRelativeIt->second;
        }
    }

    auto newElementsStartingPosition = group.elements.size();

    std::size_t e = 0;

    for(std::size_t surfaceIndex = 0; surfaceIndex < cellSurfacePlanes.size(); ++surfaceIndex){
        if (surfacePresenceList[surfaceIndex]) {
            Element surface({}, Element::Type::Surface);
            surface.vertices.insert(surface.vertices.begin(), cellSurfaceIdsList[surfaceIndex]->begin(), cellSurfaceIdsList[surfaceIndex]->end());
            std::size_t firstCorrectOrientationIndex = 0;
            std::size_t differentAxes = 0;
            Cell firstCell;
            Cell secondCell;
            Cell thirdCell;

            do{
                ++firstCorrectOrientationIndex;
                firstCell = toCell(auxiliarMesh.coordinates[surface.vertices[firstCorrectOrientationIndex - 1]]);
                secondCell = toCell(auxiliarMesh.coordinates[surface.vertices[firstCorrectOrientationIndex]]);

                differentAxes = calculateDifferenceBetweenCells(firstCell, secondCell);

            } while(firstCorrectOrientationIndex < 4 && differentAxes != 1);

            thirdCell = toCell(auxiliarMesh.coordinates[surface.vertices[(firstCorrectOrientationIndex + 1) % 4]]);

            if(calculateDifferenceBetweenCells(secondCell, thirdCell) != 1){
                std::swap(surface.vertices[(firstCorrectOrientationIndex + 1) % 4], surface.vertices[(firstCorrectOrientationIndex + 2) % 4]);
            }

            group.elements.push_back(surface);
        }
    }
    if(relativeIdsByCellSurface.size() < 2){
        for(std::size_t e = 0; e < processedEdges.elements.size(); ++e){
            bool isInSurface = false;
            for (std::size_t surfaceIndex = 0; surfaceIndex < cellSurfacePlanes.size(); ++surfaceIndex){
                isInSurface = isInSurface
                    || surfacePresenceList[surfaceIndex]
                    && isEdgePartOfCellSurface(processedEdges.elements[e], *cellSurfaceIdsList[surfaceIndex]);
            }
            if (!isInSurface){
                group.elements.push_back(processedEdges.elements[e]);
            }
        }
    }

    for (std::size_t e = newElementsStartingPosition; e < group.elements.size(); ++e) {
        auto& element = group.elements[e];
        for (std::size_t v = 0; v < element.vertices.size(); ++v) {
            element.vertices[v] += newRelativeId;
        }
    }
}

void Staircaser::filterSurfacesFromRelativeIds(
    const std::map<Surfel, IdSet>& idSetByCellSurface,
    std::map<Surfel, RelativeIds> & relativeIdsByCellSurface
) const {
    for (const auto& entry : idSetByCellSurface) {
        if (entry.second.size() == 4) {
            relativeIdsByCellSurface[entry.first].assign(
                entry.second.begin(), entry.second.end());
        }
    }
}

void Staircaser::addNewRelativeToGroupUsingBarycentre(const RelativeIds &triangleVertices, const Relatives &originalRelatives, Relatives &staircasedRelatives, Group &group) const
{
    auto & firstTriangleVertex = originalRelatives[triangleVertices[0]];
    auto & secondTriangleVertex = originalRelatives[triangleVertices[1]];
    auto & thirdTriangleVertex = originalRelatives[triangleVertices[2]];

    Relative barycentre = (firstTriangleVertex + secondTriangleVertex + thirdTriangleVertex) / 3.0;

    Relatives missingPoints;
    missingPoints.reserve(2);

    std::set<Cell> cellSet;

    Cell minCell({
        std::numeric_limits<CellDir>::max(),
        std::numeric_limits<CellDir>::max(),
        std::numeric_limits<CellDir>::max()
        });

    for(auto& staircasedRelative: staircasedRelatives){
        auto cell = toCell(staircasedRelative);

        for(Axis axis = X; axis <= Z; ++axis){
            minCell[axis] = std::min(minCell[axis], cell[axis]);
        }

        cellSet.insert(cell);

    }
    Cell cellCandidate;
    for(cellCandidate[X] = minCell[X]; cellCandidate[X] <= minCell[X] + 1 && missingPoints.size() != 2; ++cellCandidate[X]){
        for(cellCandidate[Y] = minCell[Y]; cellCandidate[Y] <= minCell[Y] + 1 && missingPoints.size() != 2; ++cellCandidate[Y]){
            for(cellCandidate[Z] = minCell[Z]; cellCandidate[Z] <= minCell[Z] + 1 && missingPoints.size() != 2; ++cellCandidate[Z]){
                if(cellSet.count(cellCandidate) != 1){
                    missingPoints.push_back(toRelative(cellCandidate));
                }
            }
        }
    }

    auto& firstPoint = missingPoints[0];
    auto& secondPoint = missingPoints[1];

    auto firstDistance = (barycentre - firstPoint).norm();
    auto secondDistance = (barycentre - secondPoint).norm();

    Relative newPoint;

    if(firstDistance <= secondDistance){
        newPoint = firstPoint;
    }
    else{
        newPoint = secondPoint;
    }

    RelativeId newId = staircasedRelatives.size();
    staircasedRelatives.push_back(newPoint);
}

void Staircaser::processLineAndAddToGroup(const Element& line, const Relatives& originalRelatives, Relatives& resultRelatives, Group& group) const {
    processLineAndAddToGroup(
        line.vertices[0], line.vertices[1], originalRelatives, resultRelatives, group);
}

void Staircaser::processLineAndAddToGroup(CoordinateId startVertex, CoordinateId endVertex, const Relatives& originalRelatives, Relatives& resultRelatives, Group& group) const {
    auto startRelative = originalRelatives[startVertex];
    auto endRelative = originalRelatives[endVertex];

    RelativeId startIndex = resultRelatives.size();

    std::vector<Cell> cells = calculateMiddleCellsBetweenTwoRelatives(startRelative, endRelative);

    auto startRelativePosition = this->toRelative(cells.front());
    resultRelatives.push_back(startRelativePosition);

    if (cells.size() == 1) {
        group.elements.push_back(Element({ startIndex }, Element::Type::Node));
        return;
    }

    for (std::size_t v = 1; v < cells.size(); ++v) {
        auto endRelativePosition = this->toRelative(cells[v]);
        RelativeId endIndex = startIndex + 1;
        resultRelatives.push_back(endRelativePosition);

        group.elements.push_back(Element({ startIndex, endIndex }, Element::Type::Line));

        std::swap(startRelativePosition, endRelativePosition);
        ++startIndex;
    }
}

void Staircaser::processNodeAndAddToGroup(const Element& node, const Relatives& originalRelatives, Relatives& resultRelatives, Group& group) const {
    auto relative = originalRelatives[node.vertices[0]];

    auto cell = calculateStaircasedCell(relative);
    auto cellRelativePosition = this->toRelative(cell);
    RelativeId index = resultRelatives.size();

    resultRelatives.push_back(cellRelativePosition);
    group.elements.push_back(Element({ index }, Element::Type::Node));
    return;
}

std:: vector<Cell> Staircaser::calculateMiddleCellsBetweenTwoRelatives(Relative& startExtreme, Relative& endExtreme) const {
    // TODO: Compare with integers as substitute for floating point numbers with three decimals.

    auto startCell = this->calculateStaircasedCell(startExtreme);
    auto endCell = this->calculateStaircasedCell(endExtreme);
    auto startStaircased = this->toRelative(startCell);
    auto endStaircased = this->toRelative(endCell);

    std::vector<Cell> cells;
    cells.reserve(4);
    cells.push_back(startCell);
    

    Relative centerVector = startStaircased + (endStaircased - startStaircased) / 2.0;
    Relative distanceVector = endExtreme - startExtreme;
    Relative scaleVector;

    std::map<double, Relative> sortedIntersections;

    std::vector<Axis> differentAxes = calculateDifferentAxesBetweenCells(startCell, endCell);

    if (differentAxes.size() > 1) {
        for (Axis scaleAxis : differentAxes) {
            scaleVector[scaleAxis] = distanceVector[scaleAxis] / (centerVector[scaleAxis] - startExtreme[scaleAxis]);
            Relative componentPoint;

            for (Axis intersectionAxis = X; intersectionAxis <= Z; ++intersectionAxis) {
                if (intersectionAxis == scaleAxis) {
                    componentPoint[intersectionAxis] = centerVector[scaleAxis];
                }
                else {
                    componentPoint[intersectionAxis] = startExtreme[intersectionAxis] + distanceVector[intersectionAxis] / scaleVector[scaleAxis];
                }
            }

            double componentDistance = (componentPoint - startExtreme).norm();
            sortedIntersections[componentDistance] = componentPoint;
        }
        auto intersectionIt = sortedIntersections.begin();
        auto nextIntersectionIt = sortedIntersections.begin();
        ++nextIntersectionIt;
        while (intersectionIt != sortedIntersections.end()) {
            auto& point = intersectionIt->second;

            std::set<Axis> equalAxes;

            for (Axis currentAxis = X; currentAxis <= Z; ++currentAxis) {
                Axis firstAxis = currentAxis;
                Axis secondAxis = (firstAxis + 1) % 3;

                if (!approxDir(centerVector[firstAxis], startStaircased[firstAxis]) && !approxDir(centerVector[firstAxis], endStaircased[firstAxis])
                    && !approxDir(centerVector[secondAxis], startStaircased[secondAxis]) && !approxDir(centerVector[secondAxis], endStaircased[secondAxis])
                    && approxDir(centerVector[firstAxis], point[firstAxis]) && approxDir(centerVector[secondAxis], point[secondAxis])) {

                    if (endExtreme[firstAxis] < startExtreme[firstAxis]) {
                        firstAxis = 5 - firstAxis;
                    }
                    if (endExtreme[secondAxis] < startExtreme[secondAxis]) {
                        secondAxis = 5 - secondAxis;
                    }

                    equalAxes.insert(firstAxis);
                    equalAxes.insert(secondAxis);
                }
            }

            if (equalAxes.size() != 0) {
                Cell firstMiddleCell = cells.back();
                auto forcedAxisIt = equalAxes.begin();

                auto forcedAxis = *forcedAxisIt;

                if (forcedAxis > Z) {
                    forcedAxis = Z - (forcedAxis - 3);
                }

                firstMiddleCell[forcedAxis] = endCell[forcedAxis];
                ++forcedAxisIt;


                forcedAxis = *forcedAxisIt;

                if (forcedAxis > Z) {
                    forcedAxis = Z - (forcedAxis - 3);
                }

                Cell secondMiddleCell = firstMiddleCell;
                secondMiddleCell[forcedAxis] = endCell[forcedAxis];

                cells.push_back(firstMiddleCell);
                cells.push_back(secondMiddleCell);
            }
            else if (nextIntersectionIt != sortedIntersections.end()) {
                Relative& nextPoint = nextIntersectionIt->second;

                Relative middlePoint = (point + nextPoint) / 2;
                Cell middleCell = calculateStaircasedCell(middlePoint);
                cells.push_back(middleCell);
            }

            ++intersectionIt;
            if (nextIntersectionIt != sortedIntersections.end()) {
                ++nextIntersectionIt;
            }
        }
    }

    if (cells.back() != endCell) {
        cells.push_back(endCell);
    }

    return cells;
}

Cell Staircaser::calculateStaircasedCell(const Relative& relative) const
{
    auto resultCell = this->toCell(relative);

    for (std::size_t axis = 0; axis < 3; ++axis) {
        auto distance = relative[axis] - resultCell[axis];

        if (distance >= 0.5) {
            ++resultCell[axis];
        }
    }

    return resultCell;
}

std::size_t Staircaser::calculateDifferenceBetweenCells(const Cell& firstCell, const Cell& secondCell) const {
    short difference = 0;

    for (std::size_t axis = 0; axis < 3; ++axis) {
        if (firstCell[axis] != secondCell[axis]) {
            ++difference;
        }
    }
    return difference;

}

std::vector<Axis> Staircaser::calculateDifferentAxesBetweenCells(const Cell& firstCell, const Cell& secondCell) const {
    std::vector<Axis> differentAxes;
    differentAxes.reserve(3);

    for (Axis axis = 0; axis < 3; ++axis) {
        if (firstCell[axis] != secondCell[axis]) {
            differentAxes.push_back(axis);
        }
    }
    return differentAxes;
}

std::vector<Axis> Staircaser::calculateEqualAxesBetweenCells(const Cell& firstCell, const Cell& secondCell) const {
    std::vector<Axis> equalAxes;
    equalAxes.reserve(3);

    for (Axis axis = 0; axis < 3; ++axis) {
        if (firstCell[axis] == secondCell[axis]) {
            equalAxes.push_back(axis);
        }
    }
    return equalAxes;
}

void Staircaser::calculateRelativeIdSetByCellSurface(const Relatives& relatives, std::map<Surfel, IdSet>& relativesByCellSurface) const {
    Cell minCell({
        std::numeric_limits<CellDir>::max(),
        std::numeric_limits<CellDir>::max(),
        std::numeric_limits<CellDir>::max()
        });


    for (auto & relative : relatives) {
        for (Axis axis = X; axis < 3; ++axis) {
            minCell[axis] = std::min(minCell[axis], toCellDir(relative[axis]));
        }
    }

    Cell maxCell = minCell;

    for (auto axis = X; axis <= Z; ++axis) {
        ++maxCell[axis];
    }

    for (RelativeId v = 0; v < relatives.size(); ++v) {
        Cell relativeCell = toCell(relatives[v]);
        auto minCellEqualAxes = calculateEqualAxesBetweenCells(minCell, relativeCell);
        auto maxCellEqualAxes = calculateEqualAxesBetweenCells(maxCell, relativeCell);

        for (auto axis : minCellEqualAxes) {
            relativesByCellSurface[{minCell, axis}].insert(v);
        }

        for (auto axis : maxCellEqualAxes) {
            relativesByCellSurface[{maxCell, axis}].insert(v);
        }
    }
}

bool Staircaser::isEdgePartOfCellSurface(const Element& edge, const RelativeIds& surfaceRelativeIds) const {
    if (!edge.isLine()) {
        return false;
    }

    for (auto vertex : edge.vertices) {
        bool found = false;
        for (auto coordId : surfaceRelativeIds) {
            if (vertex == coordId) {
                found = true;
                break;
            }
        }

        if (!found) {
            return false;
        }
    }

    return true;
}
}
}
