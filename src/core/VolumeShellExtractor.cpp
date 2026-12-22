#include "VolumeShellExtractor.h"

#include "utils/Geometry.h"
#include "utils/RedundancyCleaner.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace meshlib::core {

namespace {

using Face = std::array<CoordinateId, 3>;
using Edge = std::array<CoordinateId, 2>;
using Polygon = CoordinateIds;

Face faceKey(const Face& face)
{
    Face key = face;
    std::sort(key.begin(), key.end());
    return key;
}

Face asFace(const Element& element)
{
    return {element.vertices[0], element.vertices[1], element.vertices[2]};
}

Edge edgeKey(CoordinateId first, CoordinateId second)
{
    return first < second ? Edge{first, second} : Edge{second, first};
}

std::array<Face, 2> triangulateQuad(const Polygon& quad)
{
    const Edge firstDiagonal = edgeKey(quad[0], quad[2]);
    const Edge secondDiagonal = edgeKey(quad[1], quad[3]);
    if (firstDiagonal < secondDiagonal) {
        return {Face{quad[0], quad[1], quad[2]},
            Face{quad[0], quad[2], quad[3]}};
    }
    return {Face{quad[1], quad[2], quad[3]},
        Face{quad[1], quad[3], quad[0]}};
}

Elements triangulatePolygon(const Polygon& polygon)
{
    if (polygon.size() == 3) {
        return {Element(polygon, Element::Type::Surface)};
    }
    if (polygon.size() == 4) {
        Elements result;
        for (const Face& face : triangulateQuad(polygon)) {
            result.emplace_back(
                CoordinateIds{face[0], face[1], face[2]},
                Element::Type::Surface);
        }
        return result;
    }
    throw std::logic_error("Only triangle and quad faces can be triangulated.");
}

// Group-independent validation failure. The constructor adds the group id
// and name to the message.
class InvalidGroup : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

[[noreturn]] void fail(const std::string& reason)
{
    throw InvalidGroup(reason);
}

std::string describeGroup(GroupId groupId, const std::string& name)
{
    std::stringstream description;
    description << groupId;
    if (!name.empty()) {
        description << " (" << name << ")";
    }
    return description.str();
}

void validateVertexIds(
    const Element& element,
    const Coordinates& coordinates)
{
    std::set<CoordinateId> unique;
    for (const CoordinateId id : element.vertices) {
        if (id >= coordinates.size()) {
            fail("an element references a coordinate outside the mesh.");
        }
        for (std::size_t axis = 0; axis < 3; ++axis) {
            if (!std::isfinite(coordinates[id][axis])) {
                fail("an element references a non-finite coordinate.");
            }
        }
        unique.insert(id);
    }
    if (unique.size() != element.vertices.size()) {
        fail("an element contains repeated vertices.");
    }
}

Face outwardFace(
    Face face,
    const Coordinate& interior,
    const Coordinates& coordinates)
{
    const Coordinate& first = coordinates[face[0]];
    const Coordinate normal =
        (coordinates[face[1]] - first) ^ (coordinates[face[2]] - first);
    if (normal * (interior - first) > 0.0) {
        std::swap(face[1], face[2]);
    }
    return face;
}

Elements outwardTriangles(
    const Polygon& polygon,
    const Coordinate& interior,
    const Coordinates& coordinates)
{
    Elements result = triangulatePolygon(polygon);
    for (Element& element : result) {
        Face face = outwardFace(asFace(element), interior, coordinates);
        element.vertices = {face[0], face[1], face[2]};
        if (utils::Geometry::isDegenerate(
                utils::Geometry::asTriV(element, coordinates))) {
            fail("it contains a degenerate face.");
        }
    }
    return result;
}

double signedVolume6(
    const Elements& faces,
    const Coordinates& coordinates,
    const Coordinate& origin)
{
    double result = 0.0;
    for (const Element& element : faces) {
        const Face face = asFace(element);
        result += (coordinates[face[0]] - origin)
            * ((coordinates[face[1]] - origin)
                ^ (coordinates[face[2]] - origin));
    }
    return result;
}

Elements extractVolumeBoundary(
    const Group& group,
    const Coordinates& coordinates)
{
    std::set<CoordinateIds> cells;
    std::map<Face, std::vector<Face>> faces;

    for (const Element& element : group.elements) {
        validateVertexIds(element, coordinates);
        CoordinateIds cellKey = element.vertices;
        std::sort(cellKey.begin(), cellKey.end());
        if (!cells.insert(cellKey).second) {
            fail("it contains a duplicate volume element.");
        }

        Coordinate interior;
        for (CoordinateId vertex : element.vertices) {
            interior += coordinates[vertex] / double(element.vertices.size());
        }

        std::vector<Polygon> cellPolygons;
        if (element.isTetrahedron()) {
            for (std::size_t opposite = 0; opposite < element.vertices.size(); ++opposite) {
                Polygon polygon;
                for (std::size_t vertex = 0; vertex < element.vertices.size(); ++vertex) {
                    if (vertex != opposite) {
                        polygon.push_back(element.vertices[vertex]);
                    }
                }
                cellPolygons.push_back(std::move(polygon));
            }
        } else {
            static const std::array<std::array<std::size_t, 4>, 6> hexahedronFaces{{
                {{0, 1, 2, 3}}, {{4, 5, 6, 7}},
                {{0, 4, 5, 1}}, {{1, 5, 6, 2}},
                {{2, 6, 7, 3}}, {{3, 7, 4, 0}}
            }};
            for (const auto& face : hexahedronFaces) {
                Polygon polygon;
                for (std::size_t vertex : face) {
                    polygon.push_back(element.vertices[vertex]);
                }
                cellPolygons.push_back(std::move(polygon));
            }
        }

        Elements cellFaces;
        for (const Polygon& polygon : cellPolygons) {
            Elements triangles = outwardTriangles(
                polygon, interior, coordinates);
            cellFaces.insert(cellFaces.end(), triangles.begin(), triangles.end());
            for (const Element& triangle : triangles) {
                const Face face = asFace(triangle);
                auto& occurrences = faces[faceKey(face)];
                occurrences.push_back(face);
                if (occurrences.size() > 2) {
                    fail("a volume face is shared more than twice.");
                }
            }
        }

        if (std::abs(signedVolume6(cellFaces, coordinates, interior))
            <= utils::Geometry::NORM_TOLERANCE) {
            fail("it contains a degenerate volume element.");
        }
    }

    Elements boundary;
    for (const auto& entry : faces) {
        if (entry.second.size() == 1) {
            const Face& face = entry.second.front();
            boundary.emplace_back(
                CoordinateIds{face[0], face[1], face[2]}, Element::Type::Surface);
        }
    }
    if (boundary.empty()) {
        fail("its volume elements have no external boundary.");
    }
    return boundary;
}

struct SurfaceParts {
    Elements closed;
    Elements open;
};

// Repeatedly removes the faces having an edge that no other remaining face
// uses. What remains is the part of the surface that can enclose volumes;
// the removed faces (fins, flaps, detached sheets) are open surfaces, which
// are returned as triangles because the slicer does not support quads.
SurfaceParts splitOpenFaces(const Elements& elements)
{
    std::map<Edge, std::vector<ElementId>> edgeElements;
    for (ElementId elementId = 0; elementId < elements.size(); ++elementId) {
        const auto& vertices = elements[elementId].vertices;
        for (std::size_t vertex = 0; vertex < vertices.size(); ++vertex) {
            edgeElements[edgeKey(
                vertices[vertex], vertices[(vertex + 1) % vertices.size()])]
                .push_back(elementId);
        }
    }

    std::map<Edge, std::size_t> edgeUses;
    std::queue<ElementId> pending;
    std::vector<bool> removed(elements.size(), false);
    for (const auto& entry : edgeElements) {
        edgeUses[entry.first] = entry.second.size();
        if (entry.second.size() == 1) {
            pending.push(entry.second.front());
        }
    }
    while (!pending.empty()) {
        const ElementId current = pending.front();
        pending.pop();
        if (removed[current]) {
            continue;
        }
        removed[current] = true;
        const auto& vertices = elements[current].vertices;
        for (std::size_t vertex = 0; vertex < vertices.size(); ++vertex) {
            const Edge edge = edgeKey(
                vertices[vertex], vertices[(vertex + 1) % vertices.size()]);
            if (--edgeUses[edge] != 1) {
                continue;
            }
            for (ElementId neighbor : edgeElements[edge]) {
                if (!removed[neighbor]) {
                    pending.push(neighbor);
                }
            }
        }
    }

    SurfaceParts result;
    for (ElementId elementId = 0; elementId < elements.size(); ++elementId) {
        const Element& element = elements[elementId];
        if (!removed[elementId]) {
            result.closed.push_back(element);
            continue;
        }
        const Elements triangles = triangulatePolygon(element.vertices);
        result.open.insert(
            result.open.end(), triangles.begin(), triangles.end());
    }
    return result;
}

Elements extractSurfaceBoundary(
    const Elements& elements,
    const Coordinates& coordinates)
{
    Elements boundary;
    std::set<Face> faces;
    for (const Element& element : elements) {
        Elements triangles = triangulatePolygon(element.vertices);
        for (const Element& triangle : triangles) {
            const Face face = asFace(triangle);
            if (!faces.insert(faceKey(face)).second) {
                fail("it contains a duplicate surface face.");
            }
            if (utils::Geometry::isDegenerate(
                    utils::Geometry::asTriV(triangle, coordinates))) {
                fail("it contains a degenerate surface face.");
            }
            boundary.push_back(triangle);
        }
    }
    return boundary;
}

int edgeDirection(const Element& face, const Edge& edge)
{
    for (std::size_t vertex = 0; vertex < face.vertices.size(); ++vertex) {
        const CoordinateId first = face.vertices[vertex];
        const CoordinateId second = face.vertices[(vertex + 1) % face.vertices.size()];
        if (first == edge[0] && second == edge[1]) {
            return 1;
        }
        if (first == edge[1] && second == edge[0]) {
            return -1;
        }
    }
    throw std::logic_error("A face does not contain its indexed edge.");
}

using EdgeFaces = std::map<Edge, std::vector<ElementId>>;

EdgeFaces buildEdgeFaces(const Elements& faces)
{
    EdgeFaces edgeFaces;
    for (ElementId faceId = 0; faceId < faces.size(); ++faceId) {
        const auto& vertices = faces[faceId].vertices;
        for (std::size_t vertex = 0; vertex < vertices.size(); ++vertex) {
            edgeFaces[edgeKey(vertices[vertex], vertices[(vertex + 1) % vertices.size()])]
                .push_back(faceId);
        }
    }
    for (const auto& entry : edgeFaces) {
        if (entry.second.size() == 1) {
            fail("its surface is open.");
        }
        if (entry.second.size() != 2) {
            fail("its surface contains a non-manifold edge.");
        }
    }
    return edgeFaces;
}

void validateVertexFans(
    const Elements& faces,
    const EdgeFaces& edgeFaces)
{
    std::map<CoordinateId, std::set<ElementId>> vertexFaces;
    std::map<CoordinateId, std::map<ElementId, std::set<ElementId>>> adjacency;
    for (ElementId faceId = 0; faceId < faces.size(); ++faceId) {
        for (CoordinateId vertex : faces[faceId].vertices) {
            vertexFaces[vertex].insert(faceId);
        }
    }
    for (const auto& entry : edgeFaces) {
        const ElementId first = entry.second[0];
        const ElementId second = entry.second[1];
        for (CoordinateId vertex : entry.first) {
            adjacency[vertex][first].insert(second);
            adjacency[vertex][second].insert(first);
        }
    }

    for (const auto& entry : vertexFaces) {
        const CoordinateId vertex = entry.first;
        const auto& incident = entry.second;
        std::set<ElementId> visited;
        std::queue<ElementId> pending;
        pending.push(*incident.begin());
        visited.insert(*incident.begin());
        while (!pending.empty()) {
            const ElementId current = pending.front();
            pending.pop();
            for (ElementId next : adjacency[vertex][current]) {
                if (visited.insert(next).second) {
                    pending.push(next);
                }
            }
        }
        if (visited.size() != incident.size()) {
            fail("its surface contains a non-manifold vertex.");
        }
    }
}

std::vector<std::vector<ElementId>> orientComponents(
    Elements& faces,
    const EdgeFaces& edgeFaces)
{
    struct Neighbor {
        ElementId face;
        bool requiresFlip;
    };
    std::vector<std::vector<Neighbor>> adjacency(faces.size());
    for (const auto& entry : edgeFaces) {
        const ElementId first = entry.second[0];
        const ElementId second = entry.second[1];
        const bool requiresFlip =
            edgeDirection(faces[first], entry.first)
            == edgeDirection(faces[second], entry.first);
        adjacency[first].push_back({second, requiresFlip});
        adjacency[second].push_back({first, requiresFlip});
    }

    std::vector<int> flipped(faces.size(), -1);
    std::vector<std::vector<ElementId>> components;
    for (ElementId seed = 0; seed < faces.size(); ++seed) {
        if (flipped[seed] != -1) {
            continue;
        }
        components.emplace_back();
        std::queue<ElementId> pending;
        pending.push(seed);
        flipped[seed] = 0;
        while (!pending.empty()) {
            const ElementId current = pending.front();
            pending.pop();
            components.back().push_back(current);
            for (const Neighbor& neighbor : adjacency[current]) {
                const int required = flipped[current] ^ neighbor.requiresFlip;
                if (flipped[neighbor.face] == -1) {
                    flipped[neighbor.face] = required;
                    pending.push(neighbor.face);
                } else if (flipped[neighbor.face] != required) {
                    fail("its surface is not orientable.");
                }
            }
        }
    }
    for (ElementId faceId = 0; faceId < faces.size(); ++faceId) {
        if (flipped[faceId] == 1) {
            std::swap(faces[faceId].vertices[1], faces[faceId].vertices[2]);
        }
    }
    return components;
}

void orientOutward(
    Elements& faces,
    const Coordinates& coordinates,
    const std::vector<std::vector<ElementId>>& components)
{
    for (const auto& component : components) {
        const Coordinate origin = coordinates[faces[component.front()].vertices[0]];
        double volume6 = 0.0;
        for (ElementId faceId : component) {
            const Face face = asFace(faces[faceId]);
            volume6 += (coordinates[face[0]] - origin)
                * ((coordinates[face[1]] - origin) ^ (coordinates[face[2]] - origin));
        }
        if (std::abs(volume6) <= utils::Geometry::NORM_TOLERANCE) {
            fail("a closed component encloses zero volume.");
        }
        if (volume6 < 0.0) {
            for (ElementId faceId : component) {
                std::swap(faces[faceId].vertices[1], faces[faceId].vertices[2]);
            }
        }
    }
}

struct GroupShell {
    Elements shell;
    Elements openSurfaces;
};

GroupShell extractGroupShell(
    const Group& group,
    const Coordinates& coordinates)
{
    if (group.elements.empty()) {
        return {};
    }

    const bool hasSurfaces = std::any_of(
        group.elements.begin(), group.elements.end(),
        [](const Element& element) {
            return element.isTriangle() || element.isQuad();
        });
    const bool hasVolumes = std::any_of(
        group.elements.begin(), group.elements.end(),
        [](const Element& element) {
            return element.isTetrahedron() || element.isHexahedron();
        });
    if (hasSurfaces && hasVolumes) {
        fail("surface faces and volume elements cannot be mixed.");
    }
    if (!hasSurfaces && !hasVolumes) {
        fail(
            "only triangles, quads, tetrahedrons, or hexahedrons are supported.");
    }
    if (!std::all_of(
            group.elements.begin(), group.elements.end(),
            [hasSurfaces](const Element& element) {
                return hasSurfaces
                    ? element.isTriangle() || element.isQuad()
                    : element.isTetrahedron() || element.isHexahedron();
            })) {
        fail(
            "only triangles, quads, tetrahedrons, or hexahedrons are supported.");
    }

    GroupShell result;
    Elements faces;
    if (hasSurfaces) {
        for (const Element& element : group.elements) {
            validateVertexIds(element, coordinates);
        }
        SurfaceParts parts = splitOpenFaces(group.elements);
        if (parts.closed.empty()) {
            fail("its surface is open.");
        }
        result.openSurfaces = std::move(parts.open);
        faces = extractSurfaceBoundary(parts.closed, coordinates);
    } else {
        faces = extractVolumeBoundary(group, coordinates);
    }
    const EdgeFaces edgeFaces = buildEdgeFaces(faces);
    validateVertexFans(faces, edgeFaces);
    const auto components = orientComponents(faces, edgeFaces);
    orientOutward(faces, coordinates, components);
    std::sort(faces.begin(), faces.end(), [](const Element& first, const Element& second) {
        return faceKey(asFace(first)) < faceKey(asFace(second));
    });
    result.shell = std::move(faces);
    return result;
}

}

VolumeShellExtractor::VolumeShellExtractor(const Mesh& volumeMesh) :
    mesh_(volumeMesh),
    openSurfaceMesh_(volumeMesh)
{
    for (GroupId groupId = 0; groupId < mesh_.groups.size(); ++groupId) {
        const Group& group = volumeMesh.groups[groupId];
        GroupShell groupShell;
        try {
            groupShell = extractGroupShell(group, volumeMesh.coordinates);
        } catch (const InvalidGroup& error) {
            throw std::runtime_error(
                "Invalid volume group " + describeGroup(groupId, group.name)
                + ": " + error.what());
        }
        mesh_.groups[groupId].elements = std::move(groupShell.shell);
        openSurfaceMesh_.groups[groupId].elements =
            std::move(groupShell.openSurfaces);
    }
    utils::RedundancyCleaner::cleanCoords(mesh_);
    utils::RedundancyCleaner::cleanCoords(openSurfaceMesh_);
}

Mesh VolumeShellExtractor::getMesh() const
{
    return mesh_;
}

Mesh VolumeShellExtractor::getOpenSurfaceMesh() const
{
    return openSurfaceMesh_;
}

}
