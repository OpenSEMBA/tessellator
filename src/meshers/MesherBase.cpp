#include "MesherBase.h"

#include <iostream>

#include "utils/MeshTools.h"
#include "utils/GridTools.h"

namespace meshlib {
namespace meshers {


using namespace utils;
using namespace meshTools;


void MesherBase::log(const std::string& msg, std::size_t level) const
{
    if(getOptions().allow_log) {
        std::cout << "[Tessellator] ";
        for(std::size_t i=0; i < level; i++) {
          std::cout << "-- ";
        }

        std::cout << msg << std::endl;
    }
}

void MesherBase::logNumberOfQuads(std::size_t nQuads) const
{
    std::stringstream msg;
    msg << "Mesh contains " << nQuads << " quads.";
    log(msg.str(), 2);
}

void MesherBase::logNumberOfTriangles(std::size_t nTris) const
{
    std::stringstream msg;
    msg << "Mesh contains " << nTris << " triangles.";
    log(msg.str(), 2);
}

void MesherBase::logNumberOfLines(std::size_t nLines) const
{
    std::stringstream msg;
    msg << "Mesh contains " << nLines << " lines.";
    log(msg.str(), 2);
}


void MesherBase::logNumberOfNodes(std::size_t nNodes) const
{
    std::stringstream msg;
    msg << "Mesh contains " << nNodes << " nodes.";
    log(msg.str(), 2);
}

void MesherBase::logNumberOfHexahedra(std::size_t nHexahedra) const
{
    std::stringstream msg;
    msg << "Mesh contains " << nHexahedra << " hexahedra.";
    log(msg.str(), 2);
}

void MesherBase::logGridSize(const Grid& g) const
{
    std::stringstream msg;
    msg << "Grid size is "
        << g[0].size() - 1 << "x" << g[1].size() - 1 << "x" << g[2].size() - 1;
    log(msg.str(), 2);
}

void MesherBase::logOpenSurfacesInVolumeGroups(const Mesh& openSurfaces) const
{
    for (GroupId groupId = 0; groupId < openSurfaces.groups.size(); ++groupId) {
        const Group& group = openSurfaces.groups[groupId];
        if (group.elements.empty()) {
            continue;
        }
        std::stringstream msg;
        msg << "Volume group " << groupId;
        if (!group.name.empty()) {
            msg << " (" << group.name << ")";
        }
        msg << " has " << group.elements.size()
            << " open triangles, meshed as surfaces.";
        log(msg.str(), 1);
    }
}

MesherBase::MesherBase(const Mesh& inputMesh) : originalGrid_{inputMesh.grid}
{
    log("Input mesh information.", 1);
    logGridSize(inputMesh.grid);
    logNumberOfTriangles(countMeshElementsIf(inputMesh, isTriangle));

    log("Building enlarged grid.", 1);
    enlargedGrid_ = getEnlargedGridIncludingAllElements(inputMesh);
    logGridSize(inputMesh.grid);
}

Grid MesherBase::buildNonSlicingGrid(const Grid& primal, const Grid& enlarged)
{
    assert(primal.size() >= 2);
    assert(enlarged.size() >= 2);

    const auto dualGrid{ GridTools{primal}.getExtendedDualGrid() };
    Grid resultGrid;
    for (const auto& x : { X,Y,Z }) {
        std::set<CoordinateDir> gP;
        gP.insert(primal[x].front());
        gP.insert(primal[x].back());
        gP.insert(dualGrid[x].front());
        gP.insert(dualGrid[x].back());
        gP.insert(enlarged[x].front());
        gP.insert(enlarged[x].back());
        resultGrid[x].insert(resultGrid[x].end(), gP.begin(), gP.end());
    }
    return resultGrid;
}

Grid MesherBase::buildSlicingGrid(const Grid& primal, const Grid& enlarged)
{
    const auto nonSlicing{ buildNonSlicingGrid(primal, enlarged) };
    Grid r;
    for (const auto& x : { X,Y,Z }) {
        std::set<CoordinateDir> gP(nonSlicing[x].begin(), nonSlicing[x].end());
        gP.insert(primal[x].begin(), primal[x].end());
        r[x].insert(r[x].end(), gP.begin(), gP.end());
    }
    return r;
}

Mesh MesherBase::buildVolumeMesh(const Mesh& inputMesh, const std::set<GroupId>& volumeGroups)
{
    Mesh volumeMesh{ inputMesh.grid, inputMesh.coordinates };
    volumeMesh.groups.resize(inputMesh.groups.size());
    for (const auto& gId : volumeGroups) {
        volumeMesh.groups[gId].name = inputMesh.groups[gId].name;
        mergeGroup(volumeMesh.groups[gId], inputMesh.groups[gId]);
    }
    return volumeMesh;
}

Mesh MesherBase::buildSurfaceMesh(const Mesh& inputMesh, const std::set<GroupId>& volumeGroups)
{
    auto resultMesh = buildMeshFilteringElements(inputMesh, isNotTetrahedron);
    for (const auto& gId : volumeGroups) {
        resultMesh.groups[gId].elements.clear();
    }
    return resultMesh;
}

}
}
