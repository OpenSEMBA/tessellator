#pragma once

#include "types/Mesh.h"
#include "utils/Types.h"
#include "ConformalMesherOptions.h"
#include "MesherBase.h"

namespace meshlib::meshers {

class ConformalMesher : public MesherBase {
public:
    ConformalMesher(const Mesh& in, ConformalMesherOptions opts = ConformalMesherOptions()) : 
        inputMesh_{ in }, 
        opts_{opts},
        MesherBase(in)
    {};
    virtual ~ConformalMesher() = default;
    
    Mesh mesh() const;

    const ConformalMesherOptions & getOptions() const override { return opts_; }
    
    static std::set<Cell> findNonConformalCells(const Mesh& mesh);
    static std::set<Cell> cellsWithMoreThanAVertexInsideEdge(const Mesh& mesh);
    static std::set<Cell> cellsWithMoreThanAPathPerFace(const Mesh& mesh);
    static std::set<Cell> cellsContainingNodeOrLineElements(const Mesh& mesh);
    static std::set<Cell> cellsWithInvalidSurfaceOrientations(const Mesh& mesh);
    // Cells next to a cell face that surfaces lying in it cover only partially.
    static std::set<Cell> cellsWithPartiallyFilledFaces(const Mesh& mesh);
    static std::set<Cell> cellsSharedByGroups(
        const Mesh& mesh, const std::set<GroupId>& ignoredGroups = {});
    static std::set<Cell> cellsWithInteriorDisconnectedPatches(const Mesh& mesh);
    static std::set<Cell> cellsWithAVertexInAnEdgeForbiddenRegion(const Mesh& mesh);
    // Removes triangles between grid vertices that cover a grid face already
    // covered by a structured quad and, if mergeIntoQuads, replaces triangles
    // covering a whole grid face by a quad. Volume groups are left untouched.
    static void consolidateGridFaceTriangles(
        Mesh& mesh, const std::set<GroupId>& volumeGroups = {},
        bool mergeIntoQuads = true);
private:
    Mesh inputMesh_;
    ConformalMesherOptions opts_;

    void process(Mesh& mesh) const {};
    std::set<Cell> findCellsToStructure(const Mesh& mesh) const;
};

}
