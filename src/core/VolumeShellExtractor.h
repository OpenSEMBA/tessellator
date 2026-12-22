#pragma once

#include "types/Mesh.h"

namespace meshlib::core {

class VolumeShellExtractor {
public:
    explicit VolumeShellExtractor(const Mesh& volumeMesh);

    // Closed, outward oriented triangle shell of every group.
    Mesh getMesh() const;

    // Triangulated faces of surface groups that do not take part in any
    // closed shell, such as fins attached to a solid or detached sheets.
    // They keep the group layout of the input and must be meshed as surfaces.
    Mesh getOpenSurfaceMesh() const;

private:
    Mesh mesh_;
    Mesh openSurfaceMesh_;
};

}
