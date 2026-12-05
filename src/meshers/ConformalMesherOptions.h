#pragma once

#include "types/Mesh.h"
#include "MesherBaseOptions.h"
#include "core/SnapperOptions.h"

namespace meshlib::meshers {

class ConformalMesherOptions : public MesherBaseOptions {
public:
    core::SnapperOptions snapperOptions;
    bool compress = true;
    bool mergeAxisAlignedTriangles = true;
    // Structures the cells next to cell faces that are only partially
    // covered by surfaces lying in the face, which conformal SGBC cannot
    // handle.
    bool avoidPartiallyFilledFaces = false;
};

}
