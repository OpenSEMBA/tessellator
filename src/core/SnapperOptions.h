#pragma once

#include "types/Mesh.h"

#include <set>

namespace meshlib::core {

struct SnapperOptions {
	double forbiddenLength{ 0.0 };
	std::size_t edgePoints{ 0 };
	std::set<GroupId> volumeGroups{};
};


}
