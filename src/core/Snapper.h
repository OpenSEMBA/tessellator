#pragma once

#include "types/Mesh.h"
#include "utils/GridTools.h"
#include "SnapperOptions.h"

namespace meshlib {
namespace core {

class Snapper {
public:
	enum class SurfaceInversionPolicy {
		Reject,
		AllowDuringCollapse,
	};
	
	Snapper(
		const Mesh& mesh,
		const SnapperOptions& opts = SnapperOptions(),
		SurfaceInversionPolicy surfaceInversionPolicy =
			SurfaceInversionPolicy::Reject);
	Mesh getMesh() const { return mesh_; };
	const std::set<Cell>& getCellsToStaircase() const { return cellsToStaircase_; }
	
private:
	typedef size_t Component;
	struct Replacement 
	{
		Component position;
		CoordinateId id;
	};

	// End segments excluded by forbiddenLength that a volume coordinate may
	// use. Start and End are the segments next to the corners at relative 0
	// and 1 along the cell edge.
	enum class EndSegments {
		None,
		Start,
		End,
		Both,
	};

	struct SolverPoints
	{
		Coordinates points;
		std::map<Coordinate, std::set<LinV>> coordsToEdge;
	};

	Mesh mesh_;
	SnapperOptions opts_;
	SurfaceInversionPolicy surfaceInversionPolicy_;
	std::set<Cell> cellsToStaircase_;

	std::pair<Coordinate, Coordinate> findClosestSolverPoint(
		const Relative& rel,
		const Coordinates& solverPoints,
		const utils::GridTools& gT,
		const Coordinates* preferredCoordinates = nullptr) const;

	SolverPoints buildListOfValidSolverPoints(
		EndSegments endSegments = EndSegments::None) const;
	std::vector<bool> findVolumeOnlyCoordinates() const;
	std::vector<EndSegments> findVolumeEndSegments(
		const std::vector<bool>& volumeOnly) const;


	void snap();
	void rollbackUnsafeSurfaceSnaps(const Coordinates& originalCoordinates);
};

}
}
