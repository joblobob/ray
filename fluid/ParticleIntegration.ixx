module;

#include <algorithm>
#include <vector>
#include "ParallelForEach.h"

export module ParticleIntegration;

import BaseStructures;
import Constants;

// Positions are stored in pixels. Assume the scene height represents 4 m,
// then convert physical gravity (m/s^2) to pixel acceleration (px/s^2).
// This is semi-implicit (symplectic) Euler: update velocity, then position.
constexpr float gravity = -9.81f * constants::maxheight / constants::worldHeightMeters;

bool isSubmerged(const ParticleStore& particleMap, const std::vector<Cell>& gridCells, const std::size_t id)
{
	const float x = std::clamp(particleMap.posX[id], constants::cellHeight, (constants::fNumX - 1) * constants::cellHeight);
	const float y = std::clamp(particleMap.posY[id], constants::cellHeight, (constants::fNumY - 1) * constants::cellHeight);
	const int x0 = std::min(static_cast<int>((x - constants::halfCellHeight) * constants::fInvSpacing), constants::fNumX - 2);
	const int y0 = std::min(static_cast<int>((y - constants::halfCellHeight) * constants::fInvSpacing), constants::fNumY - 2);
	const float tx = ((x - constants::halfCellHeight) - x0 * constants::cellHeight) * constants::fInvSpacing;
	const float ty = ((y - constants::halfCellHeight) - y0 * constants::cellHeight) * constants::fInvSpacing;
	const float sx = 1.0f - tx;
	const float sy = 1.0f - ty;
	const int x1 = std::min(x0 + 1, constants::fNumX - 2);
	const int y1 = std::min(y0 + 1, constants::fNumY - 2);

	const float waterDensity = sx * sy * gridCells[x0 * constants::fNumY + y0].particleWaterDensity
		+ tx * sy * gridCells[x1 * constants::fNumY + y0].particleWaterDensity
		+ tx * ty * gridCells[x1 * constants::fNumY + y1].particleWaterDensity
		+ sx * ty * gridCells[x0 * constants::fNumY + y1].particleWaterDensity;
	return waterDensity > 0.05f;
}

constexpr float dragRate = 12.0f;

constexpr float buoyantGravity(const int particleId)
{
	const float densityRatio = std::max(constants::particleDensityRatioForId(particleId), 0.5f);
	return gravity * (1.0f - 1.0f / densityRatio);
}

float sampleVerticalGridVelocity(const std::vector<Cell>& gridCells, const float particleX, const float particleY)
{
	const float x = std::clamp(particleX, constants::cellHeight, (constants::fNumX - 1) * constants::cellHeight);
	const float y = std::clamp(particleY, constants::cellHeight, (constants::fNumY - 1) * constants::cellHeight);
	const int x0 = std::min(static_cast<int>((x - constants::halfCellHeight) * constants::fInvSpacing), constants::fNumX - 2);
	const int y0 = std::min(static_cast<int>(y * constants::fInvSpacing), constants::fNumY - 2);
	const float tx = ((x - constants::halfCellHeight) - x0 * constants::cellHeight) * constants::fInvSpacing;
	const float ty = (y - y0 * constants::cellHeight) * constants::fInvSpacing;
	const int x1 = std::min(x0 + 1, constants::fNumX - 2);
	const int y1 = std::min(y0 + 1, constants::fNumY - 2);
	const float sx = 1.0f - tx;
	const float sy = 1.0f - ty;

	return sx * sy * gridCells[x0 * constants::fNumY + y0].v
		+ tx * sy * gridCells[x1 * constants::fNumY + y0].v
		+ tx * ty * gridCells[x1 * constants::fNumY + y1].v
		+ sx * ty * gridCells[x0 * constants::fNumY + y1].v;
}

export void integrateParticles(ParticleStore& particleMap, const float dt)
{
	auto integration = [&](const std::size_t id) {
		particleMap.velY[id] += gravity * dt;
		particleMap.posX[id] += particleMap.velX[id] * dt;
		particleMap.posY[id] += particleMap.velY[id] * dt;
	};
	fluidParallelForEachIndex(particleMap.size(), integration);
}

export void applyBuoyancyAndDrag(ParticleStore& particleMap, const std::vector<Cell>& gridCells, const float dt)
{
	const float dragRetention = std::exp(-dragRate * dt);
	const auto applyForces = [&](const std::size_t id) {
		if (constants::particleMaterialForId(static_cast<int>(id)) == constants::ParticleMaterial::Water
			|| !isSubmerged(particleMap, gridCells, id))
			return;

		const float waterVelocity = sampleVerticalGridVelocity(gridCells, particleMap.posX[id], particleMap.posY[id]);
		const float relativeVelocity = particleMap.velY[id] - waterVelocity;
		particleMap.velY[id] = waterVelocity + (relativeVelocity + buoyantGravity(static_cast<int>(id)) * dt) * dragRetention;
	};
	fluidParallelForEachIndex(particleMap.size(), applyForces);
}
