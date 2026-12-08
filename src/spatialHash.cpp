
#include <algorithm>

void GlobalSpatialHash::init(const std::vector<t_mechon>& mechones, float cellSize) {
    invCellSize_ = 1.0f / cellSize;
    strandOffsets_.resize(mechones.size());
    refs_.clear();

    int totalParticles = 0;
    for (int s = 0; s < static_cast<int>(mechones.size()); ++s) {
        strandOffsets_[s] = totalParticles;
        const auto& parts = mechones[s].particulas;
        for (int p = 0; p < static_cast<int>(parts.size()); ++p) {
            refs_.push_back({s, p});
            totalParticles++;
        }
    }

    tableSize_ = std::max<std::size_t>(1, static_cast<std::size_t>(totalParticles) * 2);
    head_.assign(tableSize_, -1);
    next_.assign(totalParticles, -1);
    cellCoords_.resize(totalParticles);
}

void GlobalSpatialHash::build(const std::vector<t_mechon>& mechones, bool ignorarVirtuales) {
    std::fill(head_.begin(), head_.end(), -1);

    int gid = 0;
    for (int s = 0; s < static_cast<int>(mechones.size()); ++s) {
        const auto& parts = mechones[s].particulas;
        for (int p = 0; p < static_cast<int>(parts.size()); ++p, ++gid) {
            if (ignorarVirtuales && parts[p].virt) continue;

            CellCoord c = toCell(parts[p].X);
            cellCoords_[gid] = c;

            std::size_t bucket = hashCoords(c.x, c.y, c.z);
            next_[gid] = head_[bucket];
            head_[bucket] = gid;
        }
    }
}

void GlobalSpatialHash::queryNeighbors(const std::vector<t_mechon>& mechones,
                                       int mechonIdx,
                                       int localIdx,
                                       float radius,
                                       std::vector<int>& outGlobalNeighbors,
                                       bool ignorarVirtuales) const {
    outGlobalNeighbors.clear();

    const t_particula& self = mechones[mechonIdx].particulas[localIdx];
    if (ignorarVirtuales && self.virt) return;

    const int selfGid = toGlobalIndex(mechonIdx, localIdx);
    const Vec3& p = self.X;
    const float radiusSq = radius * radius;

    int minX = coordToCell(p.x - radius), maxX = coordToCell(p.x + radius);
    int minY = coordToCell(p.y - radius), maxY = coordToCell(p.y + radius);
    int minZ = coordToCell(p.z - radius), maxZ = coordToCell(p.z + radius);

    for (int gx = minX; gx <= maxX; ++gx) {
        for (int gy = minY; gy <= maxY; ++gy) {
            for (int gz = minZ; gz <= maxZ; ++gz) {
                std::size_t bucket = hashCoords(gx, gy, gz);

                for (int j = head_[bucket]; j != -1; j = next_[j]) {
                    if (j == selfGid) continue;

                    const CellCoord& cj = cellCoords_[j];
                    if (cj.x != gx || cj.y != gy || cj.z != gz) continue;

                    const ParticleRef& refJ = refs_[j];
                    const t_particula& partJ = mechones[refJ.strandIdx].particulas[refJ.localIdx];
                    if (ignorarVirtuales && partJ.virt) continue;

                    const Vec3& pj = partJ.X;
                    float dx = p.x - pj.x;
                    float dy = p.y - pj.y;
                    float dz = p.z - pj.z;

                    if (dx * dx + dy * dy + dz * dz < radiusSq) {
                        outGlobalNeighbors.push_back(j);
                    }
                }
            }
        }
    }
}
