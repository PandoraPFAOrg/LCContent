/**
 *  @file   LCContent/include/LCTopologicalAssociation/BIBHitMergingAlgorithm.h
 *
 *  @brief  Header file for the BIB hit merging algorithm class.
 *
 *  $Log: $
 */
#ifndef LC_BIB_HIT_MERGING_ALGORITHM_H
#define LC_BIB_HIT_MERGING_ALGORITHM_H 1

#include "Pandora/Algorithm.h"

#include <utility>

namespace lc_content {

template <typename, unsigned int>
class KDTreeLinkerAlgo;
template <typename, unsigned int>
class KDTreeNodeInfoT;

/**
 *  @brief  BIBHitMergingAlgorithm class
 *
 *  Controlled recovery of calo hits flagged isPossibleBIB. Each flagged, available hit is
 *  re-attached (as an isolated hit) to at most one cluster, the "host". A cluster can host
 *  the hit only if all of the following hold:
 *
 *   - Host eligibility: the cluster has an associated track, or its hadronic energy is at
 *     least MinHostClusterEnergy. This keeps small BIB-only clusters from acting as hosts.
 *   - Local continuity: at least MinClusterNeighbours of the hit's neighbours are
 *     non-isolated member hits of the cluster. A neighbour is a hit within
 *     NeighbourCutDistance transversely (the same cylinder used to define the flag) and
 *     within NeighbourNLayers pseudolayers. Shower halo is woven into its shower and
 *     passes; BIB hits that merely lie near a cluster do not. MinClusterNeighbours = 0
 *     disables this condition: any cluster with a member hit in range is a candidate.
 *   - Proximity: the nearest member hit of the cluster is within MaxRecombinationDistance.
 *   - Depth: the hit's pseudolayer lies within the cluster's pseudolayer span, extended by
 *     LayerSpanTolerance on each side.
 *   - Timing (optional, TimingCutEnabled, default off): the hit time is within
 *     MaxTimeDifference of the cluster's energy-weighted mean hit time.
 *
 *  If several clusters qualify, the one with the most neighbours wins, ties broken by the
 *  nearest member hit. Attached hits become isolated hits of the host, not members, so a
 *  recovered hit never helps a further hit qualify: recovery cannot chain outward across
 *  the BIB carpet.
 *
 *  Member hits are looked up in a kd-tree in (x, y, z, pseudolayer). The search region is
 *  +-NeighbourNLayers in pseudolayer and, in each spatial coordinate, the larger of
 *  SearchSafetyFactor x NeighbourCutDistance and MaxRecombinationDistance, so that no
 *  distance parameter is silently truncated by the search region.
 *
 *  Intended to run after track-cluster association, so that track matches are known.
 */
class BIBHitMergingAlgorithm : public pandora::Algorithm {
public:
  typedef KDTreeLinkerAlgo<std::pair<const pandora::CaloHit*, unsigned int>, 4> HitKDTree4D;
  typedef KDTreeNodeInfoT<std::pair<const pandora::CaloHit*, unsigned int>, 4> HitKDNode4D;

  /**
   *  @brief Default constructor
   */
  BIBHitMergingAlgorithm();

private:
  pandora::StatusCode Run();
  pandora::StatusCode ReadSettings(const pandora::TiXmlHandle xmlHandle);

  bool m_shouldUseCurrentClusterList; ///< Whether to use clusters from the current list in the algorithm
  pandora::StringVector m_additionalClusterListNames; ///< Additional cluster lists from which to consider clusters

  float m_minHostClusterEnergy; ///< Host eligibility: min cluster hadronic energy for clusters without an associated
                                ///< track, units GeV
  float m_maxRecombinationDistance;    ///< Max distance between the hit and the nearest non-isolated member hit of the
                                       ///< host, units mm
  unsigned int m_minClusterNeighbours; ///< Min number of the hit's cylinder neighbours that must belong to the host
                                       ///< cluster; 0 disables the requirement
  unsigned int
      m_neighbourNLayers; ///< Pseudolayer window of the neighbour cylinder (same convention as the flag definition)
  float m_neighbourCutDistanceSquared; ///< Transverse distance of the neighbour cylinder, stored squared, units mm^2
                                       ///< (XML value NeighbourCutDistance is in mm)
  float m_searchSafetyFactor; ///< Safety factor applied to the neighbour cut distance to define the kd-tree search
                              ///< region (which is never smaller than MaxRecombinationDistance)
  unsigned int m_layerSpanTolerance; ///< Allowed pseudolayer excursion of the hit beyond the host cluster's [inner,
                                     ///< outer] layer span

  bool m_timingCutEnabled;   ///< Whether to require time compatibility between the hit and the host cluster
  float m_maxTimeDifference; ///< Max |hit time - host cluster energy-weighted mean hit time|, units ns
};

} // namespace lc_content

#endif // #ifndef LC_BIB_HIT_MERGING_ALGORITHM_H
