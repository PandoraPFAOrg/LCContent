/**
 *  @file   LCContent/src/LCTopologicalAssociation/BIBHitMergingAlgorithm.cc
 *
 *  @brief  Implementation of the BIB hit merging algorithm class.
 *
 *  $Log: $
 */

#include "Pandora/AlgorithmHeaders.h"

#include "LCTopologicalAssociation/BIBHitMergingAlgorithm.h"

#include "LCObjects/LCCaloHit.h"
#include "LCUtility/KDTreeLinkerAlgoT.h"

#include <algorithm>
#include <array>
#include <limits>
#include <map>

using namespace pandora;

namespace lc_content {

BIBHitMergingAlgorithm::BIBHitMergingAlgorithm()
    : m_shouldUseCurrentClusterList(true), m_minHostClusterEnergy(2.f), m_maxRecombinationDistance(50.f),
      m_minClusterNeighbours(2), m_neighbourNLayers(2), m_neighbourCutDistanceSquared(25.f * 25.f),
      m_searchSafetyFactor(2.5f), m_layerSpanTolerance(2), m_timingCutEnabled(false), m_maxTimeDifference(1.f) {}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode BIBHitMergingAlgorithm::Run() {
  // Read specified lists of input clusters
  ClusterList clusterList;

  if (m_shouldUseCurrentClusterList) {
    const ClusterList* pClusterList = NULL;
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetCurrentList(*this, pClusterList));

    clusterList.insert(clusterList.end(), pClusterList->begin(), pClusterList->end());
  }

  for (const auto& name : m_additionalClusterListNames) {
    const ClusterList* pClusterList = NULL;

    if (STATUS_CODE_SUCCESS == PandoraContentApi::GetList(*this, name, pClusterList)) {
      clusterList.insert(clusterList.end(), pClusterList->begin(), pClusterList->end());
    } else {
      std::cout << "BIBHitMergingAlgorithm: Failed to obtain cluster list " << name << std::endl;
    }
  }

  // Eligible hosts: track-associated clusters, or clusters above the energy threshold.
  // Per host: pseudolayer span, energy-weighted mean hit time (for the optional timing
  // gate), and the kd-tree nodes of its non-isolated member hits.
  typedef std::pair<const CaloHit*, unsigned int> HitAndHost;
  std::vector<const Cluster*> hosts;
  std::vector<unsigned int> hostInnerLayer, hostOuterLayer;
  FloatVector hostMeanTime;
  std::vector<HitKDNode4D> memberNodes;
  std::array<float, 4> minpos{{std::numeric_limits<float>::max(), std::numeric_limits<float>::max(),
                               std::numeric_limits<float>::max(), std::numeric_limits<float>::max()}};
  std::array<float, 4> maxpos{{std::numeric_limits<float>::lowest(), std::numeric_limits<float>::lowest(),
                               std::numeric_limits<float>::lowest(), std::numeric_limits<float>::lowest()}};

  for (const auto* pCluster : clusterList) {
    if (NULL == pCluster)
      continue;

    if (pCluster->GetAssociatedTrackList().empty() && (pCluster->GetHadronicEnergy() < m_minHostClusterEnergy))
      continue;

    const unsigned int hostIndex(hosts.size());
    hosts.push_back(pCluster);
    hostInnerLayer.push_back(pCluster->GetInnerPseudoLayer());
    hostOuterLayer.push_back(pCluster->GetOuterPseudoLayer());

    float timeEnergySum(0.f), energySum(0.f);
    const OrderedCaloHitList& orderedCaloHitList(pCluster->GetOrderedCaloHitList());

    for (const auto& layerEntry : orderedCaloHitList) {
      for (const CaloHit* const pMemberHit : *layerEntry.second) {
        const CartesianVector& position(pMemberHit->GetPositionVector());
        const float layer(static_cast<float>(pMemberHit->GetPseudoLayer()));
        memberNodes.emplace_back(HitAndHost(pMemberHit, hostIndex), position.GetX(), position.GetY(), position.GetZ(),
                                 layer);

        timeEnergySum += pMemberHit->GetTime() * pMemberHit->GetElectromagneticEnergy();
        energySum += pMemberHit->GetElectromagneticEnergy();

        minpos[0] = std::min(position.GetX(), minpos[0]);
        minpos[1] = std::min(position.GetY(), minpos[1]);
        minpos[2] = std::min(position.GetZ(), minpos[2]);
        maxpos[0] = std::max(position.GetX(), maxpos[0]);
        maxpos[1] = std::max(position.GetY(), maxpos[1]);
        maxpos[2] = std::max(position.GetZ(), maxpos[2]);
        minpos[3] = std::min(layer, minpos[3]);
        maxpos[3] = std::max(layer, maxpos[3]);
      }
    }

    hostMeanTime.push_back((energySum > 0.f) ? timeEnergySum / energySum : 0.f);
  }

  if (memberNodes.empty())
    return STATUS_CODE_SUCCESS;

  HitKDTree4D membersKdTree;
  KDTreeTesseract membersBoundingRegion(minpos[0], maxpos[0], minpos[1], maxpos[1], minpos[2], maxpos[2], minpos[3],
                                        maxpos[3]);
  membersKdTree.build(memberNodes, membersBoundingRegion);

  // Loop over the available flagged hits and attach each to the host cluster it is
  // locally continuous with, if any. Attached hits become isolated hits of the host,
  // not members, so they never seed further attachments.
  const CaloHitList* pCaloHitList = NULL;
  PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetCurrentList(*this, pCaloHitList));

  // Search region: wide enough for every distance parameter, so none is truncated by it
  const float searchDistance(
      std::max(m_searchSafetyFactor * std::sqrt(m_neighbourCutDistanceSquared), m_maxRecombinationDistance));
  const float layerHalfWindow(static_cast<float>(m_neighbourNLayers) + 0.5f);
  std::vector<HitKDNode4D> found;

  for (const CaloHit* const pCaloHit : *pCaloHitList) {
    if (!IsPossibleBIB(pCaloHit) || !PandoraContentApi::IsAvailable(*this, pCaloHit))
      continue;

    const CartesianVector& positionVector(pCaloHit->GetPositionVector());
    const float positionMagnitudeSquared(positionVector.GetMagnitudeSquared());
    const unsigned int pseudoLayer(pCaloHit->GetPseudoLayer());

    found.clear();
    const float layer(static_cast<float>(pseudoLayer));
    KDTreeTesseract searchRegion(positionVector.GetX() - searchDistance, positionVector.GetX() + searchDistance,
                                 positionVector.GetY() - searchDistance, positionVector.GetY() + searchDistance,
                                 positionVector.GetZ() - searchDistance, positionVector.GetZ() + searchDistance,
                                 layer - layerHalfWindow, layer + layerHalfWindow);
    membersKdTree.search(searchRegion, found);

    if (found.empty())
      continue;

    // Count cylinder neighbours and track the nearest member hit, per candidate host. Every
    // host with a member hit in the search region gets an entry (possibly with zero
    // neighbours), so MinClusterNeighbours = 0 genuinely disables the neighbour requirement.
    std::map<unsigned int, unsigned int> neighbourCounts;
    std::map<unsigned int, float> minDistanceSquareds;

    for (const auto& node : found) {
      const CaloHit* const pMemberHit = node.data.first;
      const unsigned int hostIndex(node.data.second);

      const unsigned int memberLayer(pMemberHit->GetPseudoLayer());
      const unsigned int layerDifference((memberLayer > pseudoLayer) ? memberLayer - pseudoLayer
                                                                     : pseudoLayer - memberLayer);

      if (layerDifference > m_neighbourNLayers)
        continue;

      const CartesianVector positionDifference(positionVector - pMemberHit->GetPositionVector());
      const float separationSquared(positionDifference.GetMagnitudeSquared());

      std::map<unsigned int, float>::iterator distIter(minDistanceSquareds.find(hostIndex));

      if ((minDistanceSquareds.end() == distIter) || (separationSquared < distIter->second))
        minDistanceSquareds[hostIndex] = separationSquared;

      unsigned int& neighbourCount(neighbourCounts[hostIndex]);
      const CartesianVector crossProduct(positionVector.GetCrossProduct(positionDifference));

      if ((crossProduct.GetMagnitudeSquared() / positionMagnitudeSquared) < m_neighbourCutDistanceSquared)
        ++neighbourCount;
    }

    // Best host: most cylinder neighbours, ties broken by nearest member hit
    const Cluster* pBestHostCluster(NULL);
    unsigned int bestNeighbourCount(0);
    float bestDistanceSquared(std::numeric_limits<float>::max());

    for (const auto& [hostIndex, neighbourCount] : neighbourCounts) {
      if (neighbourCount < m_minClusterNeighbours)
        continue;

      const float distanceSquared(minDistanceSquareds[hostIndex]);

      if (distanceSquared > m_maxRecombinationDistance * m_maxRecombinationDistance)
        continue;

      if ((pseudoLayer + m_layerSpanTolerance < hostInnerLayer[hostIndex]) ||
          (pseudoLayer > hostOuterLayer[hostIndex] + m_layerSpanTolerance))
        continue;

      if (m_timingCutEnabled && (std::fabs(pCaloHit->GetTime() - hostMeanTime[hostIndex]) > m_maxTimeDifference))
        continue;

      if ((neighbourCount > bestNeighbourCount) ||
          ((neighbourCount == bestNeighbourCount) && (distanceSquared < bestDistanceSquared))) {
        pBestHostCluster = hosts[hostIndex];
        bestNeighbourCount = neighbourCount;
        bestDistanceSquared = distanceSquared;
      }
    }

    if (NULL != pBestHostCluster) {
      PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=,
                               PandoraContentApi::AddIsolatedToCluster(*this, pBestHostCluster, pCaloHit));
    }
  }

  return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode BIBHitMergingAlgorithm::ReadSettings(const TiXmlHandle xmlHandle) {
  PANDORA_RETURN_RESULT_IF_AND_IF(
      STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
      XmlHelper::ReadValue(xmlHandle, "ShouldUseCurrentClusterList", m_shouldUseCurrentClusterList));

  PANDORA_RETURN_RESULT_IF_AND_IF(
      STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
      XmlHelper::ReadVectorOfValues(xmlHandle, "AdditionalClusterListNames", m_additionalClusterListNames));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "MinHostClusterEnergy", m_minHostClusterEnergy));

  PANDORA_RETURN_RESULT_IF_AND_IF(
      STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
      XmlHelper::ReadValue(xmlHandle, "MaxRecombinationDistance", m_maxRecombinationDistance));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "MinClusterNeighbours", m_minClusterNeighbours));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "NeighbourNLayers", m_neighbourNLayers));

  float neighbourCutDistance(std::sqrt(m_neighbourCutDistanceSquared));
  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "NeighbourCutDistance", neighbourCutDistance));
  m_neighbourCutDistanceSquared = neighbourCutDistance * neighbourCutDistance;

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "SearchSafetyFactor", m_searchSafetyFactor));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "LayerSpanTolerance", m_layerSpanTolerance));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "TimingCutEnabled", m_timingCutEnabled));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "MaxTimeDifference", m_maxTimeDifference));

  return STATUS_CODE_SUCCESS;
}

} // namespace lc_content
