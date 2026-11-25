/**
 *  @file   LCContent/src/LCUtility/CaloHitPreparationAlgorithm.cc
 *
 *  @brief  Implementation of the calo hit preparation algorithm class.
 *
 *  $Log: $
 */

#include "Pandora/AlgorithmHeaders.h"

#include "LCUtility/CaloHitPreparationAlgorithm.h"
#include "LCUtility/KDTreeLinkerAlgoT.h"

#include "LCObjects/LCCaloHit.h"

#include <algorithm>
#include <fstream>
#include <iterator>
#include <sstream>

using namespace pandora;

namespace lc_content {

CaloHitPreparationAlgorithm::CaloHitPreparationAlgorithm()
    : m_caloHitMaxSeparation2(100.f * 100.f), m_isolationCaloHitMaxSeparation2(1000.f * 1000.f), m_isolationNLayers(2),
      m_isolationCutDistanceFine2(25.f * 25.f), m_isolationCutDistanceCoarse2(200.f * 200.f),
      m_isolationSearchSafetyFactor(2.f), m_isolationMaxNearbyHits(2), m_mipLikeMipCut(5.f), m_mipNCellsForNearbyHit(2),
      m_mipMaxNearbyHits(1), m_bibNLayers(2), m_bibCaloHitMaxSeparationSquared(1000.f * 1000.f),
      m_bibCutDistanceSquared(25.f * 25.f), m_bibSearchSafetyFactor(2.f), m_bibFlaggingEnabled(false),
      m_bibTimingCutEnabled(false), m_bibTimingWindowLow(0.f), m_bibTimingWindowHigh(0.f),
      m_hitNodes4D(new std::vector<HitKDNode4D>), m_hitsKdTree4D(new HitKDTree4D) {}

//------------------------------------------------------------------------------------------------------------------------------------------

CaloHitPreparationAlgorithm::~CaloHitPreparationAlgorithm() {
  delete m_hitNodes4D;
  delete m_hitsKdTree4D;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode CaloHitPreparationAlgorithm::Run() {
  try {
    const CaloHitList* pCaloHitList(NULL);
    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetCurrentList(*this, pCaloHitList));
    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, this->CheckBIBFlagSupport(pCaloHitList));

    this->InitializeKDTree(pCaloHitList);

    OrderedCaloHitList orderedCaloHitList;
    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, orderedCaloHitList.Add(*pCaloHitList));

    for (OrderedCaloHitList::const_iterator iter = orderedCaloHitList.begin(), iterEnd = orderedCaloHitList.end();
         iter != iterEnd; ++iter) {
      for (CaloHitList::iterator hitIter = iter->second->begin(), hitIterEnd = iter->second->end();
           hitIter != hitIterEnd; ++hitIter) {
        this->CalculateCaloHitProperties(*hitIter, orderedCaloHitList);
      }
    }
  } catch (StatusCodeException& statusCodeException) {
    std::cout << "CaloHitPreparationAlgorithm: Failed to calculate calo hit properties, "
              << statusCodeException.ToString() << std::endl;
    return statusCodeException.GetStatusCode();
  }

  return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

void CaloHitPreparationAlgorithm::InitializeKDTree(const CaloHitList* const pCaloHitList) {
  m_hitsKdTree4D->clear();
  m_hitNodes4D->clear();
  KDTreeTesseract hitsBoundingRegion4D = fill_and_bound_4d_kd_tree(this, *pCaloHitList, *m_hitNodes4D, true);
  m_hitsKdTree4D->build(*m_hitNodes4D, hitsBoundingRegion4D);
  m_hitNodes4D->clear();
}

//------------------------------------------------------------------------------------------------------------------------------------------

void CaloHitPreparationAlgorithm::CalculateCaloHitProperties(const CaloHit* const pCaloHit,
                                                             const OrderedCaloHitList& orderedCaloHitList) {
  // Calculate number of adjacent pseudolayers to examine
  const unsigned int pseudoLayer(pCaloHit->GetPseudoLayer());
  const unsigned int isolationMaxLayer(pseudoLayer + m_isolationNLayers);
  const unsigned int isolationMinLayer((pseudoLayer < m_isolationNLayers) ? 0 : pseudoLayer - m_isolationNLayers);

  // Initialize variables
  bool isIsolated = true;
  unsigned int isolationNearbyHits = 0;

  // Loop over adjacent pseudolayers
  for (unsigned int iPseudoLayer = isolationMinLayer; iPseudoLayer <= isolationMaxLayer; ++iPseudoLayer) {
    OrderedCaloHitList::const_iterator adjacentPseudoLayerIter = orderedCaloHitList.find(iPseudoLayer);

    if (orderedCaloHitList.end() == adjacentPseudoLayerIter)
      continue;

    // IsIsolated flag
    if (isIsolated && (isolationMinLayer <= iPseudoLayer) && (isolationMaxLayer >= iPseudoLayer)) {
      isolationNearbyHits += this->IsolationCountNearbyHits(iPseudoLayer, pCaloHit);
      isIsolated = isolationNearbyHits < m_isolationMaxNearbyHits;
    }

    // Possible mip flag
    if (pseudoLayer == iPseudoLayer) {
      if (MUON == pCaloHit->GetHitType()) {
        PandoraContentApi::CaloHit::Metadata metadata;
        metadata.m_isPossibleMip = true;
        PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=,
                                PandoraContentApi::CaloHit::AlterMetadata(*this, pCaloHit, metadata));
        continue;
      }

      const CartesianVector& positionVector(pCaloHit->GetPositionVector());

      const float x(positionVector.GetX());
      const float y(positionVector.GetY());

      const float angularCorrection((BARREL == pCaloHit->GetHitRegion())
                                        ? positionVector.GetMagnitude() / std::sqrt(x * x + y * y)
                                        : positionVector.GetMagnitude() / std::fabs(positionVector.GetZ()));

      if ((pCaloHit->GetMipEquivalentEnergy() <= (m_mipLikeMipCut * angularCorrection) || pCaloHit->IsDigital()) &&
          (m_mipMaxNearbyHits >= this->MipCountNearbyHits(iPseudoLayer, pCaloHit))) {
        PandoraContentApi::CaloHit::Metadata metadata;
        metadata.m_isPossibleMip = true;
        PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=,
                                PandoraContentApi::CaloHit::AlterMetadata(*this, pCaloHit, metadata));
      }
    }
  }

  if (isIsolated) {
    PandoraContentApi::CaloHit::Metadata metadata;
    metadata.m_isIsolated = true;
    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=,
                            PandoraContentApi::CaloHit::AlterMetadata(*this, pCaloHit, metadata));
  }

  // IsPossibleBIB flag: nearby energy density below the per-pseudolayer cut loaded for this
  // hit's subdetector and region, and/or (when enabled) a hit time outside the accepted window.
  // A zero cut can never flag, so the neighbourhood sum is skipped in that case.
  bool isPossibleBIB = false;

  const float bibEnergyDensityCut(this->GetBIBEnergyDensityCut(pCaloHit));

  if (bibEnergyDensityCut > 0.f) {
    const unsigned int bibMaxLayer(pseudoLayer + m_bibNLayers);
    const unsigned int bibMinLayer((pseudoLayer < m_bibNLayers) ? 0 : pseudoLayer - m_bibNLayers);

    float bibNearbyEnergy = 0.f;

    for (unsigned int iPseudoLayer = bibMinLayer; iPseudoLayer <= bibMaxLayer; ++iPseudoLayer) {
      if (orderedCaloHitList.end() == orderedCaloHitList.find(iPseudoLayer))
        continue;

      bibNearbyEnergy += this->BIBSumNearbyEnergy(iPseudoLayer, pCaloHit);
    }

    // Density in GeV/mm^2/layer: summed energy over the sampled neighbourhood, normalized to its
    // transverse area and the number of pseudolayers in the window. The window is clipped at
    // pseudolayer 0 only; layers beyond the end of the detector, or across the ECAL/HCAL
    // boundary, are counted as sampled. ATTN: this normalisation must match the one used to
    // derive the cut tables (the cuts are fitted on exactly this quantity), so it cannot be
    // changed without re-deriving them.
    const unsigned int bibNSampledLayers(bibMaxLayer - bibMinLayer + 1);
    const float bibEnergyDensity(
        bibNearbyEnergy / (static_cast<float>(M_PI) * m_bibCutDistanceSquared * static_cast<float>(bibNSampledLayers)));

    isPossibleBIB = (bibEnergyDensity < bibEnergyDensityCut);
  }

  if (m_bibTimingCutEnabled &&
      ((pCaloHit->GetTime() < m_bibTimingWindowLow) || (pCaloHit->GetTime() > m_bibTimingWindowHigh)))
    isPossibleBIB = true;

  // ATTN: unlike the isolated and possible mip flags above, this flag lives on the LCCaloHit rather than on
  // the SDK calo hit, so it can only be set on hits created through the LCCaloHitFactory (checked up front
  // in CheckBIBFlagSupport)
  if (isPossibleBIB)
    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, SetPossibleBIB(pCaloHit));
}

//------------------------------------------------------------------------------------------------------------------------------------------

unsigned int CaloHitPreparationAlgorithm::IsolationCountNearbyHits(unsigned int searchLayer,
                                                                   const CaloHit* const pCaloHit) {
  const CartesianVector& positionVector(pCaloHit->GetPositionVector());
  const float positionMagnitudeSquared(positionVector.GetMagnitudeSquared());
  const float isolationCutDistanceSquared(
      (PandoraContentApi::GetGeometry(*this)->GetHitTypeGranularity(pCaloHit->GetHitType()) <= FINE)
          ? m_isolationCutDistanceFine2
          : m_isolationCutDistanceCoarse2);

  unsigned int nearbyHitsFound = 0;

  // construct the kd tree search
  CaloHitList nearby_hits;
  const float searchDistance(m_isolationSearchSafetyFactor * std::sqrt(isolationCutDistanceSquared));
  KDTreeTesseract searchRegionHits =
      build_4d_kd_search_region(pCaloHit, searchDistance, searchDistance, searchDistance, searchLayer);

  std::vector<HitKDNode4D> found;
  m_hitsKdTree4D->search(searchRegionHits, found);

  for (const auto& hit : found) {
    nearby_hits.push_back(hit.data);
  }

  for (CaloHitList::const_iterator iter = nearby_hits.begin(), iterEnd = nearby_hits.end(); iter != iterEnd; ++iter) {
    if (pCaloHit == *iter)
      continue;

    const CartesianVector positionDifference(positionVector - (*iter)->GetPositionVector());
    const CartesianVector crossProduct(positionVector.GetCrossProduct(positionDifference));

    if (positionDifference.GetMagnitudeSquared() > m_isolationCaloHitMaxSeparation2)
      continue;

    if ((crossProduct.GetMagnitudeSquared() / positionMagnitudeSquared) < isolationCutDistanceSquared)
      ++nearbyHitsFound;
  }

  return nearbyHitsFound;
}

//------------------------------------------------------------------------------------------------------------------------------------------

unsigned int CaloHitPreparationAlgorithm::MipCountNearbyHits(unsigned int searchLayer, const CaloHit* const pCaloHit) {
  const float mipNCellsForNearbyHit(m_mipNCellsForNearbyHit + 0.5f);

  unsigned int nearbyHitsFound = 0;
  const CartesianVector& positionVector(pCaloHit->GetPositionVector());
  const bool isHitInBarrelRegion(pCaloHit->GetHitRegion() == BARREL);

  // construct the kd tree search
  CaloHitList nearby_hits;
  const float searchDistance(std::sqrt(m_caloHitMaxSeparation2));
  KDTreeTesseract searchRegionHits =
      build_4d_kd_search_region(pCaloHit, searchDistance, searchDistance, searchDistance, searchLayer);

  std::vector<HitKDNode4D> found;
  m_hitsKdTree4D->search(searchRegionHits, found);

  for (const auto& hit : found) {
    nearby_hits.push_back(hit.data);
  }

  for (CaloHitList::const_iterator iter = nearby_hits.begin(), iterEnd = nearby_hits.end(); iter != iterEnd; ++iter) {
    if (pCaloHit == *iter)
      continue;

    const CartesianVector positionDifference(positionVector - (*iter)->GetPositionVector());

    if (positionDifference.GetMagnitudeSquared() > m_caloHitMaxSeparation2)
      continue;

    const float cellLengthScale(pCaloHit->GetCellLengthScale());

    if (isHitInBarrelRegion) {
      const float dX(std::fabs(positionDifference.GetX()));
      const float dY(std::fabs(positionDifference.GetY()));
      const float dZ(std::fabs(positionDifference.GetZ()));
      const float dPhi(std::sqrt(dX * dX + dY * dY));

      if ((dZ < (mipNCellsForNearbyHit * cellLengthScale)) && (dPhi < (mipNCellsForNearbyHit * cellLengthScale)))
        ++nearbyHitsFound;
    } else {
      const float dX(std::fabs(positionDifference.GetX()));
      const float dY(std::fabs(positionDifference.GetY()));

      if ((dX < (mipNCellsForNearbyHit * cellLengthScale)) && (dY < (mipNCellsForNearbyHit * cellLengthScale)))
        ++nearbyHitsFound;
    }
  }

  return nearbyHitsFound;
}

//------------------------------------------------------------------------------------------------------------------------------------------

float CaloHitPreparationAlgorithm::BIBSumNearbyEnergy(unsigned int searchLayer, const CaloHit* const pCaloHit) {
  const CartesianVector& positionVector(pCaloHit->GetPositionVector());
  const float positionMagnitudeSquared(positionVector.GetMagnitudeSquared());

  float nearbyEnergy = 0.f;

  // construct the kd tree search
  const float searchDistance(m_bibSearchSafetyFactor * std::sqrt(m_bibCutDistanceSquared));
  KDTreeTesseract searchRegionHits =
      build_4d_kd_search_region(pCaloHit, searchDistance, searchDistance, searchDistance, searchLayer);

  std::vector<HitKDNode4D> found;
  m_hitsKdTree4D->search(searchRegionHits, found);

  for (const auto& node : found) {
    const CaloHit* const pNearbyHit = node.data;

    // The hit's own energy is deliberately excluded: including it lets the most
    // energetic BIB hits lift themselves above the cut, notably weakening the veto
    if (pCaloHit == pNearbyHit)
      continue;

    const CartesianVector positionDifference(positionVector - pNearbyHit->GetPositionVector());
    const CartesianVector crossProduct(positionVector.GetCrossProduct(positionDifference));

    if (positionDifference.GetMagnitudeSquared() > m_bibCaloHitMaxSeparationSquared)
      continue;

    if ((crossProduct.GetMagnitudeSquared() / positionMagnitudeSquared) < m_bibCutDistanceSquared)
      nearbyEnergy += pNearbyHit->GetElectromagneticEnergy();
  }

  return nearbyEnergy;
}

//------------------------------------------------------------------------------------------------------------------------------------------

float CaloHitPreparationAlgorithm::GetBIBEnergyDensityCut(const CaloHit* const pCaloHit) const {
  const BIBCutsMap::const_iterator iter(m_bibCuts.find(BIBCutsKey(pCaloHit->GetHitType(), pCaloHit->GetHitRegion())));

  if (m_bibCuts.end() == iter)
    return 0.f;

  const FloatVector& cuts(iter->second);
  const unsigned int pseudoLayer(pCaloHit->GetPseudoLayer());

  return (pseudoLayer < cuts.size()) ? cuts[pseudoLayer] : 0.f;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode CaloHitPreparationAlgorithm::LoadBIBCuts(const std::string& fileName) {
  m_bibCuts.clear();

  if (fileName.empty())
    return STATUS_CODE_SUCCESS;

  std::ifstream file(fileName.c_str());

  if (!file.is_open()) {
    std::cout << "CaloHitPreparationAlgorithm: could not open BIB cuts file " << fileName << std::endl;
    return STATUS_CODE_NOT_FOUND;
  }

  std::string line;
  unsigned int lineNumber(0);

  while (std::getline(file, line)) {
    ++lineNumber;
    const std::size_t comment(line.find('#'));

    if (std::string::npos != comment)
      line.resize(comment);

    std::istringstream parser(line);
    std::string hitTypeName, regionName;
    int pseudoLayer(0);
    float cut(0.f);

    if (!(parser >> hitTypeName))
      continue; // blank line

    if (!(parser >> regionName >> pseudoLayer >> cut)) {
      std::cout << "CaloHitPreparationAlgorithm: malformed line " << lineNumber << " in BIB cuts file " << fileName
                << " (expected: hitType region pseudoLayer cut)" << std::endl;
      return STATUS_CODE_INVALID_PARAMETER;
    }

    HitType hitType(ECAL);

    if ("ECAL" == hitTypeName) {
      hitType = ECAL;
    } else if ("HCAL" == hitTypeName) {
      hitType = HCAL;
    } else {
      std::cout << "CaloHitPreparationAlgorithm: unknown hit type '" << hitTypeName << "' on line " << lineNumber
                << " of BIB cuts file " << fileName << " (expected ECAL or HCAL)" << std::endl;
      return STATUS_CODE_INVALID_PARAMETER;
    }

    HitRegion hitRegion(BARREL);

    if ("BARREL" == regionName) {
      hitRegion = BARREL;
    } else if ("ENDCAP" == regionName) {
      hitRegion = ENDCAP;
    } else {
      std::cout << "CaloHitPreparationAlgorithm: unknown region '" << regionName << "' on line " << lineNumber
                << " of BIB cuts file " << fileName << " (expected BARREL or ENDCAP)" << std::endl;
      return STATUS_CODE_INVALID_PARAMETER;
    }

    if (pseudoLayer < 0) {
      std::cout << "CaloHitPreparationAlgorithm: negative pseudolayer " << pseudoLayer << " on line " << lineNumber
                << " of BIB cuts file " << fileName << std::endl;
      return STATUS_CODE_INVALID_PARAMETER;
    }

    const std::size_t layerIndex(static_cast<std::size_t>(pseudoLayer));
    FloatVector& cuts(m_bibCuts[BIBCutsKey(hitType, hitRegion)]);

    if (cuts.size() <= layerIndex)
      cuts.resize(layerIndex + 1, 0.f);

    cuts[layerIndex] = cut;
  }

  // Optional selection of hit types: drop the tables of hit types not listed, and refuse a
  // listed hit type for which the file has no table (most likely a typo)
  if (!m_bibCutsHitTypes.empty()) {
    for (const std::string& hitTypeName : m_bibCutsHitTypes) {
      if (("ECAL" != hitTypeName) && ("HCAL" != hitTypeName)) {
        std::cout << "CaloHitPreparationAlgorithm: unknown hit type '" << hitTypeName
                  << "' in BIBCutsHitTypes (expected ECAL or HCAL)" << std::endl;
        return STATUS_CODE_INVALID_PARAMETER;
      }

      const HitType hitType(("ECAL" == hitTypeName) ? ECAL : HCAL);
      bool found(false);

      for (const auto& entry : m_bibCuts)
        found |= (entry.first.first == hitType);

      if (!found) {
        std::cout << "CaloHitPreparationAlgorithm: BIBCutsHitTypes lists '" << hitTypeName << "' but BIB cuts file "
                  << fileName << " has no table for it" << std::endl;
        return STATUS_CODE_INVALID_PARAMETER;
      }
    }

    for (BIBCutsMap::iterator iter = m_bibCuts.begin(); iter != m_bibCuts.end();) {
      const std::string hitTypeName((ECAL == iter->first.first) ? "ECAL" : "HCAL");
      const bool selected(m_bibCutsHitTypes.end() !=
                          std::find(m_bibCutsHitTypes.begin(), m_bibCutsHitTypes.end(), hitTypeName));
      iter = selected ? std::next(iter) : m_bibCuts.erase(iter);
    }
  }

  std::cout << "CaloHitPreparationAlgorithm: BIB cuts loaded from " << fileName << ":";

  for (const auto& entry : m_bibCuts) {
    std::cout << " " << ((ECAL == entry.first.first) ? "ECAL" : "HCAL") << "/"
              << ((BARREL == entry.first.second) ? "BARREL" : "ENDCAP") << " (" << entry.second.size() << " layers)";
  }

  std::cout << std::endl;

  return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode CaloHitPreparationAlgorithm::CheckBIBFlagSupport(const CaloHitList* const pCaloHitList) const {
  if (!m_bibFlaggingEnabled || pCaloHitList->empty())
    return STATUS_CODE_SUCCESS;

  // All hits of a list come from the same client, so checking the first one is enough
  if (NULL == GetLCCaloHit(*pCaloHitList->begin())) {
    std::cout << "CaloHitPreparationAlgorithm: BIB flagging is configured (BIBCutsFile or BIBTimingCutEnabled) but the "
              << "calo hits are not LCCaloHits and cannot carry the possible-BIB flag. Create the hits through "
              << "LCCaloHitFactory (as k4GaudiPandora does), or remove the BIB settings." << std::endl;
    return STATUS_CODE_INVALID_PARAMETER;
  }

  return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode CaloHitPreparationAlgorithm::ReadSettings(const TiXmlHandle xmlHandle) {
  float caloHitMaxSeparation(std::sqrt(m_caloHitMaxSeparation2));
  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "CaloHitMaxSeparation", caloHitMaxSeparation));
  m_caloHitMaxSeparation2 = caloHitMaxSeparation * caloHitMaxSeparation;

  float isolationCaloHitMaxSeparation(std::sqrt(m_isolationCaloHitMaxSeparation2));
  PANDORA_RETURN_RESULT_IF_AND_IF(
      STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
      XmlHelper::ReadValue(xmlHandle, "IsolationCaloHitMaxSeparation", isolationCaloHitMaxSeparation));
  m_isolationCaloHitMaxSeparation2 = isolationCaloHitMaxSeparation * isolationCaloHitMaxSeparation;

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "IsolationNLayers", m_isolationNLayers));

  float isolationCutDistanceFine(std::sqrt(m_isolationCutDistanceFine2));
  PANDORA_RETURN_RESULT_IF_AND_IF(
      STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
      XmlHelper::ReadValue(xmlHandle, "IsolationCutDistanceFine", isolationCutDistanceFine));
  m_isolationCutDistanceFine2 = isolationCutDistanceFine * isolationCutDistanceFine;

  float isolationCutDistanceCoarse(std::sqrt(m_isolationCutDistanceCoarse2));
  PANDORA_RETURN_RESULT_IF_AND_IF(
      STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
      XmlHelper::ReadValue(xmlHandle, "IsolationCutDistanceCoarse", isolationCutDistanceCoarse));
  m_isolationCutDistanceCoarse2 = isolationCutDistanceCoarse * isolationCutDistanceCoarse;

  PANDORA_RETURN_RESULT_IF_AND_IF(
      STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
      XmlHelper::ReadValue(xmlHandle, "IsolationSearchSafetyFactor", m_isolationSearchSafetyFactor));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "IsolationMaxNearbyHits", m_isolationMaxNearbyHits));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "MipLikeMipCut", m_mipLikeMipCut));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "MipNCellsForNearbyHit", m_mipNCellsForNearbyHit));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "MipMaxNearbyHits", m_mipMaxNearbyHits));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "BIBNLayers", m_bibNLayers));

  float bibCaloHitMaxSeparation(std::sqrt(m_bibCaloHitMaxSeparationSquared));
  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "BIBCaloHitMaxSeparation", bibCaloHitMaxSeparation));
  m_bibCaloHitMaxSeparationSquared = bibCaloHitMaxSeparation * bibCaloHitMaxSeparation;

  float bibCutDistance(std::sqrt(m_bibCutDistanceSquared));
  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "BIBCutDistance", bibCutDistance));
  m_bibCutDistanceSquared = bibCutDistance * bibCutDistance;

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "BIBSearchSafetyFactor", m_bibSearchSafetyFactor));

  // Per-pseudolayer energy density cut tables, one file for all subdetectors and regions; no
  // file means no hit is ever flagged by density. BIBCutsHitTypes optionally restricts which
  // tables of the file are used (default: all of them).
  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "BIBCutsFile", m_bibCutsFile));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadVectorOfValues(xmlHandle, "BIBCutsHitTypes", m_bibCutsHitTypes));

  PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, this->LoadBIBCuts(m_bibCutsFile));

  // Optional timing window: when enabled, a hit with time outside [low, high] ns is flagged
  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "BIBTimingCutEnabled", m_bibTimingCutEnabled));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "BIBTimingWindowLow", m_bibTimingWindowLow));

  PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=,
                                  XmlHelper::ReadValue(xmlHandle, "BIBTimingWindowHigh", m_bibTimingWindowHigh));

  m_bibFlaggingEnabled = (!m_bibCuts.empty() || m_bibTimingCutEnabled);

  return STATUS_CODE_SUCCESS;
}

} // namespace lc_content
