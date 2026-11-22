/*
 * Copyright (c) 2020-2024 Key4hep-Project.
 *
 * This file is part of Key4hep.
 * See https://key4hep.github.io/key4hep-doc/ for further info.
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include "Api/PandoraApi.h"

#include <DD4hep/DD4hepUnits.h>
#include <DD4hep/DetElement.h>
#include <DD4hep/DetType.h>
#include <DD4hep/Detector.h>
#include <DD4hep/DetectorSelector.h>
#include <DDCaloHitCreator.h>
#include <DDRec/DetectorData.h>

#include "GaudiKernel/MsgStream.h"

#include <edm4hep/CalorimeterHit.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

dd4hep::rec::LayeredCalorimeterData* getExtension(unsigned int includeFlag, unsigned int excludeFlag = 0);

std::vector<DDCaloHitCreator::PrecomputedLayer>
DDCaloHitCreator::buildLayerCache(const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer>& layers) {
  std::vector<PrecomputedLayer> out(layers.size());
  float firstNonZeroAbsorber = -1.f;
  for (size_t i = 0; i < layers.size(); ++i) {
    float absorberThickness = (layers[i].inner_thickness - layers[i].sensitive_thickness / 2.0) / dd4hep::mm;
    if (i > 0) {
      absorberThickness += (layers[i - 1].outer_thickness - layers[i - 1].sensitive_thickness / 2.0) / dd4hep::mm;
    }
    if (absorberThickness >= std::numeric_limits<float>::epsilon()) {
      firstNonZeroAbsorber = absorberThickness;
      break;
    }
  }

  for (size_t physicalLayer = 0; physicalLayer < layers.size(); ++physicalLayer) {
    PrecomputedLayer entry;
    entry.cellSize0 = layers[physicalLayer].cellSize0 / dd4hep::mm;
    entry.cellSize1 = layers[physicalLayer].cellSize1 / dd4hep::mm;

    double thickness =
        (layers[physicalLayer].inner_thickness + layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;
    double nRadLengths = layers[physicalLayer].inner_nRadiationLengths;
    double nIntLengths = layers[physicalLayer].inner_nInteractionLengths;
    double layerAbsorberThickness =
        (layers[physicalLayer].inner_thickness - layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;

    if (physicalLayer > 0) {
      thickness +=
          (layers[physicalLayer - 1].outer_thickness - layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;
      nRadLengths += layers[physicalLayer - 1].outer_nRadiationLengths;
      nIntLengths += layers[physicalLayer - 1].outer_nInteractionLengths;
      layerAbsorberThickness +=
          (layers[physicalLayer - 1].outer_thickness - layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;
    }

    entry.cellThickness = static_cast<float>(thickness);
    entry.nRadLengths = static_cast<float>(nRadLengths);
    entry.nIntLengths = static_cast<float>(nIntLengths);
    entry.valid = !(entry.nRadLengths < std::numeric_limits<float>::epsilon() ||
                    entry.nIntLengths < std::numeric_limits<float>::epsilon());

    entry.absorberCorrection = 1.0f;
    if (firstNonZeroAbsorber >= 0.f && layerAbsorberThickness > std::numeric_limits<float>::epsilon()) {
      entry.absorberCorrection = firstNonZeroAbsorber / layerAbsorberThickness;
    }
    out[physicalLayer] = entry;
  }
  return out;
}

DDCaloHitCreator::DDCaloHitCreator(const Settings& settings, pandora::Pandora& pandora,
                                   const Gaudi::Algorithm* algorithm)
    : m_settings(settings), m_pandora(pandora), m_hCalBarrelLayerThickness(0.f), m_hCalEndCapLayerThickness(0.f),
      m_calorimeterHitVector(0), m_volumeManager(), m_algorithm(*algorithm) {
  const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer>& barrelLayers =
      getExtension((dd4hep::DetType::CALORIMETER | dd4hep::DetType::HADRONIC | dd4hep::DetType::BARREL),
                   (dd4hep::DetType::AUXILIARY | dd4hep::DetType::FORWARD))
          ->layers;

  const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer>& endcapLayers =
      getExtension((dd4hep::DetType::CALORIMETER | dd4hep::DetType::HADRONIC | dd4hep::DetType::ENDCAP),
                   (dd4hep::DetType::AUXILIARY | dd4hep::DetType::FORWARD))
          ->layers;

  /// Take thicknesses from last layer (was like that before with gear)
  m_hCalEndCapLayerThickness = (endcapLayers.back().inner_thickness + endcapLayers.back().outer_thickness) / dd4hep::mm;
  m_hCalBarrelLayerThickness = (barrelLayers.back().inner_thickness + barrelLayers.back().outer_thickness) / dd4hep::mm;

  if ((m_hCalEndCapLayerThickness < std::numeric_limits<float>::epsilon()) ||
      (m_hCalBarrelLayerThickness < std::numeric_limits<float>::epsilon()))
    throw pandora::StatusCodeException(pandora::STATUS_CODE_INVALID_PARAMETER);

  m_hcalBarrelLayerCache = buildLayerCache(barrelLayers);
  m_hcalEndcapLayerCache = buildLayerCache(endcapLayers);

  try {
    const auto& ecalBarrelLayers =
        getExtension((dd4hep::DetType::CALORIMETER | dd4hep::DetType::ELECTROMAGNETIC | dd4hep::DetType::BARREL),
                     (dd4hep::DetType::AUXILIARY | dd4hep::DetType::FORWARD))
            ->layers;
    const auto& ecalEndcapLayers =
        getExtension((dd4hep::DetType::CALORIMETER | dd4hep::DetType::ELECTROMAGNETIC | dd4hep::DetType::ENDCAP),
                     (dd4hep::DetType::AUXILIARY | dd4hep::DetType::FORWARD))
            ->layers;
    m_ecalBarrelLayerCache = buildLayerCache(ecalBarrelLayers);
    m_ecalEndcapLayerCache = buildLayerCache(ecalEndcapLayers);
  } catch (...) {
  }

  auto buildCosSin = [](unsigned int sym, float phi0) {
    std::vector<std::pair<float, float>> out;
    if (sym > 2) {
      out.reserve(sym);
      const float twoPi = 2.f * M_PI;
      for (unsigned int i = 0; i < sym; ++i) {
        const float phi = phi0 + i * twoPi / static_cast<float>(sym);
        out.emplace_back(std::cos(phi), std::sin(phi));
      }
    }
    return out;
  };
  m_hcalBarrelOuterCosSin = buildCosSin(m_settings.m_hCalBarrelOuterSymmetry, m_settings.m_hCalBarrelOuterPhi0);
  m_hcalEndcapInnerCosSin = buildCosSin(static_cast<unsigned int>(m_settings.m_hCalEndCapInnerSymmetryOrder),
                                        m_settings.m_hCalEndCapInnerPhiCoordinate);

  m_layerField = &m_bitFieldCoder["layer"];
  m_systemField = &m_bitFieldCoder["system"];
  m_barrelNormalCache.reserve(2048);

  dd4hep::Detector& theDetector = dd4hep::Detector::getInstance();
  m_volumeManager = theDetector.volumeManager();
  if (!m_volumeManager.isValid()) {
    theDetector.apply("DD4hepVolumeManager", 0, nullptr);
    m_volumeManager = theDetector.volumeManager();
  }
}

DDCaloHitCreator::~DDCaloHitCreator() = default;

pandora::StatusCode
DDCaloHitCreator::createCaloHits(const std::map<std::string, std::vector<edm4hep::CalorimeterHit>>& eCaloHitsMap,
                                 const std::vector<edm4hep::CalorimeterHit>& hCalCaloHits,
                                 const std::vector<edm4hep::CalorimeterHit>& muonCaloHits,
                                 const std::vector<edm4hep::CalorimeterHit>& lCalCaloHits,
                                 const std::vector<edm4hep::CalorimeterHit>& lhCalCaloHits) const {
  PANDORA_RETURN_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=, createECalCaloHits(eCaloHitsMap))
  PANDORA_RETURN_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=, createHCalCaloHits(hCalCaloHits))
  PANDORA_RETURN_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=, createMuonCaloHits(muonCaloHits))
  PANDORA_RETURN_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=, createLCalCaloHits(lCalCaloHits))
  PANDORA_RETURN_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=, createLHCalCaloHits(lhCalCaloHits))

  return pandora::STATUS_CODE_SUCCESS;
}
//------------------------------------------------------------------------------------------------------------------------------------------

pandora::StatusCode DDCaloHitCreator::createECalCaloHits(
    const std::map<std::string, std::vector<edm4hep::CalorimeterHit>>& inputECalCaloHits) const {

  for (const auto& [originalCollectionName, hits] : inputECalCaloHits) {
    if (hits.empty()) {
      continue;
    }
    if (m_ecalBarrelLayerCache.empty() || m_ecalEndcapLayerCache.empty()) {
      m_algorithm.error() << "Layer information missing for ECAL!" << endmsg;
      return pandora::STATUS_CODE_FAILURE;
    }

    float baseECalToMip = m_settings.m_eCalToMip;
    float baseECalMipThreshold = m_settings.m_eCalMipThreshold;
    float baseECalToEMGeV = m_settings.m_eCalToEMGeV;
    float baseECalToHadGeVBarrel = m_settings.m_eCalToHadGeVBarrel;
    float baseECalToHadGeVEndCap = m_settings.m_eCalToHadGeVEndCap;

    if (m_settings.m_useEcalScLayers) {
      std::string collectionName = originalCollectionName;
      std::ranges::transform(collectionName, collectionName.begin(),
                             [](unsigned char c) { return std::tolower(c); });

      if (originalCollectionName.find("ecal") == std::string::npos) {
        m_algorithm.warning() << "WARNING: Mismatching hybrid ECal collection name: " << originalCollectionName
                              << endmsg;
      }

      if (originalCollectionName.find("si") != std::string::npos) {
        baseECalToMip = m_settings.m_eCalSiToMip;
        baseECalMipThreshold = m_settings.m_eCalSiMipThreshold;
        baseECalToEMGeV = m_settings.m_eCalSiToEMGeV;
        baseECalToHadGeVBarrel = m_settings.m_eCalSiToHadGeVBarrel;
        baseECalToHadGeVEndCap = m_settings.m_eCalSiToHadGeVEndCap;
      } else if (originalCollectionName.find("sc") != std::string::npos) {
        baseECalToMip = m_settings.m_eCalScToMip;
        baseECalMipThreshold = m_settings.m_eCalScMipThreshold;
        baseECalToEMGeV = m_settings.m_eCalScToEMGeV;
        baseECalToHadGeVBarrel = m_settings.m_eCalScToHadGeVBarrel;
        baseECalToHadGeVEndCap = m_settings.m_eCalScToHadGeVEndCap;
      }
    }

    const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer> dummyLayers;

    for (const auto& hit : hits) {
      try {
        float absorberCorrection = 1.0f;

        PandoraApi::CaloHit::Parameters caloHitParameters;
        caloHitParameters.m_hitType = pandora::ECAL;
        caloHitParameters.m_isDigital = false;
        const auto cellID = hit.getCellID();
        const unsigned int layerVal = static_cast<unsigned int>(m_layerField->value(cellID));
        caloHitParameters.m_layer = layerVal;
        caloHitParameters.m_isInOuterSamplingLayer = false;
        this->getCommonCaloHitProperties(hit, caloHitParameters);

        const bool isBarrel =
            (!m_settings.m_useSystemId && std::fabs(hit.getPosition()[2]) < m_settings.m_eCalBarrelOuterZ) ||
            (m_settings.m_useSystemId && m_systemField->value(cellID) == m_settings.m_ecalBarrelSystemId);

        if (isBarrel) {
          const int physicalLayer =
              std::min(static_cast<int>(layerVal), static_cast<int>(m_ecalBarrelLayerCache.size() - 1));
          const PrecomputedLayer& pl = m_ecalBarrelLayerCache[physicalLayer];
          if (!pl.valid) {
            m_algorithm.warning()
                << "CaloHitCreator::getBarrelCaloHitProperties: Calo hit has 0 radiation or interaction length."
                << endmsg;
            throw pandora::StatusCodeException(pandora::STATUS_CODE_INVALID_PARAMETER);
          }
          caloHitParameters.m_hitRegion = pandora::BARREL;
          caloHitParameters.m_cellSize0 = pl.cellSize0;
          caloHitParameters.m_cellSize1 = pl.cellSize1;
          caloHitParameters.m_cellThickness = pl.cellThickness;
          caloHitParameters.m_nCellRadiationLengths = pl.nRadLengths;
          caloHitParameters.m_nCellInteractionLengths = pl.nIntLengths;
          absorberCorrection = pl.absorberCorrection;

          this->getBarrelCaloHitProperties(hit, dummyLayers, m_settings.m_eCalBarrelInnerSymmetry, caloHitParameters,
                                           m_settings.m_eCalBarrelNormalVector, absorberCorrection);
          caloHitParameters.m_hadronicEnergy = baseECalToHadGeVBarrel * hit.getEnergy();
        } else {
          const int physicalLayer =
              std::min(static_cast<int>(layerVal), static_cast<int>(m_ecalEndcapLayerCache.size() - 1));
          const PrecomputedLayer& pl = m_ecalEndcapLayerCache[physicalLayer];
          if (!pl.valid) {
            m_algorithm.warning() << "CaloHitCreator::GetEndCapCaloHitProperties: Calo hit has 0 radiation length or "
                                     "interaction length. Not creating a Pandora calo hit."
                                  << endmsg;
            throw pandora::StatusCodeException(pandora::STATUS_CODE_INVALID_PARAMETER);
          }
          caloHitParameters.m_hitRegion = pandora::ENDCAP;
          caloHitParameters.m_cellSize0 = pl.cellSize0;
          caloHitParameters.m_cellSize1 = pl.cellSize1;
          caloHitParameters.m_cellThickness = pl.cellThickness;
          caloHitParameters.m_nCellRadiationLengths = pl.nRadLengths;
          caloHitParameters.m_nCellInteractionLengths = pl.nIntLengths;
          absorberCorrection = pl.absorberCorrection;
          caloHitParameters.m_cellNormalVector =
              (hit.getPosition()[2] > 0) ? pandora::CartesianVector(0, 0, 1) : pandora::CartesianVector(0, 0, -1);
          caloHitParameters.m_hadronicEnergy = baseECalToHadGeVEndCap * hit.getEnergy();
        }

        caloHitParameters.m_mipEquivalentEnergy = hit.getEnergy() * baseECalToMip * absorberCorrection;

        if (caloHitParameters.m_mipEquivalentEnergy.Get() < baseECalMipThreshold)
          continue;

        caloHitParameters.m_electromagneticEnergy = baseECalToEMGeV * hit.getEnergy();

        if (m_settings.m_stripSplittingOn) {
          const float splitCellSize =
              std::min(caloHitParameters.m_cellSize0.Get(), caloHitParameters.m_cellSize1.Get());
          caloHitParameters.m_cellSize0 = splitCellSize;
          caloHitParameters.m_cellSize1 = splitCellSize;
        }

        PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                                PandoraApi::CaloHit::Create(m_pandora, caloHitParameters))

      } catch (const std::exception& e) {
        m_algorithm.error() << "Exception processing ECAL hit: " << e.what() << endmsg;
      }
    }
  }
  return pandora::STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

pandora::StatusCode
DDCaloHitCreator::createHCalCaloHits(const std::vector<edm4hep::CalorimeterHit>& hCalCaloHits) const {

  if (hCalCaloHits.empty())
    return pandora::STATUS_CODE_SUCCESS;

  if (m_hcalBarrelLayerCache.empty() || m_hcalEndcapLayerCache.empty()) {
    m_algorithm.error() << "Layer information missing for HCAL!" << endmsg;
    return pandora::STATUS_CODE_FAILURE;
  }

  const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer> dummyLayers;

  for (const auto& hit : hCalCaloHits) {
    try {
      PandoraApi::CaloHit::Parameters caloHitParameters;
      caloHitParameters.m_hitType = pandora::HCAL;
      caloHitParameters.m_isDigital = false;
      const unsigned int layerVal = static_cast<unsigned int>(m_layerField->value(hit.getCellID()));
      caloHitParameters.m_layer = layerVal;
      caloHitParameters.m_isInOuterSamplingLayer = (this->getNLayersFromEdge(hit) <= m_settings.m_nOuterSamplingLayers);
      this->getCommonCaloHitProperties(hit, caloHitParameters);

      float absorberCorrection = 1.0f;

      if (std::fabs(hit.getPosition()[2]) < m_settings.m_hCalBarrelOuterZ) {
        const int physicalLayer =
            std::min(static_cast<int>(layerVal), static_cast<int>(m_hcalBarrelLayerCache.size() - 1));
        const PrecomputedLayer& pl = m_hcalBarrelLayerCache[physicalLayer];
        if (!pl.valid) {
          m_algorithm.warning()
              << "CaloHitCreator::getBarrelCaloHitProperties: Calo hit has 0 radiation or interaction length."
              << endmsg;
          throw pandora::StatusCodeException(pandora::STATUS_CODE_INVALID_PARAMETER);
        }
        caloHitParameters.m_hitRegion = pandora::BARREL;
        caloHitParameters.m_cellSize0 = pl.cellSize0;
        caloHitParameters.m_cellSize1 = pl.cellSize1;
        caloHitParameters.m_cellThickness = pl.cellThickness;
        caloHitParameters.m_nCellRadiationLengths = pl.nRadLengths;
        caloHitParameters.m_nCellInteractionLengths = pl.nIntLengths;
        absorberCorrection = pl.absorberCorrection;

        this->getBarrelCaloHitProperties(hit, dummyLayers, m_settings.m_hCalBarrelInnerSymmetry, caloHitParameters,
                                         m_settings.m_hCalBarrelNormalVector, absorberCorrection);
      } else {
        const int physicalLayer =
            std::min(static_cast<int>(layerVal), static_cast<int>(m_hcalEndcapLayerCache.size() - 1));
        const PrecomputedLayer& pl = m_hcalEndcapLayerCache[physicalLayer];
        if (!pl.valid) {
          m_algorithm.warning() << "CaloHitCreator::GetEndCapCaloHitProperties: Calo hit has 0 radiation length or "
                                   "interaction length. Not creating a Pandora calo hit."
                                << endmsg;
          throw pandora::StatusCodeException(pandora::STATUS_CODE_INVALID_PARAMETER);
        }
        caloHitParameters.m_hitRegion = pandora::ENDCAP;
        caloHitParameters.m_cellSize0 = pl.cellSize0;
        caloHitParameters.m_cellSize1 = pl.cellSize1;
        caloHitParameters.m_cellThickness = pl.cellThickness;
        caloHitParameters.m_nCellRadiationLengths = pl.nRadLengths;
        caloHitParameters.m_nCellInteractionLengths = pl.nIntLengths;
        absorberCorrection = pl.absorberCorrection;
        caloHitParameters.m_cellNormalVector =
            (hit.getPosition()[2] > 0) ? pandora::CartesianVector(0, 0, 1) : pandora::CartesianVector(0, 0, -1);
      }

      caloHitParameters.m_mipEquivalentEnergy = hit.getEnergy() * m_settings.m_hCalToMip * absorberCorrection;

      if (caloHitParameters.m_mipEquivalentEnergy.Get() < m_settings.m_hCalMipThreshold)
        continue;

      caloHitParameters.m_hadronicEnergy =
          std::min(m_settings.m_hCalToHadGeV * hit.getEnergy(), m_settings.m_maxHCalHitHadronicEnergy);
      caloHitParameters.m_electromagneticEnergy = m_settings.m_hCalToEMGeV * hit.getEnergy();

      PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                              PandoraApi::CaloHit::Create(m_pandora, caloHitParameters))

    } catch (const std::exception& e) {
      m_algorithm.error() << "Exception processing HCAL hit: " << e.what() << endmsg;
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

pandora::StatusCode
DDCaloHitCreator::createMuonCaloHits(const std::vector<edm4hep::CalorimeterHit>& muonCaloHits) const {

  if (muonCaloHits.empty())
    return pandora::STATUS_CODE_SUCCESS;

  const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer>& barrelLayers =
      getExtension((dd4hep::DetType::CALORIMETER | dd4hep::DetType::MUON | dd4hep::DetType::BARREL),
                   (dd4hep::DetType::AUXILIARY | dd4hep::DetType::FORWARD))
          ->layers;
  const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer>& endcapLayers =
      getExtension((dd4hep::DetType::CALORIMETER | dd4hep::DetType::MUON | dd4hep::DetType::ENDCAP),
                   (dd4hep::DetType::AUXILIARY | dd4hep::DetType::FORWARD))
          ->layers;

  if (barrelLayers.empty() || endcapLayers.empty()) {
    m_algorithm.error() << "Layer information missing for MUON!" << endmsg;
    return pandora::STATUS_CODE_FAILURE;
  }

  for (const auto& hit : muonCaloHits) {
    try {
      PandoraApi::CaloHit::Parameters caloHitParameters;
      caloHitParameters.m_hitType = pandora::MUON;
      caloHitParameters.m_layer = static_cast<unsigned int>(m_layerField->value(hit.getCellID()));
      caloHitParameters.m_isInOuterSamplingLayer = true;
      this->getCommonCaloHitProperties(hit, caloHitParameters);

      const float radius =
          std::sqrt(hit.getPosition()[0] * hit.getPosition()[0] + hit.getPosition()[1] * hit.getPosition()[1]);

      const bool isWithinCoil = (radius < m_settings.m_coilOuterR);
      const bool isInBarrelRegion = (std::fabs(hit.getPosition()[2]) < m_settings.m_muonBarrelOuterZ);

      float absorberCorrection = 1.0;

      if (isInBarrelRegion && isWithinCoil) {
        m_algorithm.warning() << "BIG WARNING: CANNOT HANDLE PLUG HITS (no plug in CLIC model), DO NOTHING!" << endmsg;
      } else if (isInBarrelRegion) {
        this->getBarrelCaloHitProperties(hit, barrelLayers, m_settings.m_muonBarrelInnerSymmetry, caloHitParameters,
                                         m_settings.m_muonBarrelNormalVector, absorberCorrection);
      } else {
        this->getEndCapCaloHitProperties(hit, endcapLayers, caloHitParameters, absorberCorrection);
      }

      if (m_settings.m_muonDigitalHits > 0) {
        caloHitParameters.m_isDigital = true;
        caloHitParameters.m_inputEnergy = m_settings.m_muonHitEnergy;
        caloHitParameters.m_hadronicEnergy = m_settings.m_muonHitEnergy;
        caloHitParameters.m_electromagneticEnergy = m_settings.m_muonHitEnergy;
        caloHitParameters.m_mipEquivalentEnergy = 1.0f;
      } else {
        caloHitParameters.m_isDigital = false;
        caloHitParameters.m_inputEnergy = hit.getEnergy();
        caloHitParameters.m_hadronicEnergy = hit.getEnergy();
        caloHitParameters.m_electromagneticEnergy = hit.getEnergy();
        caloHitParameters.m_mipEquivalentEnergy = hit.getEnergy() * m_settings.m_muonToMip;
      }

      PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                              PandoraApi::CaloHit::Create(m_pandora, caloHitParameters))

    } catch (const std::exception& e) {
      m_algorithm.error() << "Exception processing muon hit: " << e.what() << endmsg;
    } catch (...) {
      m_algorithm.error() << "Unknown exception processing muon hit. These can come from algorithms in LC Content."
                          << endmsg;
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

pandora::StatusCode
DDCaloHitCreator::createLCalCaloHits(const std::vector<edm4hep::CalorimeterHit>& inputLCalCaloHits) const {

  if (inputLCalCaloHits.empty())
    return pandora::STATUS_CODE_SUCCESS;

  const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer>& endcapLayers =
      getExtension(dd4hep::DetType::CALORIMETER | dd4hep::DetType::ENDCAP | dd4hep::DetType::ELECTROMAGNETIC |
                       dd4hep::DetType::FORWARD,
                   dd4hep::DetType::AUXILIARY)
          ->layers;

  if (endcapLayers.empty()) {
    m_algorithm.error() << "Layer information missing for LCal!" << endmsg;
    return pandora::STATUS_CODE_FAILURE;
  }

  for (const auto& hit : inputLCalCaloHits) {
    try {
      PandoraApi::CaloHit::Parameters caloHitParameters;
      caloHitParameters.m_hitType = pandora::ECAL;
      caloHitParameters.m_isDigital = false;
      caloHitParameters.m_layer = static_cast<unsigned int>(m_layerField->value(hit.getCellID()));
      caloHitParameters.m_isInOuterSamplingLayer = false;
      this->getCommonCaloHitProperties(hit, caloHitParameters);

      float absorberCorrection = 1.0;
      this->getEndCapCaloHitProperties(hit, endcapLayers, caloHitParameters, absorberCorrection);

      caloHitParameters.m_mipEquivalentEnergy = hit.getEnergy() * m_settings.m_eCalToMip * absorberCorrection;

      if (caloHitParameters.m_mipEquivalentEnergy.Get() < m_settings.m_eCalMipThreshold)
        continue;

      caloHitParameters.m_electromagneticEnergy = m_settings.m_eCalToEMGeV * hit.getEnergy();
      caloHitParameters.m_hadronicEnergy = m_settings.m_eCalToHadGeVEndCap * hit.getEnergy();

      PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                              PandoraApi::CaloHit::Create(m_pandora, caloHitParameters))

    } catch (const std::exception& e) {
      m_algorithm.error() << "Exception processing LCal hit: " << e.what() << endmsg;
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

pandora::StatusCode
DDCaloHitCreator::createLHCalCaloHits(const std::vector<edm4hep::CalorimeterHit>& LHCalCaloHits) const {

  if (LHCalCaloHits.empty())
    return pandora::STATUS_CODE_SUCCESS;

  const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer>& endcapLayers =
      getExtension(dd4hep::DetType::CALORIMETER | dd4hep::DetType::ENDCAP | dd4hep::DetType::HADRONIC |
                       dd4hep::DetType::FORWARD,
                   dd4hep::DetType::AUXILIARY)
          ->layers;

  if (endcapLayers.empty()) {
    m_algorithm.error() << "Layer information missing for LHCal!" << endmsg;
    return pandora::STATUS_CODE_FAILURE;
  }

  for (const auto& hit : LHCalCaloHits) {
    try {
      PandoraApi::CaloHit::Parameters caloHitParameters;
      caloHitParameters.m_hitType = pandora::HCAL;
      caloHitParameters.m_isDigital = false;
      caloHitParameters.m_layer = static_cast<unsigned int>(m_layerField->value(hit.getCellID()));
      caloHitParameters.m_isInOuterSamplingLayer = (this->getNLayersFromEdge(hit) <= m_settings.m_nOuterSamplingLayers);
      this->getCommonCaloHitProperties(hit, caloHitParameters);

      float absorberCorrection = 1.0;
      this->getEndCapCaloHitProperties(hit, endcapLayers, caloHitParameters, absorberCorrection);

      caloHitParameters.m_mipEquivalentEnergy = hit.getEnergy() * m_settings.m_hCalToMip * absorberCorrection;

      if (caloHitParameters.m_mipEquivalentEnergy.Get() < m_settings.m_hCalMipThreshold)
        continue;

      caloHitParameters.m_hadronicEnergy =
          std::min(m_settings.m_hCalToHadGeV * hit.getEnergy(), m_settings.m_maxHCalHitHadronicEnergy);
      caloHitParameters.m_electromagneticEnergy = m_settings.m_hCalToEMGeV * hit.getEnergy();

      PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                              PandoraApi::CaloHit::Create(m_pandora, caloHitParameters))

    } catch (const std::exception& e) {
      m_algorithm.error() << "Exception processing LHCal hit: " << e.what() << endmsg;
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

void DDCaloHitCreator::getCommonCaloHitProperties(const edm4hep::CalorimeterHit& hit,
                                                  PandoraApi::CaloHit::Parameters& caloHitParameters) const {
  const auto position = hit.getPosition();
  const pandora::CartesianVector positionVector(position.x, position.y, position.z);

  caloHitParameters.m_cellGeometry = pandora::RECTANGULAR;
  caloHitParameters.m_positionVector = positionVector;
  caloHitParameters.m_expectedDirection = positionVector.GetUnitVector();
  caloHitParameters.m_pParentAddress = &hit;
  caloHitParameters.m_inputEnergy = hit.getEnergy();
  caloHitParameters.m_time = hit.getTime();
}

//------------------------------------------------------------------------------------------------------------------------------------------

void DDCaloHitCreator::getEndCapCaloHitProperties(
    const edm4hep::CalorimeterHit& hit, const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer>& layers,
    PandoraApi::CaloHit::Parameters& caloHitParameters, float& absorberCorrection) const {
  caloHitParameters.m_hitRegion = pandora::ENDCAP;

  if (!layers.empty()) {
    const int physicalLayer =
        std::min(static_cast<int>(caloHitParameters.m_layer.Get()), static_cast<int>(layers.size() - 1));

    caloHitParameters.m_cellSize0 = layers[physicalLayer].cellSize0 / dd4hep::mm;
    caloHitParameters.m_cellSize1 = layers[physicalLayer].cellSize1 / dd4hep::mm;

    double thickness =
        (layers[physicalLayer].inner_thickness + layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;
    double nRadLengths = layers[physicalLayer].inner_nRadiationLengths;
    double nIntLengths = layers[physicalLayer].inner_nInteractionLengths;
    double layerAbsorberThickness =
        (layers[physicalLayer].inner_thickness - layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;

    if (physicalLayer > 0) {
      thickness +=
          (layers[physicalLayer - 1].outer_thickness - layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;
      nRadLengths += layers[physicalLayer - 1].outer_nRadiationLengths;
      nIntLengths += layers[physicalLayer - 1].outer_nInteractionLengths;
      layerAbsorberThickness +=
          (layers[physicalLayer - 1].outer_thickness - layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;
    }

    caloHitParameters.m_cellThickness = thickness;
    caloHitParameters.m_nCellRadiationLengths = nRadLengths;
    caloHitParameters.m_nCellInteractionLengths = nIntLengths;

    if (caloHitParameters.m_nCellRadiationLengths.Get() < std::numeric_limits<float>::epsilon() ||
        caloHitParameters.m_nCellInteractionLengths.Get() < std::numeric_limits<float>::epsilon()) {
      m_algorithm.warning() << "CaloHitCreator::GetEndCapCaloHitProperties: Calo hit has 0 radiation length or "
                               "interaction length. Not creating a Pandora calo hit."
                            << endmsg;
      throw pandora::StatusCodeException(pandora::STATUS_CODE_INVALID_PARAMETER);
    }

    absorberCorrection = 1.0;
    for (size_t i = 0; i < layers.size(); ++i) {
      float absorberThickness = (layers[i].inner_thickness - layers[i].sensitive_thickness / 2.0) / dd4hep::mm;
      if (i > 0) {
        absorberThickness += (layers[i - 1].outer_thickness - layers[i - 1].sensitive_thickness / 2.0) / dd4hep::mm;
      }
      if (absorberThickness < std::numeric_limits<float>::epsilon()) {
        continue;
      }
      if (layerAbsorberThickness > std::numeric_limits<float>::epsilon()) {
        absorberCorrection = absorberThickness / layerAbsorberThickness;
      }
      break;
    }
  }

  caloHitParameters.m_cellNormalVector =
      (hit.getPosition()[2] > 0) ? pandora::CartesianVector(0, 0, 1) : pandora::CartesianVector(0, 0, -1);
}

//------------------------------------------------------------------------------------------------------------------------------------------

void DDCaloHitCreator::getBarrelCaloHitProperties(
    const edm4hep::CalorimeterHit& hit, const std::vector<dd4hep::rec::LayeredCalorimeterStruct::Layer>& layers,
    unsigned int barrelSymmetryOrder, PandoraApi::CaloHit::Parameters& caloHitParameters,
    const std::vector<float>& normalVector, float& absorberCorrection) const {
  caloHitParameters.m_hitRegion = pandora::BARREL;

  if (!layers.empty()) {
    const int physicalLayer =
        std::min(static_cast<int>(caloHitParameters.m_layer.Get()), static_cast<int>(layers.size() - 1));
    caloHitParameters.m_cellSize0 = layers[physicalLayer].cellSize0 / dd4hep::mm;
    caloHitParameters.m_cellSize1 = layers[physicalLayer].cellSize1 / dd4hep::mm;

    double thickness =
        (layers[physicalLayer].inner_thickness + layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;
    double nRadLengths = layers[physicalLayer].inner_nRadiationLengths;
    double nIntLengths = layers[physicalLayer].inner_nInteractionLengths;
    double layerAbsorberThickness =
        (layers[physicalLayer].inner_thickness - layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;

    if (physicalLayer > 0) {
      thickness +=
          (layers[physicalLayer - 1].outer_thickness - layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;
      nRadLengths += layers[physicalLayer - 1].outer_nRadiationLengths;
      nIntLengths += layers[physicalLayer - 1].outer_nInteractionLengths;
      layerAbsorberThickness +=
          (layers[physicalLayer - 1].outer_thickness - layers[physicalLayer].sensitive_thickness / 2.0) / dd4hep::mm;
    }

    caloHitParameters.m_cellThickness = thickness;
    caloHitParameters.m_nCellRadiationLengths = nRadLengths;
    caloHitParameters.m_nCellInteractionLengths = nIntLengths;

    if (caloHitParameters.m_nCellRadiationLengths.Get() < std::numeric_limits<float>::epsilon() ||
        caloHitParameters.m_nCellInteractionLengths.Get() < std::numeric_limits<float>::epsilon()) {
      m_algorithm.warning()
          << "CaloHitCreator::getBarrelCaloHitProperties: Calo hit has 0 radiation or interaction length." << endmsg;
      throw pandora::StatusCodeException(pandora::STATUS_CODE_INVALID_PARAMETER);
    }

    absorberCorrection = 1.0;
    for (unsigned int i = 0, iMax = layers.size(); i < iMax; ++i) {
      float absorberThickness = (layers[i].inner_thickness - layers[i].sensitive_thickness / 2.0) / dd4hep::mm;
      if (i > 0)
        absorberThickness += (layers[i - 1].outer_thickness - layers[i - 1].sensitive_thickness / 2.0) / dd4hep::mm;
      if (absorberThickness < std::numeric_limits<float>::epsilon())
        continue;
      if (layerAbsorberThickness > std::numeric_limits<float>::epsilon())
        absorberCorrection = absorberThickness / layerAbsorberThickness;
      break;
    }
  }

  if (barrelSymmetryOrder > 2) {
    const auto cellID = hit.getCellID();
    if (cellID != 0) {
      const uint64_t subdetTag = (&normalVector == &m_settings.m_eCalBarrelNormalVector)
                                     ? 1ULL
                                     : ((&normalVector == &m_settings.m_hCalBarrelNormalVector) ? 2ULL : 0ULL);
      const bool debugOn = m_algorithm.msgLevel(MSG::DEBUG);
      const uint64_t cacheKey = (subdetTag << 32) | static_cast<uint32_t>(cellID);

      if (subdetTag != 0ULL && !debugOn) {
        const auto it = m_barrelNormalCache.find(cacheKey);
        if (it != m_barrelNormalCache.end()) {
          caloHitParameters.m_cellNormalVector = it->second;
          return;
        }
      }

      auto staveDetElement = m_volumeManager.lookupDetElement(cellID);
      dd4hep::Position local1(0.0, 0.0, 0.0);
      dd4hep::Position local2(normalVector[0], normalVector[1], normalVector[2]);
      dd4hep::Position global1(0.0, 0.0, 0.0);
      dd4hep::Position global2(0.0, 0.0, 0.0);
      staveDetElement.nominal().localToWorld(local1, global1);
      staveDetElement.nominal().localToWorld(local2, global2);
      dd4hep::Position normal(global2 - global1);

      if (debugOn) {
        m_algorithm.debug() << "DetElement: " << staveDetElement.name()
                            << " Parent: " << staveDetElement.parent().name()
                            << " Grandparent: " << staveDetElement.parent().parent().name() << " CellID: " << cellID
                            << " PhiLoc: " << atan2(global1.y(), global1.x()) * 180 / M_PI
                            << " PhiNor: " << atan2(normal.y(), normal.x()) * 180 / M_PI
                            << " Normal Vector: " << normal.x() << " " << normal.y() << " " << normal.z() << endmsg;
      }

      pandora::CartesianVector normVec(normal.x(), normal.y(), normal.z());
      caloHitParameters.m_cellNormalVector = normVec;
      if (subdetTag != 0ULL && (static_cast<uint64_t>(staveDetElement.volumeID()) & ~0xFFFFFFFFULL) == 0ULL) {
        m_barrelNormalCache.emplace(cacheKey, normVec);
      }
    } else {
      const double phi = atan2(hit.getPosition()[1], hit.getPosition()[0]);
      m_algorithm.warning() << "Hit does not have any cellIDs set, using phi-direction for normal vector "
                            << " Phi: " << phi * 180 / M_PI << endmsg;
      caloHitParameters.m_cellNormalVector = pandora::CartesianVector(std::cos(phi), std::sin(phi), 0.0);
    }
  } else {
    const double phi = atan2(hit.getPosition()[1], hit.getPosition()[0]);
    caloHitParameters.m_cellNormalVector = pandora::CartesianVector(std::cos(phi), std::sin(phi), 0);
  }
}

//------------------------------------------------------------------------------------------------------------------------------------------

int DDCaloHitCreator::getNLayersFromEdge(const edm4hep::CalorimeterHit& hit) const {
  const auto& pos = hit.getPosition();
  auto maxRadiusCached = [&](const std::vector<std::pair<float, float>>& csVec, unsigned int sym, float phi0) -> float {
    if (sym <= 2) {
      return std::sqrt((pos[0] * pos[0]) + (pos[1] * pos[1]));
    }
    if (!csVec.empty()) {
      float maximumRadius = 0.f;
      for (const auto& cs : csVec) {
        const float radius = pos[0] * cs.first + pos[1] * cs.second;
        if (radius > maximumRadius) {
          maximumRadius = radius;
        }
      }
      return maximumRadius;
    }
    return this->getMaximumRadius(hit, sym, phi0);
  };

  const float barrelMaximumRadius =
      maxRadiusCached(m_hcalBarrelOuterCosSin, m_settings.m_hCalBarrelOuterSymmetry, m_settings.m_hCalBarrelOuterPhi0);
  const float endCapMaximumRadius =
      maxRadiusCached(m_hcalEndcapInnerCosSin, static_cast<unsigned int>(m_settings.m_hCalEndCapInnerSymmetryOrder),
                      m_settings.m_hCalEndCapInnerPhiCoordinate);
  const float caloHitAbsZ = std::fabs(pos[2]);

  float radialDistanceToEdge = std::numeric_limits<float>::max();

  if (caloHitAbsZ < m_settings.m_eCalBarrelOuterZ) {
    radialDistanceToEdge = (m_settings.m_hCalBarrelOuterR - barrelMaximumRadius) / m_hCalBarrelLayerThickness;
  } else {
    radialDistanceToEdge = (m_settings.m_hCalEndCapOuterR - endCapMaximumRadius) / m_hCalEndCapLayerThickness;
  }

  float rearDistanceToEdge = std::numeric_limits<float>::max();

  if (caloHitAbsZ >= m_settings.m_eCalBarrelOuterZ) {
    rearDistanceToEdge = (m_settings.m_hCalEndCapOuterZ - caloHitAbsZ) / m_hCalEndCapLayerThickness;
  } else {
    const float rearDistance = (m_settings.m_eCalBarrelOuterZ - caloHitAbsZ) / m_hCalBarrelLayerThickness;

    if (rearDistance < m_settings.m_layersFromEdgeMaxRearDistance) {
      const float overlapDistance = (m_settings.m_hCalEndCapOuterR - endCapMaximumRadius) / m_hCalEndCapLayerThickness;
      rearDistanceToEdge = std::max(rearDistance, overlapDistance);
    }
  }

  return static_cast<int>(std::min(radialDistanceToEdge, rearDistanceToEdge));
}

//------------------------------------------------------------------------------------------------------------------------------------------

float DDCaloHitCreator::getMaximumRadius(const edm4hep::CalorimeterHit& pCaloHit, const unsigned int symmetryOrder,
                                         const float phi0) const {
  const auto& pCaloHitPosition(pCaloHit.getPosition());

  if (symmetryOrder <= 2)
    return std::sqrt((pCaloHitPosition[0] * pCaloHitPosition[0]) + (pCaloHitPosition[1] * pCaloHitPosition[1]));

  float maximumRadius = 0.f;
  const float twoPi = 2.f * M_PI;

  for (unsigned int i = 0; i < symmetryOrder; ++i) {
    const float phi = phi0 + i * twoPi / static_cast<float>(symmetryOrder);
    float radius = pCaloHitPosition[0] * std::cos(phi) + pCaloHitPosition[1] * std::sin(phi);

    if (radius > maximumRadius)
      maximumRadius = radius;
  }

  return maximumRadius;
}

//------------------------------------------------------------------------------------------------------------------------------------------
//------------------------------------------------------------------------------------------------------------------------------------------

DDCaloHitCreator::Settings::Settings()
    : m_eCalCaloHitCollections(StringVector()), m_hCalCaloHitCollections(StringVector()),
      m_lCalCaloHitCollections(StringVector()), m_lHCalCaloHitCollections(StringVector()),
      m_muonCaloHitCollections(StringVector()), m_eCalToMip(1.f), m_hCalToMip(1.f), m_muonToMip(1.f),
      m_eCalMipThreshold(0.f), m_hCalMipThreshold(0.f), m_muonMipThreshold(0.f), m_eCalToEMGeV(1.f),
      m_eCalToHadGeVBarrel(1.f), m_eCalToHadGeVEndCap(1.f), m_hCalToEMGeV(1.f), m_hCalToHadGeV(1.f),
      m_muonDigitalHits(1), m_muonHitEnergy(0.5f), m_maxHCalHitHadronicEnergy(10000.f), m_nOuterSamplingLayers(3),
      m_layersFromEdgeMaxRearDistance(250.f), m_hCalEndCapInnerSymmetryOrder(4), m_hCalEndCapInnerPhiCoordinate(0.f),
      m_stripSplittingOn(0), m_useEcalScLayers(0), m_eCalSiToMip(1.f), m_eCalScToMip(1.f), m_eCalSiMipThreshold(0.f),
      m_eCalScMipThreshold(0.f), m_eCalSiToEMGeV(1.f), m_eCalScToEMGeV(1.f), m_eCalSiToHadGeVBarrel(1.f),
      m_eCalScToHadGeVBarrel(1.f), m_eCalSiToHadGeVEndCap(1.f), m_eCalScToHadGeVEndCap(1.f), m_eCalBarrelOuterZ(0.f),
      m_hCalBarrelOuterZ(0.f), m_muonBarrelOuterZ(0.f), m_coilOuterR(0.f), m_eCalBarrelInnerPhi0(0.f),
      m_eCalBarrelInnerSymmetry(0.f), m_hCalBarrelInnerPhi0(0.f), m_hCalBarrelInnerSymmetry(0.f),
      m_muonBarrelInnerPhi0(0.f), m_muonBarrelInnerSymmetry(0.f), m_hCalEndCapOuterR(0.f), m_hCalEndCapOuterZ(0.f),
      m_hCalBarrelOuterR(0.f), m_hCalBarrelOuterPhi0(0.f), m_hCalBarrelOuterSymmetry(0.f), m_useSystemId(false),
      m_ecalBarrelSystemId(-1), m_hcalBarrelSystemId(-1), m_eCalBarrelNormalVector({0.0, 0.0, 1.0}),
      m_hCalBarrelNormalVector({0.0, 0.0, 1.0}), m_muonBarrelNormalVector({0.0, 0.0, 1.0}) {}

const CalorimeterHitVector& DDCaloHitCreator::GetCalorimeterHitVector() const { return m_calorimeterHitVector; }

const edm4hep::CalorimeterHit* DDCaloHitCreator::GetCalorimeterHit(const void* address) const {
  return static_cast<const edm4hep::CalorimeterHit*>(address);
}
