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

#include "DDMCParticleCreator.h"

#include <Api/PandoraApi.h>
#include <Objects/Helix.h>

#include <edm4hep/CaloHitContribution.h>
#include <edm4hep/CaloHitMCParticleLinkCollection.h>
#include <edm4hep/MCParticle.h>
#include <edm4hep/SimCalorimeterHit.h>
#include <edm4hep/SimTrackerHit.h>
#include <edm4hep/Track.h>
#include <edm4hep/TrackMCParticleLinkCollection.h>

#include <cmath>
#include <limits>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// forward declarations. See in DDPandoraPFANewProcessor.cc
double getFieldFromCompact();

namespace {
uint64_t getObjectKey(const podio::ObjectID& objectID) {
  return (static_cast<uint64_t>(objectID.collectionID) << 32) | static_cast<uint32_t>(objectID.index);
}

const void* getObjectAddress(const podio::ObjectID& objectID) {
  return reinterpret_cast<const void*>(getObjectKey(objectID));
}
} // namespace

DDMCParticleCreator::DDMCParticleCreator(const Settings& settings, pandora::Pandora& pandora,
                                         const Gaudi::Algorithm* algorithm)
    : m_settings(settings), m_pandora(pandora), m_bField(getFieldFromCompact()), m_algorithm(*algorithm) {}

pandora::StatusCode
DDMCParticleCreator::CreateMCParticles(const MCPCollectionVector& mcParticleCollections) const {

  for (const auto* mcParticleCollection : mcParticleCollections) {
    if (mcParticleCollection == nullptr) {
      continue;
    }

    for (const auto& mcParticle : *mcParticleCollection) {
      PandoraApi::MCParticle::Parameters mcParticleParameters;
      mcParticleParameters.m_energy = mcParticle.getEnergy();
      mcParticleParameters.m_particleId = mcParticle.getPDG();
      mcParticleParameters.m_mcParticleType = pandora::MC_3D;
      mcParticleParameters.m_pParentAddress = getObjectAddress(mcParticle.getObjectID());
      mcParticleParameters.m_momentum =
          pandora::CartesianVector(mcParticle.getMomentum().x, mcParticle.getMomentum().y, mcParticle.getMomentum().z);
      mcParticleParameters.m_vertex =
          pandora::CartesianVector(mcParticle.getVertex().x, mcParticle.getVertex().y, mcParticle.getVertex().z);
      mcParticleParameters.m_endpoint =
          pandora::CartesianVector(mcParticle.getEndpoint().x, mcParticle.getEndpoint().y, mcParticle.getEndpoint().z);

      PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                              PandoraApi::MCParticle::Create(m_pandora, mcParticleParameters))

      // Create parent-daughter relationships
      for (const auto& daughter : mcParticle.getDaughters()) {
        PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                                PandoraApi::SetMCParentDaughterRelationship(
                                    m_pandora, getObjectAddress(mcParticle.getObjectID()),
                                    getObjectAddress(daughter.getObjectID())))
      }
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

pandora::StatusCode
DDMCParticleCreator::CreateTrackToMCParticleRelationships(const TrackMCLinkCollectionVector& trackRelCollections,
                                                          const TrackVector& trackVector) const {
  for (const auto& trackRelCollection : trackRelCollections) {
    for (const auto& pTrack : trackVector) {
      try {
        // Get reconstructed momentum at dca
        const auto& trackState = pTrack.getTrackStates(0);
        const pandora::Helix helixFit(trackState.phi, trackState.D0, trackState.Z0, trackState.omega,
                                      trackState.tanLambda, m_bField);
        const float recoMomentum = helixFit.GetMomentum().GetMagnitude();

        // APS: I am not sure why we chose the best MCParticle per trackRelationCollection, but this was like this from
        // the start, and we only have one track collection, so it doesn't matter...

        // Use momentum magnitude to identify best MC particle
        const edm4hep::MCParticle* pBestMCParticle = nullptr;
        float bestDeltaMomentum = std::numeric_limits<float>::max();

        for (const auto&& trackMCRel : *trackRelCollection) {
          // if the track relation does not match the track, continue
          const auto& linkedTrack = trackMCRel.get<edm4hep::Track>();
          if (linkedTrack.getObjectID().collectionID != pTrack.getObjectID().collectionID ||
              linkedTrack.getObjectID().index != pTrack.getObjectID().index)
            continue;

          auto const& mcParticle = trackMCRel.get<edm4hep::MCParticle>();

          const float trueMomentum = pandora::CartesianVector(mcParticle.getMomentum()[0], mcParticle.getMomentum()[1],
                                                              mcParticle.getMomentum()[2])
                                         .GetMagnitude();
          const float deltaMomentum = std::fabs(recoMomentum - trueMomentum);

          if (deltaMomentum < bestDeltaMomentum) {
            pBestMCParticle = &mcParticle;
            bestDeltaMomentum = deltaMomentum;
          }
        }

        if (pBestMCParticle == nullptr) {
          m_algorithm.warning() << "No suitable MC particle found for track association." << endmsg;
          continue;
        }

        PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                                PandoraApi::SetTrackToMCParticleRelationship(
                                    m_pandora,
                                    reinterpret_cast<const void*>(
                                        (static_cast<uint64_t>(pTrack.getObjectID().collectionID) << 32) |
                                        static_cast<uint32_t>(pTrack.getObjectID().index)),
                                    getObjectAddress(pBestMCParticle->getObjectID())))

      } catch (const pandora::StatusCodeException& statusCodeException) {
        m_algorithm.error() << "Failed to extract track to MC particle relationship: " << statusCodeException.ToString()
                            << endmsg;
      } catch (const std::exception& exception) {
        m_algorithm.warning() << "Exception encountered: " << exception.what() << endmsg;
      }
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

pandora::StatusCode DDMCParticleCreator::CreateCaloHitToMCParticleRelationships(
    const CaloHitSimCaloHitLinkCollectionVector& caloRelCollections,
    const std::map<std::string, std::vector<edm4hep::CalorimeterHit>>& eCalHitsMap, const HitVector& hCalHits,
    const HitVector& muonHits, const HitVector& lCalHits, const HitVector& lhCalHits) const {
  // Keyed by the MCParticle handle (podio orders handles by object). Keying by `&ipa` took the
  // address of a per-iteration temporary, so different particles shared a key and the stored
  // pointer dangled.
  using MCParticleToEnergyWeightMap = std::map<edm4hep::MCParticle, float>;
  MCParticleToEnergyWeightMap mcParticleToEnergyWeightMap;
  std::vector<const edm4hep::CalorimeterHit*> calorimeterHitVector;

  for (const auto& [_, hits] : eCalHitsMap) {
    for (const auto& hit : hits) {
      calorimeterHitVector.push_back(&hit);
    }
  }
  for (const auto& hit : hCalHits) {
    calorimeterHitVector.push_back(&hit);
  }
  for (const auto& hit : muonHits) {
    calorimeterHitVector.push_back(&hit);
  }
  for (const auto& hit : lCalHits) {
    calorimeterHitVector.push_back(&hit);
  }
  for (const auto& hit : lhCalHits) {
    calorimeterHitVector.push_back(&hit);
  }

  // O(N+M) truth linking. The original code linear-scanned the ENTIRE link collection for EVERY
  // selected calo hit (O(N*M)); at <mu>=200 (N,M ~ 1e5 calo hits/links) that is ~1e10 ops and was the
  // single dominant cost — >1.5 h/event, killing the reco before Pandora even ran. Instead build an
  // O(1) set of the selected hit keys once, then iterate each link collection ONCE and test membership.
  // (The CaloHit<->SimCaloHit digi link is 1:1 per hit, so iterating links covers every selected hit.)
  // Hits are identified by object (std::hash<CalorimeterHit> hashes the underlying object), and the
  // Pandora parent address is the address of the hit handle in the shared input vectors, exactly as
  // DDCaloHitCreator sets it. collectionID/index keys are not unique for the in-job digi collections.
  std::unordered_map<edm4hep::CalorimeterHit, const void*> hitParentAddress;
  hitParentAddress.reserve(calorimeterHitVector.size() * 2);
  for (const auto* caloHit : calorimeterHitVector) {
    hitParentAddress.emplace(*caloHit, static_cast<const void*>(caloHit));
  }

  for (const auto& hitRelCollection : caloRelCollections) {
    for (const auto&& caloHitLink : *hitRelCollection) {
      try {
        const auto& linkedCaloHit = caloHitLink.get<edm4hep::CalorimeterHit>();
        const auto found = hitParentAddress.find(linkedCaloHit);
        if (found == hitParentAddress.end())
          continue;

        mcParticleToEnergyWeightMap.clear();
        const auto& simHit = caloHitLink.get<edm4hep::SimCalorimeterHit>();
        for (const auto& conb : simHit.getContributions()) {
          mcParticleToEnergyWeightMap[conb.getParticle()] += conb.getEnergy();
        }

        for (const auto& mcPToE : mcParticleToEnergyWeightMap) {
          PANDORA_THROW_RESULT_IF(
              pandora::STATUS_CODE_SUCCESS, !=,
              PandoraApi::SetCaloHitToMCParticleRelationship(
                  m_pandora, found->second,
                  getObjectAddress(mcPToE.first.getObjectID()), mcPToE.second))
        }
      } catch (const std::exception& exception) {
        m_algorithm.debug() << "Failed to extract calo hit to mc particle relationships collection: "
                            << exception.what() << endmsg;
      }
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

DDMCParticleCreator::Settings::Settings()
    : m_mcParticleCollections(StringVector()), m_caloHitRelationCollections(StringVector()),
      m_trackRelationCollections(StringVector()) {}
