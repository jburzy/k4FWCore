/*
 * Copyright (c) 2014-2024 Key4hep-Project.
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
#include "OverlayDigitized.h"

#include <GaudiKernel/MsgStream.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <unordered_map>

DECLARE_COMPONENT(OverlayDigitized)

StatusCode OverlayDigitized::initialize() {
  m_uidSvc = service<IUniqueIDGenSvc>("UniqueIDGenSvc", true);
  if (!m_uidSvc) {
    error() << "Unable to get UniqueIDGenSvc" << endmsg;
    return StatusCode::FAILURE;
  }

  const auto& inputFiles = m_inputFileNames.value();
  if (const auto empty = firstEmptyGroup(inputFiles)) {
    error() << "Background group " << *empty << " contains no files" << endmsg;
    return StatusCode::FAILURE;
  }
  const auto caloIn = inputLocations("CaloHits");
  if (inputLocations("CaloLinks").size() != caloIn.size() ||
      outputLocations("OutputCaloHits").size() != caloIn.size() ||
      outputLocations("OutputCaloLinks").size() != caloIn.size() || m_bkgCaloHits.size() != caloIn.size() ||
      m_thresholds.size() != caloIn.size()) {
    error() << "CaloHits, CaloLinks, OutputCaloHits, OutputCaloLinks, BackgroundCaloHits and CaloThresholds must "
               "have the same length"
            << endmsg;
    return StatusCode::FAILURE;
  }
  if (m_bkgTrackerHits.size() != outputLocations("OutputBackgroundTrackerHits").size()) {
    error() << "BackgroundTrackerHits and OutputBackgroundTrackerHits must have the same length" << endmsg;
    return StatusCode::FAILURE;
  }

  // Sequential mode: each group is one stream, read by entry
  m_bkgEvents = std::make_unique<EventHolder>(inputFiles, false, true, name());
  for (size_t group = 0; group < m_bkgEvents->size(); ++group) {
    if (m_bkgEvents->numberOfEvents(group) == 0) {
      error() << "Background group " << group << " contains no events" << endmsg;
      return StatusCode::FAILURE;
    }
    info() << "Background group " << group << ": " << m_bkgEvents->numberOfEvents(group) << " presampled events"
           << endmsg;
  }

  if (m_copyCellIDMetadata) {
    copyCellIDMetadata(this, caloIn, outputLocations("OutputCaloHits"));
    copyCellIDMetadata(this, m_trackerCellIDFrom.value(), outputLocations("OutputBackgroundTrackerHits"));
  }
  return StatusCode::SUCCESS;
}

digiRetType
OverlayDigitized::operator()(const edm4hep::EventHeaderCollection& headers,
                             const std::vector<const edm4hep::CalorimeterHitCollection*>& caloHits,
                             const std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*>& caloLinks) const {
  const auto evt = headers[0].getEventNumber();
  const auto run = headers[0].getRunNumber();
  auto rng = std::mt19937_64(m_uidSvc->getUniqueID(evt, run, this->name()));

  std::vector<podio::Frame> frames;
  for (size_t group = 0; group < m_bkgEvents->size(); ++group) {
    const auto nEvents = m_bkgEvents->numberOfEvents(group);
    const size_t entry = m_useEventNumber ? static_cast<size_t>(evt) % nEvents
                                          : std::uniform_int_distribution<size_t>(0, nEvents - 1)(rng);
    debug() << "Event " << evt << " run " << run << ": overlaying entry " << entry << " of group " << group << endmsg;
    frames.push_back(m_bkgEvents->getEntry(group, entry));
  }

  std::vector<edm4hep::TrackerHitPlaneCollection> outTrk;
  for (const auto& name : m_bkgTrackerHits.value()) {
    auto& out = outTrk.emplace_back();
    for (const auto& frame : frames) {
      for (const auto& hit : frame.get<edm4hep::TrackerHitPlaneCollection>(name)) {
        out.push_back(hit.clone());
      }
    }
  }

  std::vector<edm4hep::CalorimeterHitCollection> outCalo;
  std::vector<edm4hep::CaloHitSimCaloHitLinkCollection> outLinks;
  for (size_t i = 0; i < caloHits.size(); ++i) {
    const auto& sig = *caloHits[i];

    std::vector<edm4hep::MutableCalorimeterHit> merged;
    std::unordered_map<std::uint64_t, std::size_t> byCell;
    std::vector<std::size_t> sigToMerged(sig.size());
    for (size_t k = 0; k < sig.size(); ++k) {
      sigToMerged[k] = merged.size();
      byCell.emplace(sig[k].getCellID(), merged.size());
      merged.push_back(sig[k].clone());
    }
    std::size_t nShared = 0;
    for (const auto& frame : frames) {
      for (const auto& hit : frame.get<edm4hep::CalorimeterHitCollection>(m_bkgCaloHits.value()[i])) {
        if (auto it = byCell.find(hit.getCellID()); it != byCell.end()) {
          auto& m = merged[it->second];
          m.setEnergy(m.getEnergy() + hit.getEnergy());
          m.setEnergyError(std::hypot(m.getEnergyError(), hit.getEnergyError()));
          m.setTime(std::min(m.getTime(), hit.getTime()));
          ++nShared;
        } else {
          byCell.emplace(hit.getCellID(), merged.size());
          merged.push_back(hit.clone());
        }
      }
    }

    const float threshold = m_thresholds.value()[i];
    auto& out = outCalo.emplace_back();
    std::vector<std::ptrdiff_t> mergedToOut(merged.size(), -1);
    for (size_t k = 0; k < merged.size(); ++k) {
      if (merged[k].getEnergy() > threshold) {
        mergedToOut[k] = out.size();
        out.push_back(merged[k]);
      }
    }

    auto& links = outLinks.emplace_back();
    const auto sigID = sig.getID();
    for (const auto& link : *caloLinks[i]) {
      const auto from = link.getFrom().getObjectID();
      if (from.collectionID != sigID) {
        continue;
      }
      const auto o = mergedToOut[sigToMerged[from.index]];
      if (o < 0) {
        continue;
      }
      auto newLink = links.create();
      newLink.setFrom(out[o]);
      newLink.setTo(link.getTo());
      newLink.setWeight(link.getWeight());
    }
    debug() << inputLocations("CaloHits")[i] << ": " << sig.size() << " signal hits, " << merged.size() - sig.size()
            << " background-only cells, " << nShared << " shared cells, " << out.size() << " above threshold "
            << threshold << endmsg;
  }
  return std::make_tuple(std::move(outTrk), std::move(outCalo), std::move(outLinks));
}
