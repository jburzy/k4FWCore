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
#include <cstddef>
#include <cstdint>
#include <random>
#include <unordered_map>

DECLARE_COMPONENT(OverlayDigitized)

namespace {
// Writes the links of the signal hits again, pointing to the merged hits. sigToOut gives the
// position of each signal hit in the merged collection, or -1 if the hit and its links were dropped.
template <typename LinkCollection, typename HitCollection>
void repointLinks(const LinkCollection& links, std::uint32_t signalID, const std::vector<std::ptrdiff_t>& sigToOut,
                  const HitCollection& merged, LinkCollection& out) {
  for (const auto& link : links) {
    const auto from = link.getFrom().getObjectID();
    if (from.collectionID != signalID || sigToOut[from.index] < 0) {
      continue;
    }
    auto newLink = out.create();
    newLink.setFrom(merged[sigToOut[from.index]]);
    newLink.setTo(link.getTo());
    newLink.setWeight(link.getWeight());
  }
}
} // namespace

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

  const auto trkIn = inputLocations("TrackerHits");
  const auto caloIn = inputLocations("CaloHits");
  m_bkgTrackerNames = m_bkgTrackerHits.empty() ? trkIn : m_bkgTrackerHits.value();
  m_bkgCaloNames = m_bkgCaloHits.empty() ? caloIn : m_bkgCaloHits.value();
  if (inputLocations("TrackerLinks").size() != trkIn.size() ||
      outputLocations("OutputTrackerHits").size() != trkIn.size() ||
      outputLocations("OutputTrackerLinks").size() != trkIn.size() || m_bkgTrackerNames.size() != trkIn.size()) {
    error() << "TrackerHits, TrackerLinks, OutputTrackerHits, OutputTrackerLinks and BackgroundTrackerHits must have "
               "the same length"
            << endmsg;
    return StatusCode::FAILURE;
  }
  if (inputLocations("CaloLinks").size() != caloIn.size() ||
      outputLocations("OutputCaloHits").size() != caloIn.size() ||
      outputLocations("OutputCaloLinks").size() != caloIn.size() || m_bkgCaloNames.size() != caloIn.size() ||
      m_thresholds.size() != caloIn.size()) {
    error() << "CaloHits, CaloLinks, OutputCaloHits, OutputCaloLinks, BackgroundCaloHits and CaloThresholds must "
               "have the same length"
            << endmsg;
    return StatusCode::FAILURE;
  }

  // Each group is read as a single stream, by entry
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
    copyCellIDMetadata(this, trkIn, outputLocations("OutputTrackerHits"));
    copyCellIDMetadata(this, caloIn, outputLocations("OutputCaloHits"));
  }
  return StatusCode::SUCCESS;
}

digiRetType
OverlayDigitized::operator()(const edm4hep::EventHeaderCollection& headers,
                             const std::vector<const edm4hep::TrackerHitPlaneCollection*>& trackerHits,
                             const std::vector<const edm4hep::TrackerHitSimTrackerHitLinkCollection*>& trackerLinks,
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

  // The tracker hits are the signal hits followed by the background hits
  std::vector<edm4hep::TrackerHitPlaneCollection> outTrk;
  std::vector<edm4hep::TrackerHitSimTrackerHitLinkCollection> outTrkLinks;
  for (size_t i = 0; i < trackerHits.size(); ++i) {
    const auto& sig = *trackerHits[i];
    auto& out = outTrk.emplace_back();
    std::vector<std::ptrdiff_t> sigToOut(sig.size());
    for (size_t k = 0; k < sig.size(); ++k) {
      sigToOut[k] = out.size();
      out.push_back(sig[k].clone());
    }
    for (const auto& frame : frames) {
      for (const auto& hit : frame.get<edm4hep::TrackerHitPlaneCollection>(m_bkgTrackerNames[i])) {
        out.push_back(hit.clone());
      }
    }
    repointLinks(*trackerLinks[i], sig.getID(), sigToOut, out, outTrkLinks.emplace_back());
    debug() << inputLocations("TrackerHits")[i] << ": " << sig.size() << " signal and " << out.size() - sig.size()
            << " background hits" << endmsg;
  }

  // The calorimeter hits are combined by cellID, then the threshold is applied
  std::vector<edm4hep::CalorimeterHitCollection> outCalo;
  std::vector<edm4hep::CaloHitSimCaloHitLinkCollection> outCaloLinks;
  for (size_t i = 0; i < caloHits.size(); ++i) {
    const auto& sig = *caloHits[i];
    std::vector<edm4hep::MutableCalorimeterHit> merged;
    std::unordered_map<std::uint64_t, std::size_t> byCell;
    for (const auto& hit : sig) {
      byCell.emplace(hit.getCellID(), merged.size());
      merged.push_back(hit.clone());
    }
    std::size_t nShared = 0;
    for (const auto& frame : frames) {
      for (const auto& hit : frame.get<edm4hep::CalorimeterHitCollection>(m_bkgCaloNames[i])) {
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
    // The signal hits come first in merged
    mergedToOut.resize(sig.size());
    repointLinks(*caloLinks[i], sig.getID(), mergedToOut, out, outCaloLinks.emplace_back());
    debug() << inputLocations("CaloHits")[i] << ": " << sig.size() << " signal hits, " << merged.size() - sig.size()
            << " background-only cells, " << nShared << " shared cells, " << out.size() << " above threshold "
            << threshold << endmsg;
  }
  return std::make_tuple(std::move(outTrk), std::move(outTrkLinks), std::move(outCalo), std::move(outCaloLinks));
}
