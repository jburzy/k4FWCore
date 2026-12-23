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
#include <numeric>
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

// Writes the signal hits followed by the background hits of every frame, and the links of
// the signal hits pointing to their copies
template <typename HitCollection>
void mergeTrackerHits(const HitCollection& signal, const edm4hep::TrackerHitSimTrackerHitLinkCollection& links,
                      const std::vector<podio::Frame>& frames, const std::string& background, HitCollection& out,
                      edm4hep::TrackerHitSimTrackerHitLinkCollection& outLinks) {
  std::vector<std::ptrdiff_t> sigToOut(signal.size());
  for (size_t k = 0; k < signal.size(); ++k) {
    sigToOut[k] = out.size();
    out.push_back(signal[k].clone());
  }
  for (const auto& frame : frames) {
    for (const auto& hit : frame.get<HitCollection>(background)) {
      out.push_back(hit.clone());
    }
  }
  repointLinks(links, signal.getID(), sigToOut, out, outLinks);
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
  const auto trk3DIn = inputLocations("TrackerHits3D");
  m_bkgTracker3DNames = m_bkgTrackerHits3D.empty() ? trk3DIn : m_bkgTrackerHits3D.value();
  if (inputLocations("TrackerLinks3D").size() != trk3DIn.size() ||
      outputLocations("OutputTrackerHits3D").size() != trk3DIn.size() ||
      outputLocations("OutputTrackerLinks3D").size() != trk3DIn.size() ||
      m_bkgTracker3DNames.size() != trk3DIn.size()) {
    error() << "TrackerHits3D, TrackerLinks3D, OutputTrackerHits3D, OutputTrackerLinks3D and BackgroundTrackerHits3D "
               "must have the same length"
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

  m_bkgEvents =
      std::make_unique<EventHolder>(inputFiles, m_randomMix.value(), m_allowReusingBackgroundFiles.value(), name());

  // As in OverlayTiming, the event counts are only known upfront in sequential mode
  if (!m_randomMix) {
    for (size_t group = 0; group < m_bkgEvents->size(); ++group) {
      const auto nEvents = m_bkgEvents->m_totalNumberOfEvents[group].front();
      if (nEvents == 0) {
        std::string err =
            "No events found in background group " + std::to_string(group) + ", none of its files has any:";
        for (const auto& file : m_bkgEvents->m_fileNames[group]) {
          err += " " + file;
        }
        error() << err << endmsg;
        return StatusCode::FAILURE;
      }
      if (m_startWithBackgroundEvent >= static_cast<int>(nEvents)) {
        error() << "StartBackgroundEventIndex (" << m_startWithBackgroundEvent.value()
                << ") is not smaller than the number of events (" << nEvents << ") in background group " << group
                << endmsg;
        return StatusCode::FAILURE;
      }
    }
  }
  if (m_startWithBackgroundEvent >= 0) {
    info() << "Starting every background group at event " << m_startWithBackgroundEvent << endmsg;
    for (auto& group : m_bkgEvents->m_nextEntry) {
      std::ranges::fill(group, static_cast<size_t>(m_startWithBackgroundEvent.value()));
    }
  }

  if (m_copyCellIDMetadata) {
    copyCellIDMetadata(this, trkIn, outputLocations("OutputTrackerHits"));
    copyCellIDMetadata(this, trk3DIn, outputLocations("OutputTrackerHits3D"));
    copyCellIDMetadata(this, caloIn, outputLocations("OutputCaloHits"));
  }
  return StatusCode::SUCCESS;
}

digiRetType
OverlayDigitized::operator()(const edm4hep::EventHeaderCollection& headers,
                             const std::vector<const edm4hep::TrackerHitPlaneCollection*>& trackerHits,
                             const std::vector<const edm4hep::TrackerHitSimTrackerHitLinkCollection*>& trackerLinks,
                             const std::vector<const edm4hep::TrackerHit3DCollection*>& trackerHits3D,
                             const std::vector<const edm4hep::TrackerHitSimTrackerHitLinkCollection*>& trackerLinks3D,
                             const std::vector<const edm4hep::CalorimeterHitCollection*>& caloHits,
                             const std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*>& caloLinks) const {
  const auto evt = headers[0].getEventNumber();
  const auto run = headers[0].getRunNumber();
  auto rng = std::mt19937(m_uidSvc->getUniqueID(evt, run, this->name()));

  // One background event per group, the next one of the group in sequential mode or the next one
  // of a file drawn at random in random-mix mode
  std::vector<podio::Frame> frames;
  for (size_t group = 0; group < m_bkgEvents->size(); ++group) {
    int fileIndex = 0;
    if (m_randomMix) {
      std::vector<int> fileIndices(m_bkgEvents->m_fileNames[group].size());
      std::iota(fileIndices.begin(), fileIndices.end(), 0);
      std::shuffle(fileIndices.begin(), fileIndices.end(), rng);
      fileIndex = fileIndices.front();
      debug() << "Overlaying a background event from " << m_bkgEvents->m_fileNames[group][fileIndex] << endmsg;
    } else {
      debug() << "Overlaying background event " << m_bkgEvents->nextEntry(group) << " of group " << group << endmsg;
    }
    frames.push_back(m_bkgEvents->getFrame(group, fileIndex));
  }

  // The tracker hits are the signal hits followed by the background hits
  std::vector<edm4hep::TrackerHitPlaneCollection> outTrk;
  std::vector<edm4hep::TrackerHitSimTrackerHitLinkCollection> outTrkLinks;
  for (size_t i = 0; i < trackerHits.size(); ++i) {
    mergeTrackerHits(*trackerHits[i], *trackerLinks[i], frames, m_bkgTrackerNames[i], outTrk.emplace_back(),
                     outTrkLinks.emplace_back());
  }
  std::vector<edm4hep::TrackerHit3DCollection> outTrk3D;
  std::vector<edm4hep::TrackerHitSimTrackerHitLinkCollection> outTrkLinks3D;
  for (size_t i = 0; i < trackerHits3D.size(); ++i) {
    mergeTrackerHits(*trackerHits3D[i], *trackerLinks3D[i], frames, m_bkgTracker3DNames[i], outTrk3D.emplace_back(),
                     outTrkLinks3D.emplace_back());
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
  return std::make_tuple(std::move(outTrk), std::move(outTrkLinks), std::move(outTrk3D), std::move(outTrkLinks3D),
                         std::move(outCalo), std::move(outCaloLinks));
}
