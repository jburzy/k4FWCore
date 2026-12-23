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
/*
 * Overlay of presampled (pre-digitized) background events on digitized signal events.
 *
 * One background event is read per signal event from the presampled files.
 *  - Tracker hits: the background hits are copied to separate output collections, to be
 *    added to the reconstruction hit merger. Signal hits and their sim links are untouched.
 *  - Calorimeter hits: signal and background hits are merged per cellID (energies summed,
 *    earliest time kept), then the threshold is applied to the merged energy. The signal
 *    sim links are re-pointed to the merged hits.
 */
#include <algorithm>
#include <cmath>
#include <map>
#include <mutex>
#include <random>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include <Gaudi/Property.h>
#include <GaudiKernel/ISvcLocator.h>
#include <GaudiKernel/SmartIF.h>

#include <podio/Frame.h>
#include <podio/Reader.h>

#include <edm4hep/CaloHitSimCaloHitLinkCollection.h>
#include <edm4hep/CalorimeterHitCollection.h>
#include <edm4hep/EventHeaderCollection.h>
#include <edm4hep/TrackerHitPlaneCollection.h>

#include "k4FWCore/MetadataUtils.h"
#include "k4FWCore/Transformer.h"
#include "k4Interface/IUniqueIDGenSvc.h"

using retType =
    std::tuple<std::vector<edm4hep::TrackerHitPlaneCollection>, std::vector<edm4hep::CalorimeterHitCollection>,
               std::vector<edm4hep::CaloHitSimCaloHitLinkCollection>>;

struct OverlayDigitized final
    : k4FWCore::MultiTransformer<retType(const edm4hep::EventHeaderCollection&,
                                         const std::vector<const edm4hep::CalorimeterHitCollection*>&,
                                         const std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*>&)> {
  OverlayDigitized(const std::string& name, ISvcLocator* svcLoc)
      : MultiTransformer(
            name, svcLoc,
            {KeyValues("EventHeader", {"EventHeader"}), KeyValues("CaloHits", {}), KeyValues("CaloLinks", {})},
            {KeyValues("OutputBackgroundTrackerHits", {}), KeyValues("OutputCaloHits", {}),
             KeyValues("OutputCaloLinks", {})}) {}

  StatusCode initialize() override {
    m_uidSvc = service<IUniqueIDGenSvc>("UniqueIDGenSvc", true);
    if (!m_uidSvc) {
      error() << "Unable to get UniqueIDGenSvc" << endmsg;
      return StatusCode::FAILURE;
    }
    const auto caloIn = inputLocations("CaloHits");
    const auto caloOut = outputLocations("OutputCaloHits");
    const auto trkOut = outputLocations("OutputBackgroundTrackerHits");
    if (inputLocations("CaloLinks").size() != caloIn.size() || caloOut.size() != caloIn.size() ||
        outputLocations("OutputCaloLinks").size() != caloIn.size() || m_bkgCaloHits.value().size() != caloIn.size() ||
        m_thresholds.value().size() != caloIn.size()) {
      error() << "CaloHits, CaloLinks, OutputCaloHits, OutputCaloLinks, BackgroundCaloHits and CaloThresholds "
                 "must all have the same length"
              << endmsg;
      return StatusCode::FAILURE;
    }
    if (m_bkgTrackerHits.value().size() != trkOut.size()) {
      error() << "BackgroundTrackerHits and OutputBackgroundTrackerHits must have the same length" << endmsg;
      return StatusCode::FAILURE;
    }
    for (const auto& file : m_fileNames.value()) {
      m_readers.emplace_back(podio::makeReader(file));
      m_entries.push_back(m_readers.back().getEntries("events"));
      m_totalEntries += m_entries.back();
    }
    if (m_totalEntries == 0) {
      error() << "No background events found in BackgroundFileNames" << endmsg;
      return StatusCode::FAILURE;
    }
    info() << m_totalEntries << " presampled background events in " << m_readers.size() << " files" << endmsg;

    // Output collections keep the cellID encoding: calorimeters from their signal input,
    // tracker hits from the signal collection named in TrackerCellIDFrom.
    for (size_t i = 0; i < caloIn.size(); ++i) {
      if (const auto enc = k4FWCore::getCellIDEncoding(caloIn[i], this); enc.has_value()) {
        k4FWCore::putCellIDEncoding(caloOut[i], enc.value(), this);
      }
    }
    for (size_t i = 0; i < m_trackerCellIDFrom.value().size() && i < trkOut.size(); ++i) {
      if (const auto enc = k4FWCore::getCellIDEncoding(m_trackerCellIDFrom.value()[i], this); enc.has_value()) {
        k4FWCore::putCellIDEncoding(trkOut[i], enc.value(), this);
      }
    }
    return StatusCode::SUCCESS;
  }

  retType operator()(const edm4hep::EventHeaderCollection& headers,
                     const std::vector<const edm4hep::CalorimeterHitCollection*>& caloHits,
                     const std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*>& caloLinks) const override {
    const auto evt = headers[0].getEventNumber();
    const auto run = headers[0].getRunNumber();
    std::size_t index;
    if (m_useEventNumber) {
      index = static_cast<std::size_t>(evt) % m_totalEntries;
    } else {
      std::mt19937_64 rng(m_uidSvc->getUniqueID(evt, run, this->name()));
      index = std::uniform_int_distribution<std::size_t>(0, m_totalEntries - 1)(rng);
    }
    podio::Frame frame = readBackground(index);
    debug() << "Event " << evt << " run " << run << ": overlaying background entry " << index << endmsg;

    std::vector<edm4hep::TrackerHitPlaneCollection> outTrk;
    for (const auto& name : m_bkgTrackerHits.value()) {
      auto& out = outTrk.emplace_back();
      for (const auto& hit : frame.get<edm4hep::TrackerHitPlaneCollection>(name)) {
        out.push_back(hit.clone());
      }
    }

    std::vector<edm4hep::CalorimeterHitCollection> outCalo;
    std::vector<edm4hep::CaloHitSimCaloHitLinkCollection> outLinks;
    for (size_t i = 0; i < caloHits.size(); ++i) {
      const auto& sig = *caloHits[i];
      const auto& bkg = frame.get<edm4hep::CalorimeterHitCollection>(m_bkgCaloHits.value()[i]);

      std::vector<edm4hep::MutableCalorimeterHit> merged;
      merged.reserve(sig.size() + bkg.size());
      std::unordered_map<std::uint64_t, std::size_t> byCell;
      std::vector<std::size_t> sigToMerged(sig.size());
      for (size_t k = 0; k < sig.size(); ++k) {
        sigToMerged[k] = merged.size();
        byCell.emplace(sig[k].getCellID(), merged.size());
        merged.push_back(sig[k].clone());
      }
      std::size_t nShared = 0;
      for (const auto& hit : bkg) {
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

      // Threshold on the merged energy; keep the surviving hits and remember where they went.
      const float thr = m_thresholds.value()[i];
      auto& out = outCalo.emplace_back();
      std::vector<std::ptrdiff_t> mergedToOut(merged.size(), -1);
      for (size_t k = 0; k < merged.size(); ++k) {
        if (merged[k].getEnergy() > thr) {
          mergedToOut[k] = out.size();
          out.push_back(merged[k]);
        }
      }

      // Re-point the signal sim links to the merged hits that survived.
      auto& links = outLinks.emplace_back();
      const auto sigID = sig.getID();
      for (const auto& link : *caloLinks[i]) {
        const auto from = link.getFrom();
        if (from.getObjectID().collectionID != sigID) {
          continue;
        }
        const auto o = mergedToOut[sigToMerged[from.getObjectID().index]];
        if (o < 0) {
          continue;
        }
        auto nl = links.create();
        nl.setFrom(out[o]);
        nl.setTo(link.getTo());
        nl.setWeight(link.getWeight());
      }
      debug() << m_bkgCaloHits.value()[i] << ": " << sig.size() << " signal, " << bkg.size() << " background, "
              << nShared << " shared cells, " << out.size() << " after threshold " << thr << endmsg;
    }
    return std::make_tuple(std::move(outTrk), std::move(outCalo), std::move(outLinks));
  }

private:
  podio::Frame readBackground(std::size_t index) const {
    std::size_t file = 0;
    while (index >= m_entries[file]) {
      index -= m_entries[file];
      ++file;
    }
    std::lock_guard<std::mutex> lock(m_readerMutex);
    return m_readers[file].readEvent(index);
  }

  Gaudi::Property<std::vector<std::string>> m_fileNames{
      this, "BackgroundFileNames", {}, "Presampled (digitized) background files"};
  Gaudi::Property<std::vector<std::string>> m_bkgTrackerHits{
      this, "BackgroundTrackerHits", {}, "TrackerHitPlane collections to copy from the background event"};
  Gaudi::Property<std::vector<std::string>> m_trackerCellIDFrom{
      this, "TrackerCellIDFrom", {}, "Signal tracker collections to copy the cellID encoding from, one per output"};
  Gaudi::Property<std::vector<std::string>> m_bkgCaloHits{
      this, "BackgroundCaloHits", {}, "Background CalorimeterHit collections, one per CaloHits input"};
  Gaudi::Property<std::vector<float>> m_thresholds{
      this, "CaloThresholds", {}, "Energy threshold applied to the merged calorimeter hits, one per CaloHits input"};
  Gaudi::Property<bool> m_useEventNumber{
      this, "UseEventNumberAsIndex", false,
      "Overlay background entry (event number mod N) instead of a random one (for matched closure tests)"};

  SmartIF<IUniqueIDGenSvc> m_uidSvc;
  mutable std::vector<podio::Reader> m_readers;
  mutable std::mutex m_readerMutex;
  std::vector<std::size_t> m_entries;
  std::size_t m_totalEntries{0};
};

DECLARE_COMPONENT(OverlayDigitized)
