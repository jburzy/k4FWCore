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
#ifndef K4FWCORE_OVERLAYDIGITIZED_H
#define K4FWCORE_OVERLAYDIGITIZED_H

/** Overlay of digitized background

    This algorithm overlays presampled background events, which are already
    digitized, on top of digitized signal events. For every signal event one
    background event is read from each group of input files. As in OverlayTiming,
    the events of a group are read in order by default, and with
    RandomMixBackgroundFiles each event comes from a file of the group drawn at
    random.

    Each overlaid collection is written to a new collection, and the links from
    the signal hits to their simulated hits are written again so that they point
    to the new hits. A tracker hit collection, of TrackerHitPlane or TrackerHit3D
    hits, holds the signal hits followed by the background hits. Calorimeter hits
    are combined by cellID. If a signal hit and a background hit have the same
    cellID, their energies are added and the earlier time is kept. The threshold
    of each calorimeter collection (CaloThresholds) is then applied to the
    combined energy, so the signal and the background should be digitized without
    a threshold.

**/

#include <Gaudi/Property.h>
#include <GaudiKernel/ISvcLocator.h>
#include <GaudiKernel/SmartIF.h>
#include <GaudiKernel/StatusCode.h>

#include <edm4hep/CaloHitSimCaloHitLinkCollection.h>
#include <edm4hep/CalorimeterHitCollection.h>
#include <edm4hep/EventHeaderCollection.h>
#include <edm4hep/TrackerHit3DCollection.h>
#include <edm4hep/TrackerHitPlaneCollection.h>
#include <edm4hep/TrackerHitSimTrackerHitLinkCollection.h>

#include "OverlayCommon.h"
#include "k4FWCore/Transformer.h"
#include "k4Interface/IUniqueIDGenSvc.h"

#include <memory>
#include <string>
#include <tuple>
#include <vector>

using digiRetType = std::tuple<
    std::vector<edm4hep::TrackerHitPlaneCollection>, std::vector<edm4hep::TrackerHitSimTrackerHitLinkCollection>,
    std::vector<edm4hep::TrackerHit3DCollection>, std::vector<edm4hep::TrackerHitSimTrackerHitLinkCollection>,
    std::vector<edm4hep::CalorimeterHitCollection>, std::vector<edm4hep::CaloHitSimCaloHitLinkCollection>>;

struct OverlayDigitized final
    : public k4FWCore::MultiTransformer<digiRetType(
          const edm4hep::EventHeaderCollection&, const std::vector<const edm4hep::TrackerHitPlaneCollection*>&,
          const std::vector<const edm4hep::TrackerHitSimTrackerHitLinkCollection*>&,
          const std::vector<const edm4hep::TrackerHit3DCollection*>&,
          const std::vector<const edm4hep::TrackerHitSimTrackerHitLinkCollection*>&,
          const std::vector<const edm4hep::CalorimeterHitCollection*>&,
          const std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*>&)> {
  OverlayDigitized(const std::string& name, ISvcLocator* svcLoc)
      : MultiTransformer(name, svcLoc,
                         {KeyValue("EventHeader", {"EventHeader"}), KeyValues("TrackerHits", {}),
                          KeyValues("TrackerLinks", {}), KeyValues("TrackerHits3D", {}),
                          KeyValues("TrackerLinks3D", {}), KeyValues("CaloHits", {}), KeyValues("CaloLinks", {})},
                         {KeyValues("OutputTrackerHits", {}), KeyValues("OutputTrackerLinks", {}),
                          KeyValues("OutputTrackerHits3D", {}), KeyValues("OutputTrackerLinks3D", {}),
                          KeyValues("OutputCaloHits", {}), KeyValues("OutputCaloLinks", {})}) {}

  StatusCode initialize() final;

  digiRetType operator()(const edm4hep::EventHeaderCollection& headers,
                         const std::vector<const edm4hep::TrackerHitPlaneCollection*>& trackerHits,
                         const std::vector<const edm4hep::TrackerHitSimTrackerHitLinkCollection*>& trackerLinks,
                         const std::vector<const edm4hep::TrackerHit3DCollection*>& trackerHits3D,
                         const std::vector<const edm4hep::TrackerHitSimTrackerHitLinkCollection*>& trackerLinks3D,
                         const std::vector<const edm4hep::CalorimeterHitCollection*>& caloHits,
                         const std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*>& caloLinks) const final;

private:
  Gaudi::Property<std::vector<std::vector<std::string>>> m_inputFileNames{
      this, "BackgroundFileNames", {}, "List of groups of presampled input files, one group per background source"};
  Gaudi::Property<int> m_startWithBackgroundEvent{this, "StartBackgroundEventIndex", -1,
                                                  "Index of the background event every group starts reading from, "
                                                  "once at the beginning of the job (-1 means start from the "
                                                  "beginning)"};
  Gaudi::Property<bool> m_allowReusingBackgroundFiles{
      this, "AllowReusingBackgroundFiles", false,
      "If true, start over from the first event of a group once all of its events have been overlaid; otherwise "
      "running out of background events is an error. With RandomMixBackgroundFiles the files of a group are drawn "
      "again once all of them have been used, regardless of this option"};
  Gaudi::Property<bool> m_randomMix{
      this, "RandomMixBackgroundFiles", false,
      "Treat each file in a background group as an independent (pseudo-)event source and pick a random file for every "
      "overlaid event (one-event-per-file mixing)"};
  Gaudi::Property<std::vector<std::string>> m_bkgTrackerHits{
      this,
      "BackgroundTrackerHits",
      {},
      "Background TrackerHitPlane collections, one per TrackerHits input (default: the TrackerHits names)"};
  Gaudi::Property<std::vector<std::string>> m_bkgTrackerHits3D{
      this,
      "BackgroundTrackerHits3D",
      {},
      "Background TrackerHit3D collections, one per TrackerHits3D input (default: the TrackerHits3D names)"};
  Gaudi::Property<std::vector<std::string>> m_bkgCaloHits{
      this,
      "BackgroundCaloHits",
      {},
      "Background CalorimeterHit collections, one per CaloHits input (default: the CaloHits names)"};
  Gaudi::Property<std::vector<float>> m_thresholds{
      this, "CaloThresholds", {}, "Energy threshold applied to the merged calorimeter hits, one per CaloHits input"};
  Gaudi::Property<bool> m_copyCellIDMetadata{this, "CopyCellIDMetadata", false,
                                             "Copy cell ID encoding metadata from input to output collections"};

  SmartIF<IUniqueIDGenSvc> m_uidSvc;
  mutable std::unique_ptr<EventHolder> m_bkgEvents{};
  std::vector<std::string> m_bkgTrackerNames;
  std::vector<std::string> m_bkgTracker3DNames;
  std::vector<std::string> m_bkgCaloNames;
};

#endif
