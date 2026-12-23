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

/** Overlay of presampled (already digitized) background events

    For every signal event one background event is read from each group of
    presampled files, either a random one or, with UseEventNumberAsIndex, the
    entry given by the signal event number.

    Every overlaid collection is written as a new, merged collection, together
    with the signal sim links re-pointed to the merged hits; downstream
    algorithms read the merged collections instead of the signal ones.

    Tracker hits: the merged collection holds the signal hits followed by the
    background hits.

    Calorimeter hits: signal and background hits are merged by cellID (energies
    summed, earliest time kept, energy errors added in quadrature), then the
    threshold of the collection (CaloThresholds) is applied to the merged
    energy, so the digitization of signal and background should not apply one.
**/

#include <Gaudi/Property.h>
#include <GaudiKernel/ISvcLocator.h>
#include <GaudiKernel/SmartIF.h>
#include <GaudiKernel/StatusCode.h>

#include <edm4hep/CaloHitSimCaloHitLinkCollection.h>
#include <edm4hep/CalorimeterHitCollection.h>
#include <edm4hep/EventHeaderCollection.h>
#include <edm4hep/TrackerHitPlaneCollection.h>
#include <edm4hep/TrackerHitSimTrackerHitLinkCollection.h>

#include "OverlayCommon.h"
#include "k4FWCore/Transformer.h"
#include "k4Interface/IUniqueIDGenSvc.h"

#include <memory>
#include <string>
#include <tuple>
#include <vector>

using digiRetType =
    std::tuple<std::vector<edm4hep::TrackerHitPlaneCollection>,
               std::vector<edm4hep::TrackerHitSimTrackerHitLinkCollection>,
               std::vector<edm4hep::CalorimeterHitCollection>, std::vector<edm4hep::CaloHitSimCaloHitLinkCollection>>;

struct OverlayDigitized final
    : public k4FWCore::MultiTransformer<digiRetType(
          const edm4hep::EventHeaderCollection&, const std::vector<const edm4hep::TrackerHitPlaneCollection*>&,
          const std::vector<const edm4hep::TrackerHitSimTrackerHitLinkCollection*>&,
          const std::vector<const edm4hep::CalorimeterHitCollection*>&,
          const std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*>&)> {
  OverlayDigitized(const std::string& name, ISvcLocator* svcLoc)
      : MultiTransformer(name, svcLoc,
                         {KeyValue("EventHeader", {"EventHeader"}), KeyValues("TrackerHits", {}),
                          KeyValues("TrackerLinks", {}), KeyValues("CaloHits", {}), KeyValues("CaloLinks", {})},
                         {KeyValues("OutputTrackerHits", {}), KeyValues("OutputTrackerLinks", {}),
                          KeyValues("OutputCaloHits", {}), KeyValues("OutputCaloLinks", {})}) {}

  StatusCode initialize() final;

  digiRetType operator()(const edm4hep::EventHeaderCollection& headers,
                         const std::vector<const edm4hep::TrackerHitPlaneCollection*>& trackerHits,
                         const std::vector<const edm4hep::TrackerHitSimTrackerHitLinkCollection*>& trackerLinks,
                         const std::vector<const edm4hep::CalorimeterHitCollection*>& caloHits,
                         const std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*>& caloLinks) const final;

private:
  Gaudi::Property<std::vector<std::vector<std::string>>> m_inputFileNames{
      this, "BackgroundFileNames", {}, "List of groups of presampled input files, one group per background source"};
  Gaudi::Property<bool> m_useEventNumber{
      this, "UseEventNumberAsIndex", false,
      "Overlay entry (signal event number modulo group size) instead of a random entry, e.g. to pair signal and "
      "background events that were produced with the same event numbers"};
  Gaudi::Property<std::vector<std::string>> m_bkgTrackerHits{
      this,
      "BackgroundTrackerHits",
      {},
      "Background TrackerHitPlane collections, one per TrackerHits input (default: the TrackerHits names)"};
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
  std::vector<std::string> m_bkgCaloNames;
};

#endif
