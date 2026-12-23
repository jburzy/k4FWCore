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

    Tracker hits of the background event are copied to separate output
    collections (OutputBackgroundTrackerHits), to be merged with the signal
    hits downstream; the signal hits and their sim links are left untouched.

    Calorimeter hits are merged by cellID: energies are summed, the earliest
    time is kept and the energy errors are added in quadrature. The threshold of
    each collection (CaloThresholds) is applied to the merged energy, so the
    digitization of signal and background should not apply one. The signal
    sim links are re-pointed to the merged hits that pass the threshold.
**/

#include <Gaudi/Property.h>
#include <GaudiKernel/ISvcLocator.h>
#include <GaudiKernel/SmartIF.h>
#include <GaudiKernel/StatusCode.h>

#include <edm4hep/CaloHitSimCaloHitLinkCollection.h>
#include <edm4hep/CalorimeterHitCollection.h>
#include <edm4hep/EventHeaderCollection.h>
#include <edm4hep/TrackerHitPlaneCollection.h>

#include "OverlayCommon.h"
#include "k4FWCore/Transformer.h"
#include "k4Interface/IUniqueIDGenSvc.h"

#include <memory>
#include <string>
#include <tuple>
#include <vector>

using digiRetType =
    std::tuple<std::vector<edm4hep::TrackerHitPlaneCollection>, std::vector<edm4hep::CalorimeterHitCollection>,
               std::vector<edm4hep::CaloHitSimCaloHitLinkCollection>>;

struct OverlayDigitized final
    : public k4FWCore::MultiTransformer<digiRetType(
          const edm4hep::EventHeaderCollection&, const std::vector<const edm4hep::CalorimeterHitCollection*>&,
          const std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*>&)> {
  OverlayDigitized(const std::string& name, ISvcLocator* svcLoc)
      : MultiTransformer(
            name, svcLoc,
            {KeyValue("EventHeader", {"EventHeader"}), KeyValues("CaloHits", {}), KeyValues("CaloLinks", {})},
            {KeyValues("OutputBackgroundTrackerHits", {}), KeyValues("OutputCaloHits", {}),
             KeyValues("OutputCaloLinks", {})}) {}

  StatusCode initialize() final;

  digiRetType operator()(const edm4hep::EventHeaderCollection& headers,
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
      this, "BackgroundTrackerHits", {}, "TrackerHitPlane collections copied from the background events"};
  Gaudi::Property<std::vector<std::string>> m_trackerCellIDFrom{
      this,
      "TrackerCellIDFrom",
      {},
      "Signal collections the cellID encoding of each output tracker collection is copied from"};
  Gaudi::Property<std::vector<std::string>> m_bkgCaloHits{
      this, "BackgroundCaloHits", {}, "Background CalorimeterHit collections, one per CaloHits input"};
  Gaudi::Property<std::vector<float>> m_thresholds{
      this, "CaloThresholds", {}, "Energy threshold applied to the merged calorimeter hits, one per CaloHits input"};
  Gaudi::Property<bool> m_copyCellIDMetadata{this, "CopyCellIDMetadata", false,
                                             "Copy cell ID encoding metadata from input to output collections"};

  SmartIF<IUniqueIDGenSvc> m_uidSvc;
  mutable std::unique_ptr<EventHolder> m_bkgEvents{};
};

#endif
