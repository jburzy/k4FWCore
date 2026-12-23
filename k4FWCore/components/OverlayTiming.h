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

/** Background overlay algorithm

    This algorithm overlays background events on top of the signal events. The
    background events are read from sets of input files, and the signal events
    are the input in the main event loop.

    The MCParticleCollections in signal and background are overlaid into one
    collection. The SimTrackerHit collections are cropped and overlaid if they
    are in the time window. The SimCalorimeterHit collections are overlaid
    based on the cellID. If a signal hit has the same cellID as a background
    hit, they are combined into a single hit. Only hits that have
    CaloHitContributions in the time window are considered.

    Background hits are first shifted by the time of their bunch crossing
    relative to the one of the physics event. Each collection has its own time
    window (TimeWindows), which is applied in the same way to signal and
    background, tracker and calorimeter hits. With ApplyTimeOfFlight (the
    default) it is relative to the time light takes from the interaction point
    to the hit position, otherwise it applies to the absolute hit time.

**/

#include <GaudiKernel/ISvcLocator.h>
#include <GaudiKernel/SmartIF.h>
#include <GaudiKernel/StatusCode.h>
// Needed for some of the more complex properties
#include <Gaudi/Accumulators.h>
#include <Gaudi/Parsers/Factory.h>
#include <Gaudi/Property.h>
#include <GaudiKernel/GaudiException.h>

#include <podio/CollectionBase.h>
#include <podio/Frame.h>
#include <podio/Reader.h>

#include <edm4hep/CaloHitContributionCollection.h>
#include <edm4hep/EventHeaderCollection.h>
#include <edm4hep/MCParticleCollection.h>
#include <edm4hep/SimCalorimeterHitCollection.h>
#include <edm4hep/SimTrackerHitCollection.h>

#include "OverlayCommon.h"
#include "k4FWCore/Transformer.h"
#include "k4Interface/IUniqueIDGenSvc.h"

#include <cstddef>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using retType =
    std::tuple<edm4hep::MCParticleCollection, std::vector<edm4hep::SimTrackerHitCollection>,
               std::vector<edm4hep::SimCalorimeterHitCollection>, std::vector<edm4hep::CaloHitContributionCollection>>;

struct OverlayTiming : public k4FWCore::MultiTransformer<retType(
                           const edm4hep::EventHeaderCollection& headers, const edm4hep::MCParticleCollection&,
                           const std::vector<const edm4hep::SimTrackerHitCollection*>&,
                           const std::vector<const edm4hep::SimCalorimeterHitCollection*>&)> {
  OverlayTiming(const std::string& name, ISvcLocator* svcLoc)
      : MultiTransformer(name, svcLoc,
                         {KeyValue("EventHeader", {"EventHeader"}), KeyValue("MCParticles", "DefaultMCParticles"),
                          KeyValues("SimTrackerHits", {"DefaultSimTrackerHits"}),
                          KeyValues("SimCalorimeterHits", {"DefaultSimCalorimeterHits"})},
                         {KeyValue("OutputMCParticles", "NewMCParticles"),
                          KeyValues("OutputSimTrackerHits", {"MCParticles1"}),
                          KeyValues("OutputSimCalorimeterHits", {"MCParticles2"}),
                          KeyValues("OutputCaloHitContributions", {"OverlayCaloHitContributions"})}) {}

  template <typename T>
  void overlayCollection(std::string collName, const podio::CollectionBase& inColl);

  virtual StatusCode initialize() final;

  retType virtual
  operator()(const edm4hep::EventHeaderCollection& headers, const edm4hep::MCParticleCollection& mcParticles,
             const std::vector<const edm4hep::SimTrackerHitCollection*>& simTrackerHits,
             const std::vector<const edm4hep::SimCalorimeterHitCollection*>& simCalorimeterHits) const final;

  std::pair<float, float> define_time_windows(const std::string& Collection_name) const;

private:
  // These correspond to the index position in the argument list
  constexpr static int SIMTRACKERHIT_INDEX_POSITION = 2;
  constexpr static int SIMCALOHIT_INDEX_POSITION = 3;

  Gaudi::Property<bool> m_randomBX{this, "RandomBx", false,
                                   "If true, place the physics event at a random bunch crossing (overrides PhysicsBX)"};
  Gaudi::Property<int> m_physBX{this, "PhysicsBX", 1, "Position of the physics event within the bunch train"};
  Gaudi::Property<int> m_NBunchTrain{this, "NBunchtrain", 1, "Number of bunch crossings in the bunch train"};
  // Gaudi::Property<int>         m_startWithBackgroundFile{this, "StartBackgroundFileIndex", -1,
  //                                                "Which background file to startWith"};
  Gaudi::Property<int> m_startWithBackgroundEvent{this, "StartBackgroundEventIndex", -1,
                                                  "Index of the background event every group starts reading from, "
                                                  "once at the beginning of the job (-1 means start from the "
                                                  "beginning)"};

  Gaudi::Property<std::vector<std::vector<std::string>>> m_inputFileNames{
      this, "BackgroundFileNames", {}, "List of groups of background input files, one group per overlay stream"};

  Gaudi::Property<std::vector<double>> m_Noverlay{
      this, "NumberBackground", {}, "Number of background events to overlay per stream (fixed or Poisson mean)"};

  Gaudi::Property<std::vector<bool>> m_Poisson{
      this,
      "Poisson_random_NOverlay",
      {},
      "If true, draw the number of events from a Poisson distribution with mean NumberBackground"};

  Gaudi::Property<std::string> m_MCParticleCollectionName{this, "BackgroundMCParticleCollectionName", "MCParticle",
                                                          "Name of the MCParticle collection in the background files"};

  Gaudi::Property<float> m_deltaT{this, "Delta_t", float(0.5), "Time between consecutive bunch crossings (ns)"};

  mutable std::unique_ptr<EventHolder> m_bkgEvents{};

  Gaudi::Property<std::map<std::string, std::vector<float>>> m_timeWindows{
      this, "TimeWindows", std::map<std::string, std::vector<float>>(),
      "Map from collection name to [t_min, t_max] (ns) defining the acceptance window. Required for every "
      "SimTrackerHit and SimCalorimeterHit collection."};
  Gaudi::Property<bool> m_applyTimeOfFlight{
      this, "ApplyTimeOfFlight", true,
      "If true, the TimeWindows are relative to the time of flight of light from the interaction point to the hit "
      "position, i.e. a hit is kept if its time minus that time of flight is inside the window. If false, the "
      "TimeWindows apply to the absolute hit time. Applied in the same way to signal and background, tracker and "
      "calorimeter hits"};
  Gaudi::Property<bool> m_allowReusingBackgroundFiles{
      this, "AllowReusingBackgroundFiles", false,
      "If true, start over from the first event of a group once all of its events have been overlaid; otherwise "
      "running out of background events is an error. With RandomMixBackgroundFiles the files of a group are drawn "
      "again once all of them have been used, regardless of this option"};
  Gaudi::Property<bool> m_randomMix{
      this, "RandomMixBackgroundFiles", false,
      "Treat each file in a background group as an independent (pseudo-)event source and pick a random file for every "
      "overlaid event (one-event-per-file mixing)"};
  Gaudi::Property<bool> m_mergeMCParticles{
      this, "MergeMCParticles", true,
      "Merge the background MCParticle collection into the output. If false, background particles are not "
      "stored: the momentum of a background tracker hit (the momentum at the hit) is replaced by the momentum of "
      "its originating particle (the momentum at production), as the link to that particle is lost, and "
      "calorimeter contributions have no particle link."};
  Gaudi::Property<bool> m_keepAllHitContributions{
      this, "KeepAllHitContributions", true,
      "If true, a SimCalorimeterHit with at least one CaloHitContribution inside the time window is kept with all "
      "its contributions, leaving the time selection to the digitization. If false, only the contributions inside "
      "the time window are kept. In both cases the energy of a hit is the sum of the energies of its kept "
      "contributions"};
  Gaudi::Property<bool> m_copyCellIDMetadata{this, "CopyCellIDMetadata", false,
                                             "Copy cell ID encoding metadata from input to output collections"};

  // Gaudi::Property<int> m_maxCachedFrames{
  //   this, "MaxCachedFrames", 0, "Maximum number of frames cached from background files"};

private:
  SmartIF<IUniqueIDGenSvc> m_uidSvc;

  // Only printed once, as this would otherwise be repeated for every overlaid
  // background event. The limit of 2 includes the notice that the message is
  // suppressed from then on.
  mutable Gaudi::Accumulators::MsgCounter<MSG::WARNING> m_missingBackgroundMCParticles{
      this, "The collection set as BackgroundMCParticleCollectionName was not found in a background event", 2};
};
