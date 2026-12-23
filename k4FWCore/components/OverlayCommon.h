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
#ifndef K4FWCORE_OVERLAYCOMMON_H
#define K4FWCORE_OVERLAYCOMMON_H

// Pieces shared by the overlay algorithms (OverlayTiming, OverlayDigitized):
// the background event holder and the cellID metadata handling.

#include <GaudiKernel/GaudiException.h>
#include <GaudiKernel/StatusCode.h>

#include <podio/Frame.h>
#include <podio/Reader.h>

#include "k4FWCore/MetadataUtils.h"

#include <cstddef>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

// Holds the background events. Two source strategies are supported, selected by
// randomMix:
//   * sequential (default): each group is read as one logical stream through a
//     persistent reader, advancing an internal cursor;
//   * random mix: each file in a group is an independent event source, opened
//     on demand, so the caller can pick a random file for every overlaid event.
//
// Bookkeeping is stored per [group][file]. In sequential mode the file
// dimension has a single slot per group; in random-mix mode the event count of
// a file is left at 0 ("not yet determined") until that file is first read.
struct EventHolder {
  std::vector<std::vector<std::string>> m_fileNames;
  bool m_randomMix{false};
  bool m_allowReuse{false};
  std::string m_algName;

  // Sequential mode only: one persistent reader per group.
  std::vector<podio::Reader> m_rootFileReaders;

  // [group][file]. In sequential mode the inner vector has a single element.
  std::vector<std::vector<size_t>> m_totalNumberOfEvents;
  std::vector<std::vector<size_t>> m_nextEntry;

  // Guards the cursors, the lazily filled event counts and the shared
  // sequential-mode readers. operator() is const and Gaudi may run several
  // events concurrently, in which case they share this EventHolder. ROOT file
  // access is not thread-safe either, so the whole read is serialized.
  std::mutex m_ioMutex;

  EventHolder(const std::vector<std::vector<std::string>>& fileNames, bool randomMix, bool allowReuse,
              const std::string& algName)
      : m_fileNames(fileNames), m_randomMix(randomMix), m_allowReuse(allowReuse), m_algName(algName) {
    m_totalNumberOfEvents.resize(m_fileNames.size());
    m_nextEntry.resize(m_fileNames.size());
    for (size_t group = 0; group < m_fileNames.size(); ++group) {
      if (m_randomMix) {
        // One independent event source per file; the counts are filled in lazily.
        m_totalNumberOfEvents[group].resize(m_fileNames[group].size(), 0);
        m_nextEntry[group].resize(m_fileNames[group].size(), 0);
      } else {
        // The whole group is read as a single logical stream.
        m_rootFileReaders.emplace_back(podio::makeReader(m_fileNames[group]));
        m_totalNumberOfEvents[group].push_back(m_rootFileReaders.back().getEntries("events"));
        m_nextEntry[group].push_back(0);
      }
    }
  }
  EventHolder() = default;

  size_t size() const { return m_fileNames.size(); }

  // Index of the event the next read of a group returns. Only meaningful in
  // sequential mode, where a group has a single cursor.
  size_t nextEntry(int group) {
    std::lock_guard<std::mutex> lock(m_ioMutex);
    return m_nextEntry[group].front();
  }

  // Reads the next event of (group, fileIndex) and advances that file's cursor.
  // In sequential mode fileIndex is ignored and the group's single stream is used.
  podio::Frame getFrame(int group, int fileIndex) {
    const int file = m_randomMix ? fileIndex : 0;
    std::lock_guard<std::mutex> lock(m_ioMutex);

    size_t& total = m_totalNumberOfEvents[group][file];
    size_t& entry = m_nextEntry[group][file];

    podio::Reader* reader = nullptr;
    std::optional<podio::Reader> ondemand;
    if (m_randomMix) {
      ondemand.emplace(podio::makeReader(m_fileNames[group][file]));
      reader = &ondemand.value();
      if (total == 0) {
        total = reader->getEntries("events");
      }
    } else {
      reader = &m_rootFileReaders[group];
    }

    if (total == 0) {
      throw GaudiException("No events found in background file " + m_fileNames[group][file] + " of group " +
                               std::to_string(group),
                           m_algName, StatusCode::FAILURE);
    }
    // The cursor is only wrapped around here, once the source is exhausted,
    // so that running out of background events can be detected
    if (entry >= total) {
      if (!m_allowReuse) {
        throw GaudiException("No more events in background file(s) of group " + std::to_string(group) +
                                 ", set AllowReusingBackgroundFiles to start over from the first event",
                             m_algName, StatusCode::FAILURE);
      }
      entry = 0;
    }
    podio::Frame frame = reader->readEvent(entry);
    ++entry;
    // In random-mix mode a file is drawn again whenever the shuffled permutation
    // comes back to it, so its cursor wraps around right away. Only a start
    // index past the end of the file is then reported above.
    if (m_randomMix) {
      entry %= total;
    }
    return frame;
  }

  // Number of events of a group. Sequential mode only, where a group is one stream.
  size_t numberOfEvents(int group) const { return m_totalNumberOfEvents[group].front(); }

  // Reads entry `entry` of a group's stream without moving its cursor. Sequential mode only.
  podio::Frame getEntry(int group, size_t entry) {
    std::lock_guard<std::mutex> lock(m_ioMutex);
    return m_rootFileReaders[group].readEvent(entry);
  }
};

// Index of the first background group without files, if any. An empty group, e.g. from a
// glob that matched nothing, would otherwise only fail once its first event is requested.
inline std::optional<size_t> firstEmptyGroup(const std::vector<std::vector<std::string>>& fileNames) {
  for (size_t i = 0; i < fileNames.size(); ++i) {
    if (fileNames[i].empty()) {
      return i;
    }
  }
  return std::nullopt;
}

// Copies the cellID encoding of each input collection to the output collection at the same position.
template <typename Component>
void copyCellIDMetadata(const Component* comp, const std::vector<std::string>& inputs,
                        const std::vector<std::string>& outputs) {
  for (size_t i = 0; i < inputs.size() && i < outputs.size(); ++i) {
    const auto value = k4FWCore::getCellIDEncoding(inputs[i], comp);
    if (value.has_value()) {
      k4FWCore::putCellIDEncoding(outputs[i], value.value(), comp);
    } else {
      comp->warning() << "No metadata found for " << inputs[i] << " when copying CellID metadata was requested"
                      << endmsg;
    }
  }
}

#endif
