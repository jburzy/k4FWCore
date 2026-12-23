#
# Copyright (c) 2014-2024 Key4hep-Project.
#
# This file is part of Key4hep.
# See https://key4hep.github.io/key4hep-doc/ for further info.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#

# Tests OverlayDigitized: each signal event of digitized_signal.root is overlaid with
# the background entry given by its event number (UseEventNumberAsIndex), or with a
# random one when run with --OverlayDigitized.UseEventNumberAsIndex=False. Tracker hits
# are concatenated, calorimeter hits merged by cellID and then thresholded, the signal
# sim links are re-pointed to the merged hits and the cellID encodings copied.
# The inputs and the expected results are in CreateOverlayBackgroundFiles.py.

from Gaudi.Configuration import INFO
from Configurables import (
    EventDataSvc,
    EventHeaderCreator,
    OverlayDigitized,
    UniqueIDGenSvc,
)
from k4FWCore import ApplicationMgr, IOSvc

from CreateOverlayBackgroundFiles import DIGITIZED_THRESHOLD

iosvc = IOSvc("IOSvc")
iosvc.Input = "overlay_background/digitized_signal.root"
iosvc.Output = "overlay_digitized.root"

header = EventHeaderCreator("EventHeaderCreator")

overlay = OverlayDigitized("OverlayDigitized")
overlay.BackgroundFileNames = [["overlay_background/digitized_background.root"]]
overlay.UseEventNumberAsIndex = True
overlay.TrackerHits = ["TrackerHits"]
overlay.TrackerLinks = ["TrackerHitLinks"]
overlay.OutputTrackerHits = ["MergedTrackerHits"]
overlay.OutputTrackerLinks = ["MergedTrackerHitLinks"]
overlay.TrackerHits3D = ["TrackerHits3D"]
overlay.TrackerLinks3D = ["TrackerHit3DLinks"]
overlay.OutputTrackerHits3D = ["MergedTrackerHits3D"]
overlay.OutputTrackerLinks3D = ["MergedTrackerHit3DLinks"]
overlay.CaloHits = ["CaloHits"]
overlay.CaloLinks = ["CaloHitLinks"]
overlay.OutputCaloHits = ["MergedCaloHits"]
overlay.OutputCaloLinks = ["MergedCaloHitLinks"]
overlay.CaloThresholds = [DIGITIZED_THRESHOLD]
overlay.CopyCellIDMetadata = True

ApplicationMgr(
    TopAlg=[header, overlay],
    EvtSel="NONE",
    EvtMax=-1,
    ExtSvc=[EventDataSvc("EventDataSvc"), UniqueIDGenSvc("UniqueIDGenSvc")],
    OutputLevel=INFO,
)
