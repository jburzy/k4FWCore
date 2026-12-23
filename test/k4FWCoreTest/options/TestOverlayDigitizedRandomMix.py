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

# Tests OverlayDigitized with RandomMixBackgroundFiles: every signal event is overlaid
# with the single event of a file of digitized_random drawn at random.
# The inputs and the expected results are in CreateOverlayBackgroundFiles.py.

from Gaudi.Configuration import INFO
from Configurables import (
    EventDataSvc,
    EventHeaderCreator,
    OverlayDigitized,
    UniqueIDGenSvc,
)
from k4FWCore import ApplicationMgr, IOSvc

from CreateOverlayBackgroundFiles import DIGITIZED_N_BACKGROUND, DIGITIZED_THRESHOLD

iosvc = IOSvc("IOSvc")
iosvc.Input = "overlay_background/digitized_signal.root"
iosvc.Output = "overlay_digitized_random_mix.root"

header = EventHeaderCreator("EventHeaderCreator")

overlay = OverlayDigitized("OverlayDigitized")
overlay.BackgroundFileNames = [
    [
        f"overlay_background/digitized_random/bkg_{entry}.root"
        for entry in range(DIGITIZED_N_BACKGROUND)
    ]
]
overlay.RandomMixBackgroundFiles = True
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

ApplicationMgr(
    TopAlg=[header, overlay],
    EvtSel="NONE",
    EvtMax=-1,
    ExtSvc=[EventDataSvc("EventDataSvc"), UniqueIDGenSvc("UniqueIDGenSvc")],
    OutputLevel=INFO,
)
