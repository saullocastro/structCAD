# Engineering Sketch Pad 1.30 (OpenCASCADE 8.0.1) on DelftBlue:  source env.sh
# Replaces the ESPenv.sh that the ESP setup.sh would generate; setup.sh itself is not run because it
# also writes launchers to $HOME/Desktop.
export STRUCTCAD_SCRATCH=${STRUCTCAD_SCRATCH:-/scratch/saullogiovanip/structCAD}
_esp_top=$STRUCTCAD_SCRATCH/esp/ESP130
export ESP_ARCH=LINUX64
export ESP_ROOT=$_esp_top/EngSketchPad
export CASROOT=$_esp_top/OpenCASCADE-8.0.1
export CASARCH=.
export CASREV=8.0
export UDUNITS2_XML_PATH=$ESP_ROOT/src/CAPS/udunits/udunits2.xml
export PATH=$ESP_ROOT/bin:$PATH
export LD_LIBRARY_PATH=$CASROOT/lib:$ESP_ROOT/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
# Python 3.11 with OCP (OpenCASCADE), gmsh, numpy, scipy, pytest
export STRUCTCAD_PY=$STRUCTCAD_SCRATCH/env/bin/python
unset _esp_top
