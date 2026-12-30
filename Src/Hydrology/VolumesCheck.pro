# Standalone numeric checks for the civil hydrology module.
TEMPLATE = app
TARGET = VolumesCheck
CONFIG -= qt app_bundle
CONFIG += console c++17
# Optional independent reference. The default checks have no Math DLL dependency.
rk4_reference {
    TARGET = VolumesCheckRK4
    DEFINES += HYDROLOGY_RK4_REFERENCE
    SDK_CONFIG += MATH
    !isEmpty(VERSIONMATH_REFERENCE_LIB): LIBS += -L$$quote($$VERSIONMATH_REFERENCE_LIB)
}
include($$PWD/../VersionMath.pri)
RC_FILE =
SOURCES += VolumesCheck.cpp
HEADERS += ../../Inc/Hydrology/Volumes.h \
           ../../Inc/Hydrology/ProjectedVolumes.h \
           ../../Inc/Math/CompensatedSum.h \
           ../../Inc/GisMath/TerrainGrid.h
