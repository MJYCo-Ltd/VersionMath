TEMPLATE = lib
CONFIG -= qt
INCLUDEPATH *= Inc

DEFINES *= ALGORITHM_LIBRARY

SDK_CONFIG *= MATH GIS_MATH
include($$PWD/../VersionMath.pri)
INCLUDEPATH *= Inc/jpl_eph Inc/NrlMsise_00 Inc/SGP4

SOURCES += \
    Src/SGP4/ValladoSGP4.cpp \
    Src/jpl_eph/jpleph.cpp \
    Src/NrlMsise_00/nrlmsise-00.c \
    Src/NrlMsise_00/nrlmsise-00_data.c \
    Src/CommonAlgorithm.cpp \
    Src/Atmosphere.cpp \
    Src/CoorSys.cpp \
    Src/Date.cpp \
    Src/Force.cpp \
    Src/IRESInfo.cpp \
    Src/JPLEphemeris.cpp \
    Src/Kepler.cpp \
    Src/J2.cpp \
    Src/OpticalAlg.cpp \
    Src/SGP4.cpp \
    Src/STKGraveModel.cpp \
    Src/TimeSys.cpp


HEADERS += \
    Inc/SGP4/SGP4.h \
    Inc/jpl_eph/get_bin.h \
    Inc/jpl_eph/jpl_int.h \
    Inc/jpl_eph/jpleph.h \
    Inc/NrlMsise_00/nrlmsise-00.h \
    Inc/EarthRotation.h \
    Inc/CommonAlgorithm.h
