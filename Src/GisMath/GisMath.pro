#-------------------------------------------------
#
# Project created by QtCreator 2015-11-22T13:21:00
#
#-------------------------------------------------

CONFIG -= qt

TEMPLATE = lib

DEFINES += GIS_LIBRARY

SDK_CONFIG *= MATH
include($$PWD/../VersionMath.pri)

INCLUDEPATH *= Inc

HEADERS += \
    Inc/GisMath_Common.h \
    Inc/geodesic.h

SOURCES += \
    Src/GisMath_Common.cpp \
    Src/GisMath_Geographic.cpp \
    Src/GisMath_Transform.cpp \
    Src/geodesic.c

HEADERS += ../../Inc/GisMath/TerrainGrid.h
