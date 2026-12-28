# Standalone C++17 regression target for the public terrain/geometry headers.
TEMPLATE = app
TARGET = TerrainCheck
CONFIG -= qt app_bundle
CONFIG += console c++17
include($$PWD/../VersionMath.pri)
RC_FILE =
SOURCES += TerrainGridCheck.cpp \
           ../Math/TriangleMeshCheck.cpp \
           ../Math/SimplePolygonCheck.cpp
HEADERS += ../../Inc/GisMath/TerrainGrid.h \
           ../../Inc/Math/TriangleMesh.h \
           ../../Inc/Math/SimplePolygon.h
