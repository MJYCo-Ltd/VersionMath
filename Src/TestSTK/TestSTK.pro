TEMPLATE = app
CONFIG += console c++11
CONFIG -= app_bundle
CONFIG -= qt

SDK_PATH=$$PWD/../..
SDK_CONFIG *= MATH
sofa_test {
    TARGET = TestSOFA
    SOURCES += Src/t_sofa_c.c
} else {
    SDK_CONFIG *= GIS_MATH SATELLITE_TOOL_KIT SATELLITE
    SOURCES += Src/main.cpp \
               Src/Regression.cpp
}
include($$PWD/../VersionMath.pri)
sofa_test: RC_FILE =
