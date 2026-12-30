#-------------------------------------------------
#
# Project created by QtCreator 2015-11-22T13:21:00
#
#-------------------------------------------------

CONFIG -= qt

TEMPLATE = lib

DEFINES *= MATH_LIBRARY

include($$PWD/../VersionMath.pri)

# SOFA is compiled only into Math. Export its C API without patching upstream.
SOURCES += $$files($$PWD/Src/Sofa/*.c)
HEADERS += $$SOFA_INCLUDE/sofa.h $$SOFA_INCLUDE/sofam.h
win32 {
    sofa_header = $$cat($$SOFA_INCLUDE/sofa.h, lines)
    sofa_api = $$find(sofa_header, "^(int|void|double) iau")
    sofa_exports = EXPORTS
    for(decl, sofa_api) {
        symbol = $$section(decl, " ", 1, 1)
        sofa_exports += $$section(symbol, "(", 0, 0)
    }
    DEF_FILE = $$OUT_PWD/sofa.def
    !write_file($$DEF_FILE, sofa_exports): error(Cannot write SOFA exports)
    QMAKE_INTERNAL_INCLUDED_FILES += $$SOFA_INCLUDE/sofa.h
}

SOURCES += \
    Src/DE.cpp \
    Src/EulerAngle.cpp \
    Src/GJ4.cpp \
    Src/Intpol.cpp \
    Src/Matrix.cpp \
    Src/Quaternion.cpp \
    Src/RK4.cpp \
    Src/RKF78.cpp \
    Src/Transit.cpp \
    Src/VecMat.cpp \
    Src/Vector.cpp \
    Src/YPRAngle.cpp \
    Src/MathCommonAlgorithm.cpp \
    Src/tlsf.c \
    Src/MemPool.cpp

HEADERS += \
    Inc/VectorMatrix3.h \
    Inc/tlsf.h

HEADERS += ../../Inc/Math/SimplePolygon.h ../../Inc/Math/TriangleMesh.h ../../Inc/Math/CompensatedSum.h
