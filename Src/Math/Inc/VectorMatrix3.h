#ifndef MATH_VECTORMATRIX3_H
#define MATH_VECTORMATRIX3_H

#include <Math/Matrix.h>
#include <sofa.h>

namespace Math {
namespace Detail {

// CMatrix stores separate rows; SOFA takes a contiguous 3-by-3 array.
inline void CopyMatrix3(const CMatrix& matrix, double out[3][3])
{
    for (unsigned int i=0; i<3; ++i)
        for (unsigned int j=0; j<3; ++j)
            out[i][j] = matrix(i,j);
}

// Callers validate their own input contracts. Preserve incomplete trailing
// triples and any extra output elements, and support an in-place transform.
inline void TransformVectors3(double matrix[3][3], const CVector& input, CVector& output)
{
    const unsigned int size = input.Size()/3*3;
    if (output.Size() < size)
        output.Resize(size);

    for (unsigned int j=0; j<size; j+=3)
    {
        double p[3] = {input(j),input(j+1),input(j+2)}, product[3];
        iauRxp(matrix,p,product);
        output(j) = product[0];
        output(j+1) = product[1];
        output(j+2) = product[2];
    }
}

}
}
#endif
