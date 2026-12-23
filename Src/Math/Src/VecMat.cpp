#include <iostream>
#include <iomanip>
#include <cmath>
using namespace std;
#include <VersionMathCommon.h>
#include <Math/VecMat.h>
#include <Math/MathCommonAlgorithm.h>
#include <sofa.h>
#include "../Inc/VectorMatrix3.h"

using namespace Math;

namespace {
CMatrix AxisRotation(double angle, unsigned int axis)
{
    double rotation[3][3];
    iauIr(rotation);
    switch (axis)
    {
    case 0: iauRx(angle,rotation); break;
    case 1: iauRy(angle,rotation); break;
    case 2: iauRz(angle,rotation); break;
    }
    // The fixed axis keeps its exact identity entries for every angle.
    for (unsigned int i=0; i<3; ++i)
        rotation[axis][i] = rotation[i][axis] = (i == axis ? 1.0 : 0.0);
    return CMatrix(rotation,3,3);
}
}

CVecMat::CVecMat()
{
}


bool CVecMat::IsValid(const CVector &vIn, CVector &vOut)
{
    unsigned int nInSize = vIn.Size();

    /// 必须是3的整数倍出现
    if(1 > nInSize || nInSize%3 != 0)
    {
        return(false);
    }

    /// 如果输出的空间小于输入的空间
    if(vOut.Size() < nInSize)
    {
        vOut.Resize(nInSize);
    }

    return(true);
}

bool CVecMat::CalReault(const CMatrix &rMatrix, const CVector &vIn, CVector &vOut)
{
    if(!rMatrix)
    {
        return(false);
    }

    if (vIn.IsEmpty())
        return true;

    if (rMatrix.Row() < 3 || rMatrix.Col() != 3 ||
        vIn.Size()%3 != 0 || vOut.Size() < vIn.Size())
        return false;

    // Historically, matrices with more than three rows returned only the
    // first three components of each product. Preserve that projection.
    double matrix[3][3];
    Detail::CopyMatrix3(rMatrix,matrix);
    Detail::TransformVectors3(matrix,vIn,vOut);
    return true;
}

/// 合并
CVector CVecMat::Stack (const CVector& a, const CVector& b)
{
    return (a&b);
}

/// 通过球极坐标构建向量
CVector CVecMat::VecPolar (double azim, double elev, double r)
{
    double p[3];
    iauS2p(azim,elev,r,p);
    return CVector(p,3);
}

void CVecMat::AzEl(const CVector &vecLtc, double &dAzim, double &dElev)
{
    dAzim = atan2(vecLtc(0),vecLtc(1));
    dAzim = ((dAzim<0.0)? dAzim+D2PI : dAzim);
    dElev = atan ( vecLtc(2) / sqrt(vecLtc(0)*vecLtc(0)+vecLtc(1)*vecLtc(1)) );
}

/// 点乘
double CVecMat::Dot (const CVector& left, const CVector& right)
{
    unsigned int nLeftDim = left.Size();
    if (right.Size() != nLeftDim)
    {
        cerr << "ERROR: Incompatible shape in Dot(Vector,Vector)" << endl;
        return(0.0);
    }

    if (nLeftDim == 3)
    {
        double a[3] = {left(0),left(1),left(2)};
        double b[3] = {right(0),right(1),right(2)};
        return iauPdp(a,b);
    }

    double Sum = 0.0;
    for (unsigned int i=0; i<nLeftDim; ++i)
    {
        Sum+=left(i)*right(i);
    }

    return(Sum);
}

/// 计算模
double CVecMat::Norm (const CVector& V)
{
    return V.Length();
}

/// 向量的叉乘
CVector CVecMat::Cross (const CVector& left, const CVector& right)
{
    CVector Result;

    if ( (left.Size()!=3) || (right.Size()!=3) )
    {
        cerr << "ERROR: Invalid dimension in Cross(Vector,Vector)" << endl;
        return (Result);
    }

    double a[3] = {left(0),left(1),left(2)};
    double b[3] = {right(0),right(1),right(2)};
    double cross[3];
    iauPxp(a,b,cross);
    return CVector(cross,3);
}
/// /////////////////////// 向量操作 ///////////////////////////////////////////////

/// /////////////////////// 矩阵操作 ///////////////////////////////////////////////

CMatrix CVecMat::Diag(const CVector& Vec)
{
    /// 获取向量的维数
    int nSize = Vec.Size();

    /// 设置向量
    CMatrix Mat(nSize,nSize);

    for (int i=0; i<nSize; ++i)
    {
        Mat(i,i) = Vec(i);
    }

    return Mat;
}

/// 构建单位矩阵
CMatrix CVecMat::Id(int Size)
{
    if (Size == 3)
    {
        double identity[3][3];
        iauIr(identity);
        return CMatrix(identity,3,3);
    }

    /// 开辟空间
    CMatrix Aux(Size,Size);

    /// 设置对角线为1.0
    for (int i=0; i<Size; ++i)
    {
        Aux(i,i) = 1.0;
    }

    return Aux;
}

/// 通过向量相乘构建矩阵
CMatrix CVecMat::Dyadic(const CVector &left, const CVector &right)
{
    return (left*right);
}

/// 绕X轴旋转
CMatrix CVecMat::R_x(double dAngle)
{
    return AxisRotation(dAngle,0);
}

/// 绕Y轴旋转
CMatrix CVecMat::R_y(double dAngle)
{
    return AxisRotation(dAngle,1);
}

/// 绕Z轴旋转
CMatrix CVecMat::R_z(double dAngle)
{
    return AxisRotation(dAngle,2);
}

CMatrix CVecMat::Transp(const CMatrix &rMat)
{
    if (rMat.Row() == 3 && rMat.Col() == 3)
    {
        double matrix[3][3], transpose[3][3];
        Detail::CopyMatrix3(rMat,matrix);
        iauTr(matrix,transpose);
        return CMatrix(transpose,3,3);
    }

    /// 以指定矩阵的行为列，列为行
    int nRow = rMat.Col();
    int nCol = rMat.Row();

    /// 复制原来的数据
    CMatrix T(nRow,nCol);
    for ( int i=0; i<nRow; ++i)
    {
        for ( int j=0; j<nCol; ++j)
        {
            T(i,j) = rMat(j,i);
        }
    }

    return (T);
}

CMatrix CVecMat::Inv(const CMatrix &rMat)
{
    const int nRow = rMat.Row();

    CMatrix Inverse;

    if (!rMat.IsSquare())
    {
        cerr << "ERROR: Invalid shape in Inv(Matrix)" << endl;
        return(Inverse);
    }

    CMatrix LU(nRow,nRow);
    CVector b(nRow), Indx(nRow);
    // LU decomposition

    LU = rMat;
    if(!LU_Decomp ( LU, Indx ))
    {
        return (Inverse);
    }

    // Solve Ax=b for  unit vectors b_1..b_n

    Inverse.Resize(nRow,nRow);
    for (int j=0; j<nRow; ++j)
    {
        b=0.0; b(j)= 1.0;                     // Set b to j-th unit vector
        LU_BackSub ( LU, Indx, b );           // Solve Ax=b
        Inverse.SetCol(j,b);                  // Copy result
    }

    return (Inverse);
}

/// /////////////////////// 矩阵操作 end////////////////////////////////////////////
/// 合并操作
CVector operator &(const CVector& a, double b)
{
    int    n=a.Size();
    CVector tmp(n+1);

    for(int i=0; i<n; ++i)
    {
        tmp(i) = a(i);
    }
    tmp(n) = b;
    return tmp;
}

CVector operator &(double a, const CVector& b)
{
    int    n=b.Size();
    CVector tmp(n+1);
    tmp(0) = a;
    for (int i=1;i<=n;++i)
    {
        tmp(i)=b(i-1);
    }
    return tmp;
}

CVector operator &(const CVector& a, const CVector& b)
{
    int i;
    int nADim = a.Size();
    int nBDim = b.Size();
    CVector c(nADim+nBDim);
    for (i=0;i<nADim;++i)
    {
        c(i)=a(i);
    }

    for (i=0;i<nBDim;++i)
    {
        c(i+nADim)=b(i);
    }

    return c;
}

/// 对向量进行缩放
CVector operator * (double value, const CVector& V)
{
    CVector Aux = V;
    Aux *= value;
    return Aux;
}

CVector operator * (const CVector& V, double value)
{
    return value*V;
}

CVector operator / (const CVector& V, double value)
{
    CVector Aux = V;

    Aux /= value;

    return Aux;
}


/// 向量取负
CVector operator - (const CVector& V)
{
    return -1.0*V;
}


/// 向量的加法
CVector operator + (const CVector& left, const CVector& right)
{
    CVector Aux = left;
    Aux += right;
    return (Aux);
}

/// 向量的减法
CVector operator - (const CVector& left, const CVector& right)
{
    CVector Aux = left;
    Aux -= right;
    return (Aux);
}
/// /////////////////////// 向量操作 end///////////////////////////////////////////////

/// 以行合并，行数增加
CMatrix operator &(const CMatrix& A, const CVector& Row)
{
    unsigned int    nRow=A.Row();
    unsigned int    nCol=A.Col();

    if ( nCol!=Row.Size() )
    {
        cerr << "ERROR: Incompatible shape in Matrix&Vector concatenation" << endl;
        return(CMatrix::NULL_MATRIX);
    }

    CMatrix tmp(nRow+1,nCol);

    for (unsigned int j=0;j<nCol;++j)
    {
        for (unsigned int i=0;i<nRow;++i)
        {
            tmp(i,j)=A(i,j);
        }
        tmp(nRow,j) = Row(j);
    }
    return (tmp);
}

CMatrix operator &(const CVector& Row, const CMatrix& A)
{
    unsigned int    nRow=A.Row();
    unsigned int    nCol=A.Col();

    if ( nCol!=Row.Size() )
    {
        cerr << "ERROR: Incompatible shape in Vector&Matrix concatenation" << endl;
        return(CMatrix::NULL_MATRIX);
    }

    CMatrix tmp(nRow+1,nCol);
    for (unsigned int j=0;j<nCol;++j)
    {
        tmp(0,j) = Row(j);
        for (unsigned int i=0;i<nRow;++i)
        {
            tmp(i+1,j)=A(i,j);
        }
    }
    return (tmp);
}

CMatrix operator &(const CMatrix& A, const CMatrix& B)
{
    /// 获取需要的信息
    unsigned int nACol = A.Col();
    unsigned int nARow = A.Row();
    unsigned int nBRow = B.Row();
    unsigned int nBCol = B.Col();

    if ( nACol!=nBCol)
    {
        cerr << "ERROR: Incompatible shape in Matrix&Matrix concatenation" << endl;
        return (CMatrix::NULL_MATRIX);
    }

    CMatrix tmp(nARow+nBRow,nACol);

    unsigned int    i;

    for (unsigned int j=0;j<nACol;++j)
    {
        for (i=0;i<nARow;++i)
        {
            tmp(i,j)=A(i,j);
        }
        for (i=0;i<nBRow;++i)
        {
            tmp(i+nARow,j)=B(i,j);
        }
    }
    return (tmp);
}

/// 以列合并，列数增加
CMatrix operator |(const CMatrix& A, const CVector& Col)
{
    unsigned int    nRow=A.Row();
    unsigned int    nCol=A.Col();
    CMatrix tmp;
    if ( nRow!=Col.Size() )
    {
        cerr << "ERROR: Incompatible shape in Matrix|Vector concatenation" << endl;
        return(tmp);
    }

    /// 重置大小
    tmp.Resize(nRow,nCol+1);
    for (unsigned int i=0;i<nRow;++i)
    {
        for (unsigned int j=0;j<nCol;++j)
        {
            tmp(i,j)=A(i,j);
        }
        tmp(i,nCol) = Col(i);
    }
    return (tmp);
}

CMatrix operator |(const CVector& Col, const CMatrix& A)
{
    unsigned int    nRow=A.Row();
    unsigned int    nCol=A.Col();
    CMatrix tmp;
    if ( nRow!=Col.Size() )
    {
        cerr << "ERROR: Incompatible shape in Vector|Matrix concatenation" << endl;
        return(tmp);
    }

    /// 重置大小
    tmp.Resize(nRow,nCol+1);
    for (unsigned int i=0;i<nRow;++i)
    {
        tmp(i,0) = Col(i);
        for (unsigned int j=0;j<nCol;++j)
        {
            tmp(i,j+1)=A(i,j);
        }
    }
    return (tmp);
}

CMatrix operator |(const CMatrix& A, const CMatrix& B)
{

    unsigned int    j;
    unsigned int nARow = A.Row();
    unsigned int nACol = A.Col();
    unsigned int nBRow = B.Row();
    unsigned int nBCol = B.Col();

    if ( nARow != nBRow )
    {
        cerr << "ERROR: Incompatible shape in Matrix|Matrix concatenation" << endl;
        return(CMatrix::NULL_MATRIX);
    }

    /// 重设大小
    CMatrix tmp(nARow,nACol+nBCol);
    for (unsigned int i=0;i<nARow;++i)
    {
        for (j=0;j<nACol;++j)
        {
            tmp(i,j)=A(i,j);
        }

        for (j=0;j<nBCol;++j)
        {
            tmp(i,j+nACol)=B(i,j);
        }
    }
    return (tmp);
}

/// 输出向量
ostream& operator << (ostream& os, const CVector& rVec)
{
    unsigned int w = os.width();
    for (unsigned int i=0; i<rVec.Size(); ++i)
    {
        os << setw(w) << rVec(i);
    }
    os << endl;
    return os;
}
/// 输出矩阵
ostream& operator << (ostream& os, const CMatrix& rMat)
{
    unsigned int w = os.width();
    for (unsigned int i=0; i<rMat.Row(); ++i)
    {
        for (unsigned int j=0; j<rMat.Col(); ++j)
        {
            os << setw(w) << rMat(i,j);
        }
        os << endl;
    }
    return os;
}
/// 缩放矩阵
CMatrix operator * (double value, const CMatrix& Mat)
{
    CMatrix Aux = Mat;
    Aux *= value;

    return Aux;
}

CMatrix operator * (const CMatrix& Mat, double value)
{
    return value*Mat;
}

/// 缩放矩阵
CMatrix operator / (const CMatrix& Mat, double value)
{
    CMatrix Aux = Mat;
    Aux /= value;

    return Aux;
}


/// 取负
CMatrix operator - (const CMatrix& Mat)
{
    return -1.0*Mat;
}


/// 矩阵的加减
CMatrix operator + (const CMatrix& left, const CMatrix& right)
{
    CMatrix Aux = left;
    Aux += right;
    return Aux;
}

CMatrix operator - (const CMatrix& left, const CMatrix& right)
{
    CMatrix Aux = left;
    Aux -= right;
    return Aux;
}


/// 矩阵的乘法
CMatrix operator * (const CMatrix& left, const CMatrix& right)
{
    unsigned int nLRow = left.Row();
    unsigned int nLCol = left.Col();
    unsigned int nRRow = right.Row();
    unsigned int nRCol = right.Col();

    CMatrix Aux;

    if (nLCol!=nRRow)
    {
        cerr << "ERROR: Incompatible shape in *(Matrix,Matrix)" << endl;
        return Aux;
    }
    if (nLRow == 3 && nLCol == 3 && nRCol == 3)
    {
        double a[3][3], b[3][3], product[3][3];
        Detail::CopyMatrix3(left,a);
        Detail::CopyMatrix3(right,b);
        iauRxr(a,b,product);
        return CMatrix(product,3,3);
    }
    Aux.Resize(nLRow,nRCol);

    double Sum;
    for (unsigned int i=0; i<nLRow; ++i)
    {
        for (unsigned int j=0; j<nRCol; ++j)
        {
            Sum = 0.0;
            for (unsigned int k=0; k<nLCol; ++k)
            {
                Sum += left(i,k) * right(k,j);
            }
            Aux(i,j) = Sum;
        }
    }
    return Aux;
}


/// 向量与矩阵的乘法
CVector operator * (const CMatrix& Mat, const CVector& Vec)
{
    /// 获取矩阵的 行数 列数
    unsigned int nRow = Mat.Row();
    unsigned int nCol = Mat.Col();


    if (Vec.Size() != nCol)
    {
        cerr << "ERROR: Incompatible shape in *(Matrix,Vector)" << endl;
        return (CVector::NULL_VECTOR);
    }

    if (nRow == 3 && nCol == 3)
    {
        double matrix[3][3], p[3] = {Vec(0),Vec(1),Vec(2)}, product[3];
        Detail::CopyMatrix3(Mat,matrix);
        iauRxp(matrix,p,product);
        return CVector(product,3);
    }

    /// 设置成矩阵的行
    CVector Aux(nRow);
    double Sum;
    for (unsigned int i=0; i<nRow; ++i)
    {
        Sum = 0.0;
        for (unsigned int j=0; j<nCol; ++j)
        {
            Sum += Mat(i,j) * Vec(j);
        }
        Aux(i) = Sum;
    }
    return (Aux);
}

CVector operator * (const CVector& Vec, const CMatrix& Mat)
{
    /// 获取矩阵的 行数 列数
    unsigned int nRow = Mat.Row();
    unsigned int nCol = Mat.Col();

    /// 如果失败返回空的向量
    if (Vec.Size() != nRow)
    {
        cerr << "ERROR: Incompatible shape in *(Vector,Matrix)" << endl;
        return(CVector::NULL_VECTOR);
    }

    if (nRow == 3 && nCol == 3)
    {
        double matrix[3][3], p[3] = {Vec(0),Vec(1),Vec(2)}, product[3];
        Detail::CopyMatrix3(Mat,matrix);
        iauTrxp(matrix,p,product);
        return CVector(product,3);
    }

    /// 设置成矩阵的列
    CVector Aux(nCol);
    double Sum;
    for (unsigned int j=0; j<nCol; ++j)
    {
        Sum = 0.0;
        for (unsigned int i=0; i<nRow; ++i)
        {
            Sum += Vec(i) * Mat(i,j);
        }
        Aux(j) = Sum;
    }
    return Aux;
}

CMatrix operator *(const CVector& left, const CVector& right)
{
    /// 用左向量的维数作为行数
    unsigned int nRow = left.Size();

    /// 用第二个向量的维数作为列数
    unsigned int nCol = right.Size();

    /// 构建矩阵
    CMatrix Mat(nRow,nCol);
    if (nRow == 3 && nCol == 3)
    {
        double p[3] = {right(0),right(1),right(2)}, row[3];
        for (unsigned int i=0; i<3; ++i)
        {
            iauSxp(left(i),p,row);
            for (unsigned int j=0; j<3; ++j)
                Mat(i,j) = row[j];
        }
        return Mat;
    }

    for (unsigned int i=0;i<nRow;++i)
    {
        for (unsigned int j=0;j<nCol;++j)
        {
            Mat(i,j) = left(i)*right(j);
        }
    }
    return Mat;
}
