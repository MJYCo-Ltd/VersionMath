#include <cmath>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>
#include <chrono>
#include <cstdlib>
#include <limits>
#include <memory>

#include <VersionMathCommon.h>
#include <Math/Vector.h>
#include <Math/Quaternion.h>

#include <GisMath/GisMath.h>
#include <Satellite/SGP4.h>
#include <Satellite/Date.h>
#include <Satellite/Kepler.h>
#include <SatelliteToolKit/SatelliteToolKit.h>
#include <Satellite/JPLEphemeris.h>
#include <Satellite/TimeSys.h>
#include <Satellite/CoorSys.h>
#include <Satellite/J2.h>

using namespace std;
int RunRegressionTests(const std::string& dataRoot);
std::vector<Satellite_Element> CreatePdopMEOConstellation(const BJTime& epoch);
std::vector<Satellite_Element> CreatePdopMixedConstellation(const BJTime& epoch);
std::vector<Period> SampleTleVisibility(ShapeType shape,double halfAngle);

static Satellite_Element SampleTwoBody(unsigned char hour)
{
    Satellite_Element element{};
    element.elemType=SAT_TWOBODY;
    element.stKepler.dA=6.92581e6;
    element.stKepler.dE=0.0001737;
    element.stKepler.dI=0.925995;
    element.stKepler.dRAAN=5.38809;
    element.stKepler.dW=3.1785;
    element.stKepler.dMA=3.1064;
    element.stKepler.stEpoch=BJTime(2022,1,2,hour,0,0,0);
    return element;
}

static void PrintRadianKepler(const Kepler& elements)
{
    cout<<"A:\t"<<elements.dA<<endl;
    cout<<"E:\t"<<elements.dE<<endl;
    cout<<"I:\t"<<elements.dI<<endl;
    cout<<"RAAN:\t"<<elements.dRAAN<<endl;
    cout<<"W:\t"<<elements.dW<<endl;
    cout<<"MA:\t"<<elements.dMA<<endl;
}

static void PrintDegreeElements(const Math::CVector& elements)
{
    cout<<"dA:\t"<<elements(0)<<'\t'
        <<"dE:\t"<<elements(1)<<'\t'
        <<"dI:\t"<<elements(2)*DR2D<<'\n'
        <<"dRAAN:\t"<<elements(3)*DR2D<<'\t'
        <<"dW:\t"<<elements(4)*DR2D<<'\t'
        <<"dMA:\t"<<elements(5)*DR2D<<endl;
}

static int RunBenchmark(int argc, char *argv[])
{
    const bool printSamples=argc>2 && std::string(argv[argc-1])=="--samples";
    if(printSamples) --argc;
    int repeats = 5;
    int minutes = 240;
    const std::string mode=argc>4 ? argv[4] : "pdop";
    const bool orbital=mode=="kepler" || mode=="j2";
    const bool local=mode=="quat" || mode=="geo" || mode=="anomaly" || mode=="footprint";
    if(argc > 2) repeats = std::atoi(argv[2]);
    if(argc > 3) minutes = std::atoi(argv[3]);
    if(repeats < 1 || repeats > 100 || minutes < 1 || minutes > 1440 ||
       (mode!="pdop" && mode!="mixed" && mode!="visible" && !orbital && !local) || argc>6 || ((orbital || local) && argc>5))
    {
        std::cerr << "Usage: --benchmark [repeats 1..100] [minutes/batches 1..1440] [pdop|mixed|visible|kepler|j2|quat|geo|anomaly|footprint] [dataRoot (pdop/mixed/visible only)] [--samples]\n";
        return 2;
    }
    if(argc>5)
    {
        std::string error;
        if(!InitSatelliteToolKit(argv[5],error)) { std::cerr << "FAIL: benchmark data: " << error << '\n'; return 1; }
    }
    const BJTime start(2024,1,1,12,0,0,0);
    BJTime end;
    std::vector<Satellite_Element> sats;
    if(!orbital && !local)
    {
        GisMath::InitGis(GisMath::WGS_84);
        const Aerospace::CDate normalized(start.nYear,start.uMonth,start.uDay,
                                      start.uHour,start.uMinute,start.uSecond,Aerospace::BJ);
        const Aerospace::CDate finish(normalized.GetMJD()+minutes/1440.0,Aerospace::BJ);
        int year,month,day,hour,minute; double second;
        finish.GetDate(year,month,day,hour,minute,second);
        end=BJTime(year,month,day,hour,minute,static_cast<unsigned int>(second),
                     static_cast<unsigned int>((second-static_cast<int>(second))*1000));
        sats=mode=="visible" ? std::vector<Satellite_Element>() :
        mode=="mixed" ? CreatePdopMixedConstellation(start) : CreatePdopMEOConstellation(start);
        if(mode!="visible" && sats.size()!=(mode=="mixed" ? 25u : 24u)) { std::cerr << "FAIL: benchmark constellation\n"; return 1; }
    }
    std::unique_ptr<Satellite::CKepler> kepler;
    std::unique_ptr<Satellite::CJ2> j2;
    if(mode=="kepler") kepler.reset(new Satellite::CKepler(7000000,0.001,0.4,0.7,1.1,0.3));
    if(mode=="j2") j2.reset(new Satellite::CJ2(7000000,0.001,0.4,0.7,1.1,0.3));
    const Pos station={-70.0,40.0,0.0};
    if(mode=="geo" || mode=="footprint") GisMath::InitGis(GisMath::WGS_84);
    const size_t expected=local ? static_cast<size_t>(minutes)*(mode=="geo" ? 5 : mode=="footprint" ? 3 : mode=="anomaly" ? 13 : 1) :
        orbital ? static_cast<size_t>(2*minutes+1)*6 :
        mode=="visible" ? 30u : static_cast<size_t>(minutes+1);
    const auto validValue=[&](double value) {
        return std::isfinite(value) && (orbital || local || mode=="visible" || value>0.0);
    };
    const auto sample=[&]() {
        if(local)
        {
            std::vector<double> values;
            values.reserve(expected);
            Math::CQuaternion quaternion;
            for(int batch=0;batch<minutes;++batch)
            {
                const double phase=batch*0.001;
                if(mode=="quat")
                {
                    quaternion.SetX(0.2+phase); quaternion.SetY(-0.3);
                    quaternion.SetZ(0.4); quaternion.SetS(1.2);
                    values.push_back(quaternion.GetMatrix()(0,1));
                }
                else if(mode=="geo")
                {
                    const double lon=1.8+phase*0.01,lat=0.5+phase*0.01;
                    values.push_back(GisMath::GLOBAL2LOCAL(lon,lat)(0,0));
                    values.push_back(GisMath::LOCAL2GLOBAL(lon,lat)(1,2));
                    values.push_back(GisMath::CalArcLen(lon,lat,lon+0.01,lat-0.005,GisMath::M));
                    double gcjLon=lon*DR2D,gcjLat=lat*DR2D;
                    if(!GisMath::WGS842GJC02(gcjLon,gcjLat)) return std::vector<double>();
                    values.push_back(gcjLon); values.push_back(gcjLat);
                }
                else if(mode=="anomaly")
                {
                    double sum=0;
                    for(int query=0;query<64;++query)
                    {
                        const double trueAnomaly=0.1+phase*0.1+query*0.001;
                        sum+=Satellite::CKepler::MeanAnom(7000000,0.2,trueAnomaly);
                        sum+=Satellite::CKepler::MeanAnom(-7000000,1.5,trueAnomaly);
                    }
                    values.push_back(sum);
                    const Math::CVector elements(7000000,0.05,0.5,0.7,0.4,1.1+phase*0.1);
                    for(const Math::CVector& converted:{Satellite::CKepler::Instant2Mean(elements),Satellite::CKepler::Mean2Instant(elements)})
                    {
                        if(converted.Size()!=6) return std::vector<double>();
                        for(int axis=0;axis<6;++axis) values.push_back(converted(axis));
                    }
                }
                else
                {
                    const PV nadir={{7000000,0,0},{0,7500,0}};
                    const std::vector<Pos> points=IntersectCircle(nadir,Pos{0.01+phase*0.01,0.02,0},Rota_PRY,10*DD2R,6*DD2R);
                    if(points.empty()) return std::vector<double>();
                    double longitude=0,latitude=0;
                    for(const Pos& point:points)
                    {
                        if(!std::isfinite(point.dX) || !std::isfinite(point.dY) || !std::isfinite(point.dZ)) return std::vector<double>();
                        longitude+=point.dX; latitude+=point.dY;
                    }
                    values.push_back(static_cast<double>(points.size()));
                    values.push_back(longitude); values.push_back(latitude);
                }
            }
            return values;
        }
        if(orbital)
        {
            std::vector<double> values;
            values.reserve(expected);
            for(int minute=-minutes;minute<=minutes;++minute)
            {
                const Math::CVector& pv=kepler ? kepler->CalPV(minute*60.0) : j2->CalPV(minute*60.0);
                if(pv.Size()!=6) return std::vector<double>();
                for(int axis=0;axis<6;++axis) values.push_back(pv(axis));
            }
            return values;
        }
        if(mode!="visible") return CalPDOP(sats,start,end,60,station);
        std::vector<double> values;
        for(ShapeType shape:{eEllipse,eRectangle})
        {
            const std::vector<Period> periods=SampleTleVisibility(shape,DD2R);
            if(periods.size()!=1 || periods[0].vLLa.size()!=4) return std::vector<double>();
            const Period& p=periods[0];
            if(!std::isfinite(p.dDurationTime) || p.dDurationTime<3 || p.dDurationTime>5) return std::vector<double>();
            const auto seconds=[](const BJTime& t) { return t.uHour*3600.0+t.uMinute*60.0+t.uSecond+t.uMSecond/1000.0; };
            values.push_back(seconds(p.stStart)); values.push_back(seconds(p.stEnd));
            values.push_back(p.dDurationTime);
            for(const Pos& point:p.vLLa) { values.push_back(point.dX); values.push_back(point.dY); values.push_back(point.dZ); }
        }
        return values;
    };
    const std::vector<double> warm=sample();
    if(warm.size()!=expected) { std::cerr << "FAIL: benchmark warmup sample count " << warm.size() << " expected " << expected << '\n'; return 1; }
    for(size_t i=0;i<warm.size();++i)
        if(!validValue(warm[i]))
        { std::cerr << "FAIL: benchmark warmup invalid value at sample " << i << '\n'; return 1; }
    std::vector<double> durations;
    double checksum=0.0;
    for(int r=0;r<repeats;++r)
    {
        const auto before=std::chrono::steady_clock::now();
        const std::vector<double> values=sample();
        const auto after=std::chrono::steady_clock::now();
        if(values.size()!=expected) { std::cerr << "FAIL: benchmark sample count " << values.size() << " expected " << expected << '\n'; return 1; }
        checksum=0.0;
        for(size_t i=0;i<values.size();++i)
        {
            if(!validValue(values[i]) || std::fabs(values[i]-warm[i])>1e-9)
            { std::cerr << "FAIL: benchmark invalid or inconsistent value at sample " << i << '\n'; return 1; }
            checksum += mode=="visible" ? (i+1)*values[i] : values[i];
        }
        durations.push_back(std::chrono::duration<double,std::milli>(after-before).count());
    }
    std::sort(durations.begin(),durations.end());
    const size_t middle=durations.size()/2;
    const double median=durations.size()%2 ? durations[middle] : (durations[middle-1]+durations[middle])/2.0;
    std::cout << std::setprecision(17);
    if(mode=="visible") std::cout << "VisiblePeriod benchmark: shapes=2";
    else if(orbital) std::cout << mode << " benchmark: states=" << 2*minutes+1;
    else if(local) std::cout << mode << " benchmark: batches=" << minutes;
    else std::cout << "PDOP benchmark: sats=" << sats.size();
    std::cout << " samples=" << expected << " repeats=" << repeats;
    if(mode!="visible" && !local) std::cout << " minutes=" << minutes;
    std::cout << " median_ms=" << median << " checksum=" << checksum << '\n';
    if(printSamples)
    {
        std::cout << "samples_values=";
        for(size_t i=0;i<warm.size();++i) std::cout << (i ? " " : "") << warm[i];
        std::cout << '\n';
    }
    if(!orbital && !local) CloseSatelliteToolKit();
    return 0;
}

int main(int argc, char *argv[])
{
    if(argc >= 2 && string(argv[1]) == "--benchmark") return RunBenchmark(argc,argv);
    if(argc >= 2 && string(argv[1]) == "--regression")
    {
        const string dataRoot = argc >= 3 ? argv[2] : string();
        return RunRegressionTests(dataRoot);
    }

    string sErrInfo;

    /// 初始化运算库
    if(!InitSatelliteToolKit(".",sErrInfo))
    {
        cout<<sErrInfo<<endl;
    }
    GisMath::InitGis(GisMath::WGS_84);

//    for(int k=0;k<100;++k)
//    {
//        CVector vTest(6);
//        vector<CVector> vPushData;
//        int nNum(10000);
//        /// 通过遍历
//        for(int i=0;i<nNum;++i)
//        {
//            for(int j=nNum-i;j>0;--j)
//            {
//                vPushData.push_back(vTest);
//            }
//            vPushData.clear();
//        }
//        cout<<"K="<<k<<endl;
//    }
//    return(0);

//    Math::CVector vPos(384263.875,7061764.50,2416784.75);
//    cout<<"Distance: "<<vPos.Length()<<" Earth R:"<<R_Earth2<<endl;
//    double dSinA = asin(R_Earth2 / vPos.Length());
//    cout<<"Sin Angle: "<<dSinA*DR2D<<endl;
//    /// 向内0.15
//    dSinA -= 0.15* DD2R;
//    Math::CVector vZPlane(0,0,1);

//    /// 计算一个旋转轴
//    Math::CVector vRotateAix = CVecMat::Cross(vPos,vZPlane);
//    Math::CQuaternion vRotateQua(vRotateAix,dSinA);
//    Math::CVector vRotatedPos = vRotateQua * -vPos;

//    /// 判断两个向量的夹角是否在Sin角度内
//    double dDot = CVecMat::Dot(vRotatedPos,-vPos);
//    double dCosB = acos(dDot/vRotatedPos.Length()/vPos.Length());
//    cout<<"Cos Angle: "<<dCosB*DR2D<<endl;

    /// 计算卫星最近碰撞距离
    if(0)
    {
        Math::CVector vPos(378617,7.06624e+06,2.40458e+06),vRotatedPos(-0.886557,-0.374096,-0.306347),vInsertPos;
        double dDot = Math::CVecMat::Dot(vRotatedPos,-vPos);
        double dCosB = acos(dDot/vRotatedPos.Length()/vPos.Length());
        cout<<"Cos Angle: "<<dCosB*DR2D<<endl;
        if(!GisMath::CalLineInterEarth(vPos,vRotatedPos,vInsertPos))
        {
            cout<<"not Insert"<<endl;
        }
        else
        {
            cout<<setprecision(12)<<vInsertPos<<endl;
        }
        cout<<"call end"<<endl;

        Satellite_Element tle;
        tle.elemType = SAT_TLE;
        tle.stTLE.sLine1 = "1 90101U          20061.16666667  .00000000   00000- +00000-0 0   872";
        tle.stTLE.sLine2 = "2 90101  98.5033 141.9267 0001830 317.3362 227.2961 14.38038875-1795754448Z";

        Satellite::CSGP4 tmpSGP4(tle.stTLE.sLine1,tle.stTLE.sLine2);
        Math::CVector vKepler = tmpSGP4.ClassicalElements();
        Satellite_Element tmpElement=SampleTwoBody(7);

        PrintRadianKepler(tmpElement.stKepler);

        const BJTime nowBJTime=tmpElement.stKepler.stEpoch;

        Kepler oribit = InsertOribit(tmpElement,90*DD2R,nowBJTime);
        PrintRadianKepler(oribit);

//        tmpElement.stKepler.dA = R_Earth;
//        tmpElement.stKepler.dE = 0;
//        tmpElement.stKepler.dI = 0;
//        tmpElement.stKepler.dRAAN = 0;
//        tmpElement.stKepler.dW = 0;
//        tmpElement.stKepler.dMA = 0;
    }

    /// 计算面积
    if(0)
    {
        Math::CVector vCalArea(109.006,38.3493,113.45,39.703,114.27,34.9285);
        cout<<GisMath::CalclutaGeoArea(vCalArea,GisMath::Msqu)<<endl;
    }

//    CQuaternion cTest(CVector(1,0,0),0);
//    cout<<setprecision(12)<<cTest.GetX()<<'\t'<<cTest.GetY()<<'\t'<<cTest.GetZ()<<'\t'<<cTest.GetS()<<endl;
//    CQuaternion cTest1(CVector(0,1,0),0);
//    cout<<setprecision(12)<<cTest1.GetX()<<'\t'<<cTest1.GetY()<<'\t'<<cTest1.GetZ()<<'\t'<<cTest1.GetS()<<endl;
//    CQuaternion cTest2(CVector(0,0,1),0);
//    cout<<setprecision(12)<<cTest2.GetX()<<'\t'<<cTest2.GetY()<<'\t'<<cTest2.GetZ()<<'\t'<<cTest2.GetS()<<endl;

//    BJTime startTime;
//    startTime.nYear = 2020;
//    startTime.uMonth = 7;
//    startTime.uDay = 1;
//    startTime.uHour = 16;
//    startTime.uMinute=0;
//    startTime.uSecond = 0;
//    startTime.uMSecond=0;
//    BJTime endTime;

//    endTime.nYear = 2020;
//    endTime.uMonth = 7;
//    endTime.uDay = 2;
//    endTime.uHour = 0;
//    endTime.uMinute=0;
//    endTime.uSecond = 0;
//    endTime.uMSecond=0;

//    Pos goundPos={116.3,39.9,0.0};
//    Pos satPYR={0,0,0};

    if(0)
    {
        Math::CVector vKepler;
        Satellite_Element tle;
        tle.elemType = SAT_TLE;
        tle.stTLE.sLine1 = "1 90101U          20061.16666667  .00000000   00000- +00000-0 0   872";
        tle.stTLE.sLine2 = "2 90101  98.5033 141.9267 0001830 317.3362 227.2961 14.38038875-1795754448Z";
        //    vector<Period> tmpPeriod = VisiblePeriod(startTime,endTime,tle,goundPos,Rota_PRY,satPYR,
        //                                             45*DD2R,45*DD2R,eRectangle);
        //    int nIndex(0),nSize(tmpPeriod.size());

        //    for(;nIndex < nSize;++nIndex)
        //    {
        //        const Period& one = tmpPeriod[nIndex];
        //        cout<<setw(4)
        //           <<nIndex
        //           <<" Start:"
        //           << one.stStart.nYear
        //           <<'-'
        //          <<setw(2)
        //         <<setfill('0')
        //        <<(int)one.stStart.uMonth
        //        <<'-'
        //        <<setw(2)
        //        <<setfill('0')
        //        <<(int)one.stStart.uDay
        //        <<' '
        //        <<setw(2)
        //        <<setfill('0')
        //        <<(int)one.stStart.uHour
        //        <<':'
        //        <<setw(2)
        //        <<setfill('0')
        //        <<(int)one.stStart.uMinute
        //        <<':'
        //        <<setw(2)
        //        <<setfill('0')
        //        <<(int)one.stStart.uSecond
        //        <<'.'
        //        <<setw(3)
        //        <<setfill('0')
        //        <<one.stStart.uMSecond;
        //        cout<<" End:"
        //           << one.stEnd.nYear
        //           <<'-'
        //          <<setw(2)
        //          <<setfill('0')
        //         <<(int)one.stEnd.uMonth
        //        <<'-'
        //        <<setw(2)
        //        <<setfill('0')
        //        <<(int)one.stEnd.uDay
        //        <<' '
        //        <<setw(2)
        //        <<setfill('0')
        //        <<(int)one.stEnd.uHour
        //        <<':'
        //        <<setw(2)
        //        <<setfill('0')
        //        <<(int)one.stEnd.uMinute
        //        <<':'
        //        <<setw(2)
        //        <<setfill('0')
        //        <<(int)one.stEnd.uSecond
        //        <<'.'<<setw(3)
        //        <<setfill('0')
        //        <<one.stEnd.uMSecond;
        //        cout<<" Duration:"<<setprecision(6)<<one.dDurationTime<<endl;
        //    }


        /// 根据SGP4生成六根数
        Satellite::CSGP4 tmpSGP4(tle.stTLE.sLine1,tle.stTLE.sLine2);

        //    cout<<tmpSGP4<<endl;
        //    for(int i=0;i<100;++i)
        //    {
        //        cout<<setprecision(6)<<tmpSGP4.CalPV(58909.0000000000000000)<<endl;
        //    }

        vKepler = tmpSGP4.ClassicalElements();
        Satellite_Element tmpElement;
        tmpElement.elemType = SAT_TWOBODY;
        tmpElement.stKepler.dA = vKepler(0);
        tmpElement.stKepler.dE = vKepler(1);
        tmpElement.stKepler.dI = vKepler(2);
        tmpElement.stKepler.dRAAN = vKepler(3);
        tmpElement.stKepler.dW = vKepler(4);
        tmpElement.stKepler.dMA = vKepler(5);
        vector<Satellite_Element> vOut = CreateConstellatory(tmpElement,5,6,1,D2PI);

        CDate dataBJ(tmpSGP4.GetTLEEpoch(),BJ);

        int nYear,nMonth,nDay,nHour,nMinute;
        double dSeconds;
        dataBJ.GetDate(nYear,nMonth,nDay,nHour,nMinute,dSeconds);
        cout<<dataBJ<<endl;
        for(int nIndex=0,nSize=vOut.size();nIndex<nSize;++nIndex)
        {
            const Satellite_Element& one = vOut[nIndex];
            cout<<"-------------"<<nIndex<<"-------------\n";
            PrintDegreeElements(Math::CVector(one.stKepler.dA,one.stKepler.dE,one.stKepler.dI,
                                             one.stKepler.dRAAN,one.stKepler.dW,one.stKepler.dMA));
        }


        cout<<"=============================\n";
        PrintDegreeElements(vKepler);
        cout<<"DMJD:\t"<<tmpSGP4.GetTLEEpoch()<<endl;

        char tleOut[2][73];
        CDate dataTemp(2020,3,1,0,0,0,UTC);
        vKepler(0)=6814585.9394080322;
        vKepler(1)=0.00029999999999999997;
        vKepler(2)=0.69868322484136203;
        vKepler(3)=5.1470178520333256;
        vKepler(4)=0.88560449707145072;
        vKepler(5)=4.2943616805810239;

        Satellite::CKepler::Classical2TLE(vKepler,dataTemp.GetJD(),90103,tleOut);
        cout<<tleOut[0]<<tleOut[1]<<endl;

        tmpSGP4.SetTLE(tleOut[0],tleOut[1]);
        cout<<tmpSGP4<<endl;

        cout<<setprecision(6)<<tmpSGP4.CalPV(58909.0000000000000000)<<endl;

        vKepler = tmpSGP4.ClassicalElements();
        cout<<"=============================\n";
        PrintDegreeElements(vKepler);
        cout<<"DMJD:\t"<<tmpSGP4.GetTLEEpoch()<<endl;
    }

    /// 测试
    if(1)
    {
        Satellite_Element tmpElement=SampleTwoBody(15);

        const BJTime endTime=tmpElement.stKepler.stEpoch;

        SatellitePos pos;
        clock_t begine = clock();
        TwoBody(tmpElement.stKepler.stEpoch,endTime,60,tmpElement.stKepler,pos);
        clock_t end = clock();
        std::cout<<double (end-begine)/CLOCKS_PER_SEC<<std::endl;
        std::cout<<pos.vECF.size()<<endl;
        if(pos.vJ2000.empty() || pos.vECF.empty() || pos.vLLA.empty()) return 1;
        for(const std::vector<PV>* states:{&pos.vJ2000,&pos.vECF})
            for(const PV* state:{&states->front(),&states->back()})
                cout<<setprecision(16)<<setw(25)<<state->stP.dX<<','<<state->stP.dY<<','<<state->stP.dZ<<endl;
        cout<<"LLA:"<<pos.vLLA.front().dX<<','<<pos.vLLA.front().dY<<','<<pos.vLLA.front().dZ<<endl;
        double dX(-4.1283223155120395E7),dY(8587564.931477092),dZ(71438.5903900467);
        double dL,dB,dLat;
        GisMath::XYZ2LBH(dX,dY,dZ,dL,dB,dLat);
        std::cout<<dL*DR2D<<','<<dB*DR2D<<','<<dLat<<std::endl;

        Satellite::CSGP4 time("1 41886U 16078C   21102.11088259  .00000442  00000-0  24494-4 0  9996","2 41886  34.9600 357.9085 0015283 204.3567 155.6423 15.15463304239455");
        double dDouble = time.GetTLEEpoch();
        CDate data(dDouble,BJ);
        cout<<data<<endl;

//        CDate data(2021,3,2,8,0,0);
        CTimeSys timeSys(data);

        std::cout<<setw(25)<<Aerospace::CJPLEphemeris::GetInstance()->GetSunPos(timeSys.GetTT());
        std::cout<<setw(25)<<Aerospace::CJPLEphemeris::GetInstance()->GetMoonPos(timeSys.GetTT());

        std::cout<<setprecision(11)<<setw(20)<<CCoorSys::J20002ECF(dDouble)<<std::endl;

        Math::CVector vJ2000(pos.vJ2000[0].stP.dX,pos.vJ2000[0].stP.dY,pos.vJ2000[0].stP.dZ);
        CDate testData(pos.stStart.nYear,pos.stStart.uMonth,pos.stStart.uDay,
                       pos.stStart.uHour,pos.stStart.uMinute,pos.stStart.uSecond+pos.stStart.uMSecond/1000.,BJ);
        Math::CVector vICRF = CCoorSys::J20002MOD(testData.GetMJD()) * vJ2000;
        std::cout<<setprecision(11)<<setw(25)<<vICRF<<std::endl;
        vICRF = CCoorSys::J20002TOD(testData.GetMJD()) * vJ2000;
        std::cout<<setprecision(11)<<setw(25)<<vICRF<<std::endl;
        vICRF = CCoorSys::J20002TEME(testData.GetMJD()) * vJ2000;
        std::cout<<setprecision(11)<<setw(25)<<vICRF<<std::endl;

////        CDate testData(2009,1,1,4,0,0,UTC);

        Math::CVector vTest(6678140,0,28.5*DD2R,0,0,0);
        Satellite::CJ2 j2(6678140,0,28.5*DD2R,0,0,0);
//        for(int i=0;i<86400;++i)
        {
            std::cout<<setprecision(11)<<setw(25)<<j2.CalPV(0)<<endl;
            std::cout<<setprecision(11)<<setw(25)<<j2.CalPV(86400)<<endl;
        }
//        vJ2000.Set(-4953.733255,-3936.230829,-2136.381869);
//        vICRF = CCoorSys::TEME2ECF(testData.GetMJD()) * vJ2000;
//        std::cout<<setprecision(11)<<setw(20)<<vICRF<<std::endl;
    }

//     ifstream inputFile("gps-ops.txt");

//     char sBuffer[75];

//     vector<Satellite_Element> vAllSatellite;
//     Satellite_Element tmpSatellite;
//     tmpSatellite.elemType = SAT_TLE;

//     while(inputFile)
//     {
//         inputFile.getline(sBuffer,sizeof(sBuffer));
//         inputFile.getline(sBuffer,sizeof(sBuffer));
//         tmpSatellite.stTLE.sLine1 = sBuffer;
//         inputFile.getline(sBuffer,sizeof (sBuffer));
//         tmpSatellite.stTLE.sLine2 = sBuffer;
//         if(!tmpSatellite.stTLE.sLine1.empty() && !tmpSatellite.stTLE.sLine2.empty())
//         {
//             vAllSatellite.push_back(tmpSatellite);
//         }
//     }

//     vector<double> vResultPDOP = CalPDOP(vAllSatellite,startTime,endTime,60000,goundPos);

//     for(nIndex=0,nSize=vResultPDOP.size();nIndex<nSize;++nIndex)
//     {
//         cout<<"PDOP:"<<vResultPDOP[nIndex]<<endl;
//     }

//    CVector vPos(121.20115022222222*DD2R,23.15952908814338*DD2R,536.6220480057327);
//    CVector vStation(121.20115022222222*DD2R,23.078261805555556*DD2R,289);

//    CVector vPos3D(3),vStation3D(3),vLocal3D(3);
//    GisMath::LBH2XYZ(vPos,vPos3D);
//    GisMath::LBH2XYZ(vStation,vStation3D);

//    CVector vGlobal(vPos3D-vStation3D);
//    GisMath::GLOBAL2LOCAL(vStation(0),vStation(1),vGlobal,vLocal3D);

//    cout<<setprecision(6)<<setw(12)<<vLocal3D;

//    CDate mjBein(2020,3,2,1,0,0,UTC);
//    Satellite::CSGP4 spg41("1 91001U          20061.66666667 -.00000001  00000-0 -13106-2 0 00008",
//                          "2 91001 045.0073 000.0048 0004655 268.5152 091.4846 07.15404217000017"),
//            sgp42("1 91004U          20061.66666667 -.00000001  00000-0 -28120-2 0 00003",
//                  "2 91004 045.0073 180.0049 0004655 268.5153 091.4845 07.15404212000015");

//    double dMJD = mjBein.GetMJD();
//    bool bIsVisible=false;
//    bool bChanged=false;

//    Pos pv1,pv2;

//    CVector vPV;
//    int nIndex=1;
//    for(int i=0;i<86400;++i)
//    {
//        vPV = spg41.CalPV(dMJD+i*SECDAY);
//        pv1.dX = vPV(0);
//        pv1.dY = vPV(1);
//        pv1.dZ = vPV(2);

//        vPV = sgp42.CalPV(dMJD+i*SECDAY);
//        pv2.dX = vPV(0);
//        pv2.dY = vPV(1);
//        pv2.dZ = vPV(2);

//        if(bChanged != (bIsVisible = !InsertEarth(pv1,pv2)))
//        {
//            bChanged = bIsVisible;
//            if(bChanged)
//            {
//                cout<<nIndex<<'\t'<<CDate(dMJD+i*SECDAY,UTC)<<'\t';
//            }
//            else
//            {
//                cout<<CDate(dMJD+i*SECDAY,UTC)<<endl;
//                ++nIndex;
//            }
//        }
//    }
//    GisMath::InitGis(GisMath::WGS_84);

//    Math::CVector vEye(3);
//    Math::CVector vDir(3);
//    Math::CVector vOut(3);

//    vDir(0) = tan(1*DD2R);
//    vDir(1) = vDir(0);
//    vDir(2) = 1;
//    if(GisMath::CalLineInterEarth(vEye,vDir,vOut))
//    {
//        cout<<setw(20)<<vOut<<endl;
//    }
//    double dEarth_a(6378137);
//    double dEarth_b(6356752.314245179);
//    vDir(0) = 1.;
//    vDir(1) = 0.;
//    vDir(2) = 0.;
//    cout<<dEarth_a<<endl;
//    if(GisMath::CalLineInterEarth(vEye,vDir,vOut))
//    {
//        cout<<setw(20)<<vOut<<endl;
//    }



    /// 释放资源
    CloseSatelliteToolKit();
    return 0;
}
