//*****************************************************************************
#ifndef RADARCLASSES_H
#define RADARCLASSES_H
//*****************************************************************************

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <stdarg.h>
#include <math.h>
#include <iostream>
#include <string>
#include <vector>


//*****************************************************************************
using namespace std;

//*****************************************************************************

#define DATAERROR -9999
#define MISSINGDATAVALUE 9999

//*****************************************************************************
const double    PI=3.14159265;
//*****************************************************************************

template <class T>
class clssRadarVolScan;

template <class T>
class clssRadarDataInOut;

//*****************************************************************************

enum RadarData_t { DBZ, VEL, WIDTH, ZDR, DBT, NODATA };

enum RadarSweep_t { PPI, RHI, CAPPI, 
                 C_PPI, Ci_RHI, Ci_CAPPI,
                 C_3D, 
                 HProj_PPI,
                 NONE 
               };

enum Coordinate_t { AZIMUTH, ELEVATION, R, X, Y, Z, H };

const char CoordinateName[7][10]= { "AZIMUTH", "ELEVATION", "R", "X", "Y", "Z", "H" };

const char DataName[6][7]= { "DBZ", "VEL", "WIDTH", "ZDR", "DBT", "NODATA" };

const char RadarSweepName[9][10]= { "PPI", "RHI", "CAPPI", 
                                  "C_PPI", "Ci_RHI", "Ci_CAPPI",
                                  "C_3D", 
                                  "HProj_PPI",
                                  "NONE" 
                                };

const char Coordinate3dName[9][3][10]= {
                                       {"azimuth", "elevation", "r"}, //PPI
                                       {"azimuth", "elevation", "r"}, //RHI
                                       {"x", "y", "h"},               //CAPPI
                                       {"x", "y", "elevation"},       //C_PPI
                                       {"azimuth", "r", "h"},         //Ci_RHI
                                       {"azimuth", "r", "h"},         //Ci_CAPP
                                       {"x", "y", "z"},               //C_3D 
                                       {"x", "y", "elevation"},    // HProj_PPI
                                       { "none", "none", "none"}
                                      };

const Coordinate_t CoordSystem[8][3]={
                                        { AZIMUTH, ELEVATION, R}, //PPI
                                        { AZIMUTH, ELEVATION, R}, //RHI
                                        { X, Y, H},               //CAPPI
                                        { X, Y, ELEVATION},       //C_PPI
                                        { AZIMUTH, R, H},         //Ci_RHI
                                        { AZIMUTH, R, H},         //Ci_CAPP
                                        { X, Y, Z},                //C_3D 
                                        { X, Y, ELEVATION}        // HProj_PPI
                                       };

const int  FixedCoordinate[8] =  {1, 0, 2, 2, 0, 2, 2, 2};
const int SecondCoordinate[8] =  {2, 2, 0, 0, 1, 1, 0, 0};
const int  FirstCoordinate[8] =  {0, 1, 1, 1, 2, 0, 1, 1};
//*****************************************************************************

typedef struct radar_st {
    // - site
    char     name[41];
    int      iwmo;
    double   longitude;
    double   latitude;
    double   ground_hieght;
    double   tower_hieght;
    // - characteristics
    double   transm_freq;
    double   w_lengh; //  [m]
    double   beamwidth; // [deg]
    double   pik_power;
    double   mean_power;
    int      polarisation; // 0: horizontal, 1: vertical, 4: double
    double   gain;
    float    sensibility;
    float    constant;
    // - signal processing
    int      side_lob;     // suppressino of side lobs
    int      polariz_decoup;
    int      echo_treatm;
    // - antena rotaion
    double   azim_velocity;
    double   elev_velocity;
    double   azim_error;
    double   elev_error;
    double   rotation_sens;
    // - signal 
    double   PRF;
    double   puls_width;
    // - range averaginag
    int      range_ave;
    int      samples;
    // - other
    char     radarsystem[51];
    char     radarsoftware[101];

} radar_t;


#pragma pack(push)
#pragma pack(1) 

typedef struct radartime_st {
    int year;
    int month;
    int day;
    int hour;
    int minute;
    int second;
} radartime_t;

typedef struct flags_st{

    int is_nodata; 
    int is_blocked; 
    int block_percent;
    int is_seaclutter; 
    int is_groundclutter; 
    int is_otherclutter; 
    int clutter_probability;

} flags_t;

typedef struct reflectivity_flags_st{
    int is_drizzle; 
    int is_rain; 
    int is_largedrops; 
    int is_rainhail; 
    int is_sleet; 
    int is_hail; 
    int is_drysnow; 
    int is_slush; 
    int is_crystals; 

} reflectivity_flags_t;
#pragma pack(pop)

/******************************************************************************/

class clssRadarSweepGeometry
{   //======================//
 

private:

    RadarSweep_t     s_ty;
    int              fixed;
    int              n_point[3];
    bool             equidist[3], isOK[3];
    double           qmin[3],     qmax[3],    dq[3];
    double             *q[3],  *qdiff[3]; 
    double           *q_f,        *q_l; 
    int              *indx_f,     *length;

    void SecondAxis(int i);
protected:
   void Initialize(int i);
   void Initialize();
   void Clean( int i);
   void Clean();
   
public:
    clssRadarSweepGeometry();
    ~clssRadarSweepGeometry();

    void swt(RadarSweep_t s_ty);
    void Q(Coordinate_t c, double qmin, double qmax, double dq,int n_point);
    void Q(Coordinate_t c1,double q1min, double q1max, double dq1,int n_point1,
          Coordinate_t c2, double q2min, double q2max, double dq2,int n_point2,
          Coordinate_t c3, double q3);
    void Q(RadarSweep_t s_ty,
           Coordinate_t c1,double q1min, double q1max, double dq1,int n_point1,
           Coordinate_t c2, double q2min, double q2max, double dq2,int n_point2,
           Coordinate_t c3, double q3 );
    void Q(double q1min, double q1max, double dq1,int n_point1,
           double q2min, double q2max, double dq2,int n_point2,
           double q3);
    void Q(RadarSweep_t s_ty,
           double q1min, double q1max, double dq1,int n_point1,
           double q2min, double q2max, double dq2,int n_point2,
           double q3 );

    void Q(Coordinate_t c, double *q, int n_point);
    void Q( double *q1, int n_point1,
            double *q2, int n_point2,
            double q3);
    void Q(RadarSweep_t s_ty,
            double *q1, int n_point1,
            double *q2, int n_point2,
            double q3);

    void Q(Coordinate_t c, double q);

    void SecQEnds( double *qf, int *n);
    void SecQEnds( int *ifi, int *n_point );

    RadarSweep_t swt();
    double Qmin(Coordinate_t c);
    double Qmax(Coordinate_t c);
    double Qstep(Coordinate_t c);
    int    Qn_point(Coordinate_t c);
    double *Qpoints(Coordinate_t c);
    double *SecQ_begin( );
    int    *SecQ_length( );
    int    *SecQ_first( );

    void ListCoordAxes();
    void PrintPoints(Coordinate_t c);
    void Description(Coordinate_t c);
    void Description();    

    clssRadarSweepGeometry & operator=( const clssRadarSweepGeometry & );
    
    void HeightIndex(int **jh, float *hj, float e, float rmin, float dr, float lat, int nh, float h0);
};

/******************************************************************************/
template < class T >
class clssRadarDataType
{   //==============//
 
private:
    RadarData_t daty;
    // V: physical value, dBZ, m/s, ...
    // n: coded value
    // 1. model: V = alpha*n + beta 
    // 2. model: V = slope*(n - offset)
    float       minval;        // Vi: min. vlue 
    float       maxval;        // Vx: max. value
    float       slope;         //  slope = alpha = (Vx - Vi)/(nx-ni)
    float       offset;        // 0=alpha*offs + beta
    float       increment;     // increment = beta = Vi-aplpha*ni
    T           mincode;       // ni: min. code
    T           maxcode;       // nx: max. code
    T           no_data_val;

protected:

public:

 clssRadarDataType();

 virtual void Initialize();

 virtual void Code_params_1(RadarData_t dty, float slp,T offs,T min_c,T max_c,T noDat);
 virtual void Code_params_2(RadarData_t dty,float min_v, float max_v, T min_c,T max_c, T noDat);

 virtual float Code2Val( T n);
 virtual T Val2Code( float  v);
 virtual float* Code2Val(float **v, T *n,  unsigned int l);
 virtual T* Val2Code(T **n, float *v,  unsigned int l);
 virtual RadarData_t RDT();
 virtual T NoData(){return(no_data_val);};


 virtual const char* PrintType();
 virtual void PrintCodeParams();
 T MinCode();
 T MaxCode();
 float MinValue();
 float MaxValue();
 float Slope();
 float Offset();

 clssRadarDataType& operator=( clssRadarDataType< T > &);

};
/******************************************************************************/
template < class T >
class clssRadarData
{   //==============//
 
private:
    int      size;
    T*       data;
    int*     no_data_flag;
    int*     rain_flag;
    float*   values;
    T code;

protected:
 virtual void  Initialize();
// virtual int   OpenData( unsigned int l);
 virtual void  Clean();
 virtual void  CleanData();
public:

 clssRadarDataType<T>  RadarDataType;

 clssRadarData();
 ~clssRadarData();

 virtual void PutData(T *n, unsigned int l);
 virtual T* GetData(T **n, unsigned int l);
 virtual void PutValues(float *v, unsigned int l);
 virtual int  Getsize(){return(size);};
 virtual float* GetValues(float **v, unsigned int l);
 int BufferSize(){ return(size);};
 void PrintVals( int n, int l1, int l2);
 virtual void PrintFrequencies();
 virtual void Frequencies(int **f, T** x, int *n);

// clssRadarData& operator=( clssRadarData<T> & );
 clssRadarData& operator=(clssRadarData<char>&);
 clssRadarData& operator=(clssRadarData<unsigned char>&);
 clssRadarData& operator=( clssRadarData< short>&);
 clssRadarData& operator=( clssRadarData<unsigned  short>&);
 clssRadarData& operator=( clssRadarData< int>&);
 clssRadarData& operator=( clssRadarData<unsigned  int>&);
 clssRadarData& operator=( clssRadarData< long>&);
 clssRadarData& operator=( clssRadarData<unsigned  long>&);
 clssRadarData& operator=( clssRadarData< float>&);
 clssRadarData& operator=( clssRadarData< double>&);
 clssRadarData& operator=( clssRadarData<long  double>&);
 T& operator[](int i);            
};
/******************************************************************************/
template < class T >
class clssRadarSweep
{   //==============//
 
private:

    clssRadarSweepGeometry           __geometry;
    vector< clssRadarDataType<T>* >  data_type_list;
    vector< clssRadarData<T>* >      data_list;
    clssRadarData<T>                *data;

protected:

    radartime_t   start_time;
    radartime_t   end_time;
    float         _angular_velocity;  //[deg/s]

    clssRadarData<T> *ChGeometry(clssRadarData<T>**, clssRadarData<T>&, clssRadarSweepGeometry &);

    clssRadarData<T> *PPItransform(clssRadarData<T>**,clssRadarData<T>&,clssRadarSweepGeometry &);
    clssRadarData<T> *ppi2hppi(clssRadarData<T>**,clssRadarData<T>&,clssRadarSweepGeometry &);

    clssRadarData<T> *RHItransform(clssRadarData<T>**,clssRadarData<T>&,clssRadarSweepGeometry & );

    void CleanData();
    void Clean();
    void Copy();

public:


 clssRadarSweep();
 ~clssRadarSweep();

 virtual clssRadarDataType<T>&  AddRadarDatType(clssRadarDataType<T> &);
 virtual clssRadarData<T>& AddRadarData(clssRadarData<T>& );
 void PutTimes( radartime_t   start_t, radartime_t   end_t, float omega);
 int NumberOfRDT(); // Number of radar data types.
 clssRadarSweepGeometry& Geometry();

 clssRadarDataType<T>& operator=(clssRadarDataType<T> & );
 clssRadarSweepGeometry& operator=(clssRadarSweepGeometry& );

 void Opis();
 void Opis(RadarData_t ty);
 void PrintFrequncy();
 float AngularVelocity(); // [deg/s]

 clssRadarData<T>& operator=(clssRadarData<char>&);
 clssRadarData<T>& operator=( clssRadarData<unsigned char>&);
 clssRadarData<T>& operator=( clssRadarData< short>&);
 clssRadarData<T>& operator=( clssRadarData<unsigned  short>&);
 clssRadarData<T>& operator=( clssRadarData< int>&);
 clssRadarData<T>& operator=( clssRadarData<unsigned  int>&);
 clssRadarData<T>& operator=( clssRadarData< long>&);
 clssRadarData<T>& operator=( clssRadarData<unsigned  long>&);
 clssRadarData<T>& operator=( clssRadarData< float>&);
 clssRadarData<T>& operator=( clssRadarData< double>&);
 clssRadarData<T>& operator=( clssRadarData<long  double>&);

 clssRadarSweep& operator=(clssRadarSweep<char>&);
 clssRadarSweep& operator=( clssRadarSweep<unsigned char>&);
 clssRadarSweep& operator=( clssRadarSweep< short>&);
 clssRadarSweep& operator=( clssRadarSweep<unsigned  short>&);
 clssRadarSweep& operator=( clssRadarSweep< int>&);
 clssRadarSweep& operator=( clssRadarSweep<unsigned  int>&);
 clssRadarSweep& operator=( clssRadarSweep< long>&);
 clssRadarSweep& operator=( clssRadarSweep<unsigned  long>&);
 clssRadarSweep& operator=( clssRadarSweep< float>&);
 clssRadarSweep& operator=( clssRadarSweep< double>&);
 clssRadarSweep& operator=( clssRadarSweep<long  double>&);

 clssRadarSweep& operator=( clssRadarVolScan<char>&);
 clssRadarSweep& operator=( clssRadarVolScan<unsigned char>&);
 clssRadarSweep& operator=( clssRadarVolScan< short>&);
 clssRadarSweep& operator=( clssRadarVolScan<unsigned  short>&);
 clssRadarSweep& operator=( clssRadarVolScan< int>&);
 clssRadarSweep& operator=( clssRadarVolScan<unsigned  int>&);
 clssRadarSweep& operator=( clssRadarVolScan< long>&);
 clssRadarSweep& operator=( clssRadarVolScan<unsigned  long>&);
 clssRadarSweep& operator=( clssRadarVolScan< float>&);
 clssRadarSweep& operator=( clssRadarVolScan< double>&);
 clssRadarSweep& operator=( clssRadarVolScan<long  double>&);

 clssRadarData<T>& operator[](RadarData_t ty); // Get of type ty, if they exist in sweep. 
 clssRadarData<T>& operator[](int i);          // Get data of different dypes in order of saving them in sweep.

};
/******************************************************************************/
template < class T >
class clssRadarVolScan
{   //==============//
private:
    RadarSweep_t     s_ty;
    vector<clssRadarSweepGeometry*> __geometry;

    radar_t __radar; 
    vector<clssRadarSweep<T> *> __sweep;
    vector< clssRadarDataType<T>* >  data_type_list;
   
    clssRadarSweep<T> * one_sweep;
    T                 **one_data;
    clssRadarDataType< T >* one_rdt;

    radartime_t   start_time;
    radartime_t   end_time;
protected:
    virtual void ChGeometry(clssRadarVolScan<char>&){};
    virtual void ChGeometry( clssRadarVolScan<unsigned char>&){};
    virtual void ChGeometry( clssRadarVolScan< short>&){};
    virtual void ChGeometry( clssRadarVolScan<unsigned  short>&){};
    virtual void ChGeometry( clssRadarVolScan< int>&){};
    virtual void ChGeometry( clssRadarVolScan<unsigned  int>&){};
    virtual void ChGeometry( clssRadarVolScan< long>&){};
    virtual void ChGeometry( clssRadarVolScan<unsigned  long>&){};
    virtual void ChGeometry( clssRadarVolScan< float>&){};
    virtual void ChGeometry( clssRadarVolScan< double>&){};
    virtual void ChGeometry( clssRadarVolScan<long  double>&){};
public:

    ~clssRadarVolScan();
    void GeometryType(RadarSweep_t s_ty);
    void PutTimes( radartime_t   start_t, radartime_t   end_t );
    void PutSweep(clssRadarSweep<T> &);
    virtual int  Read(int args, char **argv);
    virtual int Write(int args, char **argv);
    RadarSweep_t GeometryType();
    radar_t& Radar();
    int NumberOfSweeps();
    int NumberOfKnownDataTypes();
    radartime_t &GetStartTime();
    radartime_t &GetEndTime();

 virtual clssRadarDataType<T>&  AddRadarDatType(clssRadarDataType<T> &);

 radar_t & operator=( const radar_t &);

 clssRadarVolScan& operator=(clssRadarVolScan<char>&);
 clssRadarVolScan& operator=( clssRadarVolScan<unsigned char>&);
 clssRadarVolScan& operator=( clssRadarVolScan< short>&);
 clssRadarVolScan& operator=( clssRadarVolScan<unsigned  short>&);
 clssRadarVolScan& operator=( clssRadarVolScan< int>&);
 clssRadarVolScan& operator=( clssRadarVolScan<unsigned  int>&);
 clssRadarVolScan& operator=( clssRadarVolScan< long>&);
 clssRadarVolScan& operator=( clssRadarVolScan<unsigned  long>&);
 clssRadarVolScan& operator=( clssRadarVolScan< float>&);
 clssRadarVolScan& operator=( clssRadarVolScan< double>&);
 clssRadarVolScan& operator=( clssRadarVolScan<long  double>&);

 clssRadarSweep<T>& operator=(clssRadarSweep<char>&);
 clssRadarSweep<T>& operator=( clssRadarSweep<unsigned char>&);
 clssRadarSweep<T>& operator=( clssRadarSweep< short>&);
 clssRadarSweep<T>& operator=( clssRadarSweep<unsigned  short>&);
 clssRadarSweep<T>& operator=( clssRadarSweep< int>&);
 clssRadarSweep<T>& operator=( clssRadarSweep<unsigned  int>&);
 clssRadarSweep<T>& operator=( clssRadarSweep< long>&);
 clssRadarSweep<T>& operator=( clssRadarSweep<unsigned  long>&);
 clssRadarSweep<T>& operator=( clssRadarSweep< float>&);
 clssRadarSweep<T>& operator=( clssRadarSweep< double>&);
 clssRadarSweep<T>& operator=( clssRadarSweep<long  double>&);

 clssRadarSweep<T>& operator[](int i);

};
/******************************************************************************/
template < class T >
class clssRadarNetwork
{   //==============//
private:
    vector< radar_t* >                 __radar_list;
    clssRadarSweepGeometry             __Geometry;
   vector< clssRadarDataType<T>* >    data_type_list;
    vector< clssRadarVolScan<T> *>     __data;
protected:
public:
};
/******************************************************************************/
template < class T >
class clssRadarDataOutput
{   //==============//
private:
protected:
    int __nx,  __ny; 
    clssRadarVolScan < T > *__volscn;
    clssRadarSweep < T > *__sweep;
    clssRadarData < T > *__data;
    char                  __filen[255];
    FILE                  *F_xy;
    RadarData_t           fixedType;
    int                   fixedSweep;
    vector< clssRadarDataType<T>* >  data_type_list;
//    virtual int Write();
public:
    clssRadarDataOutput();

   virtual int Write();
   virtual int Write(int i){};
   virtual int Write(const char *dir, const char *filename);
   virtual clssRadarVolScan < T >& volscn();
   virtual clssRadarDataType<T>&  AddRadarDatType(clssRadarDataType<T> &);

   virtual  clssRadarDataOutput& operator=( clssRadarData<char>&);
   virtual  clssRadarDataOutput& operator=( clssRadarData<unsigned char>&);
   virtual  clssRadarDataOutput& operator=( clssRadarData< short>&);
   virtual  clssRadarDataOutput& operator=( clssRadarData<unsigned  short>&);
   virtual  clssRadarDataOutput& operator=( clssRadarData< int>&);
   virtual  clssRadarDataOutput& operator=( clssRadarData<unsigned  int>&);
   virtual  clssRadarDataOutput& operator=( clssRadarData< long>&);
   virtual  clssRadarDataOutput& operator=( clssRadarData<unsigned  long>&);
   virtual  clssRadarDataOutput& operator=( clssRadarData< double>&);
   virtual  clssRadarDataOutput& operator=( clssRadarData<long  double>&);

   virtual  clssRadarDataOutput& operator=( clssRadarSweep<char>&);
   virtual  clssRadarDataOutput& operator=( clssRadarSweep<unsigned char>&);
   virtual  clssRadarDataOutput& operator=( clssRadarSweep< short>&);
   virtual  clssRadarDataOutput& operator=( clssRadarSweep<unsigned  short>&);
   virtual  clssRadarDataOutput& operator=( clssRadarSweep< int>&);
   virtual  clssRadarDataOutput& operator=( clssRadarSweep<unsigned  int>&);
   virtual  clssRadarDataOutput& operator=( clssRadarSweep< long>&);
   virtual clssRadarDataOutput& operator=( clssRadarSweep<unsigned  long>&);
   virtual  clssRadarDataOutput& operator=( clssRadarSweep< float>&);
   virtual  clssRadarDataOutput& operator=( clssRadarSweep< double>&);
   virtual  clssRadarDataOutput& operator=( clssRadarSweep<long  double>&);

   virtual  clssRadarVolScan<T>& operator=( clssRadarVolScan<char>&);
   virtual  clssRadarVolScan<T>& operator=( clssRadarVolScan<unsigned char>&);
   virtual  clssRadarVolScan<T>& operator=( clssRadarVolScan< short>&);
   virtual clssRadarVolScan<T>& operator=( clssRadarVolScan<unsigned  short>&);
   virtual clssRadarVolScan<T>& operator=( clssRadarVolScan< int>&);
   virtual clssRadarVolScan<T>& operator=( clssRadarVolScan<unsigned  int>&);
   virtual clssRadarVolScan<T>& operator=( clssRadarVolScan< long>&);
   virtual clssRadarVolScan<T>& operator=( clssRadarVolScan<unsigned  long>&);
   virtual  clssRadarVolScan<T>& operator=( clssRadarVolScan< float>&);
   virtual clssRadarVolScan<T>& operator=( clssRadarVolScan< double>&);
   virtual clssRadarVolScan<T>& operator=( clssRadarVolScan<long  double>&);

   virtual clssRadarDataOutput& operator[](RadarData_t ty); // Namjesta na tip 
   virtual clssRadarDataOutput& operator[](int i);          // Po redu upisa 

};
/******************************************************************************/
template < class T >
class clssHorizontalProjection: public clssRadarDataOutput<T>
{   //==============//
private:
    
protected:
public:

 clssHorizontalProjection(){};
 clssHorizontalProjection(int nx, int ny );

// virtual int Write();
// virtual int Write(int i);
// virtual int Write(const char *dir, const char *filename);
// virtual clssRadarVolScan < T >& volscn();

virtual clssRadarVolScan<T>& operator=( clssRadarVolScan<char>&);
virtual clssRadarVolScan<T>& operator=( clssRadarVolScan<unsigned char>&);
virtual clssRadarVolScan<T>& operator=( clssRadarVolScan< short>&);
virtual clssRadarVolScan<T>& operator=(clssRadarVolScan<unsigned  short>&);
virtual clssRadarVolScan<T>& operator=( clssRadarVolScan< int>&);
virtual clssRadarVolScan<T>& operator=( clssRadarVolScan<unsigned  int>&);
virtual clssRadarVolScan<T>& operator=( clssRadarVolScan< long>&);
virtual clssRadarVolScan<T>& operator=( clssRadarVolScan<unsigned  long>&);
virtual clssRadarVolScan<T>& operator=( clssRadarVolScan< float>&);
virtual clssRadarVolScan<T>& operator=( clssRadarVolScan< double>&);
virtual clssRadarVolScan<T>& operator=( clssRadarVolScan<long  double>&);


};
/******************************************************************************/
template < class T >
class clssConrad : public clssHorizontalProjection<T>
{   //==============//
private:
protected:
public:

 //clssConrad();
 clssConrad(int nx, int ny );

 virtual int Write();
 virtual int Write(const char *dir, const char *filename);

using clssHorizontalProjection<T>::operator=;

};
/******************************************************************************/
template < class T >
class clssGnuPlot : public clssHorizontalProjection<T>
{   //==============//
private:
    char                   __filen[255];
    FILE                   *F_xy;
    
protected:
int printGNU(FILE* F, int Lx, int Ly, T **data);
public:

 clssGnuPlot(int nx, int ny );

 virtual int Write();
 virtual int Write(int i);
 virtual int Write(const char *dir, const char *filename);

using clssHorizontalProjection<T>::operator=;

};

#endif
