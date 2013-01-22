//---------------------------------------------------------------------------//
template < class T >
clssRadarVolScan<T>::~clssRadarVolScan()
{
    clssRadarSweep<T> *rs;
    for (int i=0;i <__sweep.size();i++)
    {
        rs = __sweep[i];
        delete rs;
    }
    __sweep.clear();
}
//---------------------------------------------------------------------------//
template < class T >
int  clssRadarVolScan<T>::Read(int args, char **argv)
{
}
//---------------------------------------------------------------------------//
template < class T >
int clssRadarVolScan<T>::Write(int args, char **argv)
{
}
//---------------------------------------------------------------------------//
template < class T >
radar_t&  clssRadarVolScan<T>::Radar()
{
    return(this->__radar);
}
//---------------------------------------------------------------------------//
template < class T >
RadarSweep_t  clssRadarVolScan<T>::GeometryType()
{
    return( this->s_ty );
}
//---------------------------------------------------------------------------//
template < class T >
int  clssRadarVolScan<T>::NumberOfSweeps()
{
    return( this->__sweep.size() );
}
//---------------------------------------------------------------------------//
template < class T >
radartime_t &  clssRadarVolScan<T>::GetStartTime()
{
    return( this->start_time );
}
//---------------------------------------------------------------------------//
template < class T >
radartime_t &  clssRadarVolScan<T>::GetEndTime()
{
    return( this->end_time );
}
//---------------------------------------------------------------------------//
template < class T >
clssRadarDataType<T>& clssRadarVolScan<T>::AddRadarDatType(clssRadarDataType<T> &rdty)
{
    unsigned int           t;
    clssRadarDataType<T>  *daty;

    for ( t =0; t < data_type_list.size();t++ )
    if (data_type_list[t]->RDT() == rdty.RDT() )
    break;
    if ( t == data_type_list.size() )
    {
        daty = new clssRadarDataType<T>;
        *daty = rdty;
        data_type_list.push_back(daty);
    }
    else
    {
        daty= data_type_list[t];
        daty = data_type_list[t];
        *daty = rdty;
        data_type_list[t]= daty;
    }

    return(*daty);
}
//---------------------------------------------------------------------------//
/*
template < class T >
 void clssRadarVolScan<T>::ABC( clssRadarSweep<T> &sw)
{
}
*/
//---------------------------------------------------------------------------//
template < class T >
 void clssRadarVolScan<T>::PutTimes( radartime_t  start_t, radartime_t end_t )
{
    start_time.year=start_t.year;
    start_time.month=start_t.month;
    start_time.day=start_t.day;
    start_time.hour=start_t.hour;
    start_time.minute=start_t.minute;
    start_time.second=start_t.second;

    end_time.year=end_t.year;
    end_time.month=end_t.month;
    end_time.day=end_t.day;
    end_time.hour=end_t.hour;
    end_time.minute=end_t.minute;
    end_time.second=end_t.second;

 
}
//---------------------------------------------------------------------------//
template < class T >
 void clssRadarVolScan<T>::PutSweep( clssRadarSweep<T> &sw)
{
    clssRadarData<T> rd;
    one_rdt = new clssRadarDataType<T>;
    one_sweep   = new clssRadarSweep<T>;
    one_data = (T**) calloc(1,sizeof(T*));

    *one_sweep=sw.Geometry();
    for (int i=0; i < sw.NumberOfRDT(); i++ )
    {
        *one_rdt = sw[i].RadarDataType;
        data_type_list.push_back(one_rdt);
        rd.RadarDataType = *one_rdt;
        *one_data =(T*) calloc( sw[i].BufferSize(), sizeof(T));
        sw[i].GetData( one_data,sw[i].BufferSize() );
        rd.PutData( *one_data, sw[i].BufferSize() );
        free(*one_data);
        one_sweep->AddRadarDatType(*one_rdt);
        one_sweep->AddRadarData(rd);
    }
    __sweep.push_back(one_sweep);
}
//---------------------------------------------------------------------------//
template < class T >
 radar_t & clssRadarVolScan<T>::operator=( const radar_t &r)
{
    __radar.iwmo = r.iwmo;
    __radar.longitude = r.longitude;
    __radar.latitude = r.latitude;
    __radar.ground_hieght = r.ground_hieght;
    __radar.tower_hieght = r.tower_hieght;
    __radar.polarisation = r.polarisation; // 0: horizontal, 1: vertical, 4: double
    __radar.gain = r.gain;
    __radar.beamwidth = r.beamwidth;
    __radar.side_lob = r.side_lob;     // suppressino of side lobs
    __radar.polariz_decoup = r.polariz_decoup;
    __radar.azim_velocity = r.azim_velocity;
    __radar.elev_velocity = r.elev_velocity;
    __radar.azim_error = r.azim_error;
    __radar.elev_error = r.elev_error;
    __radar.rotation_sens = r.rotation_sens;
    __radar.echo_treatm = r.echo_treatm;
    __radar.transm_freq = r.transm_freq;
    __radar.pik_power = r.pik_power;
    __radar.mean_power = r.mean_power;
    __radar.PRF = r.PRF;
    __radar.puls_width = r.puls_width;
    __radar.range_ave = r.range_ave;
    __radar.samples = r.samples;
    __radar.w_lengh = r.w_lengh;
    strcpy(__radar.name, r.name);
    strcpy(__radar.radarsystem, r.radarsystem);
    strcpy(__radar.radarsoftware, r.radarsoftware);
    return(__radar);
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=(clssRadarVolScan<char> &vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan<unsigned char>& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan< short  >& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan<unsigned  short  >& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan< int  >& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan<unsigned  int  >& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan< long  >& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan<unsigned  long  >& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan< float  >& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan< double  >& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarVolScan<T>::operator=( clssRadarVolScan<long  double  >& vs)
#include "VolScan_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=(clssRadarSweep<char> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep<unsigned char> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep< short> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep<unsigned  short> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep< int> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep<unsigned  int> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep< long> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep<unsigned  long> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep< float> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep< double> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator=( clssRadarSweep<long  double> &sw)
#include "VolScan_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarSweep<T>& clssRadarVolScan<T>::operator[](int i)
{
    return( *(this->__sweep[i]) );
}
//---------------------------------------------------------------------------//


