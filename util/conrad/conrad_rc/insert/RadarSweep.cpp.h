//***************************************************************************//
//    ***
//    *** class clssRadarSweep*** //
//    ***
//---------------------------------------------------------------------------//
template < class T > 
clssRadarSweep<T>::clssRadarSweep()
{
    this->data = NULL;
    
}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarSweep<T>::~clssRadarSweep()
{
    Clean();
}
//---------------------------------------------------------------------------//
#include "__ppi2hppi.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>* clssRadarSweep<T>::PPItransform(clssRadarData<T>**out, clssRadarData<T> &in, clssRadarSweepGeometry &g)
{
//cout<< "PPItransform"<<endl;
    switch (int i= this->Geometry().swt() )
    {
    case       NONE:  
//cout <<" PPItransform: case       NONE"<<endl;
                     *this = g;
    case       PPI :  
               {
//cout <<" PPItransform: case       PPI"<<endl;
                    if ( i == PPI )
                    { 
                        *this = g;// Geometry is changed; 
                                  // should be a transformatin!!!  
//cout << " TRANSFORMATION" << endl;                   
                    }
                     *out = new clssRadarData<T>; 
                     (**out).RadarDataType = in.RadarDataType;
//                     **out = in; // Is this more time consuming???
                     T** rda;
                     rda = (T**) calloc(1, sizeof(T*));
                     *rda = (T*) calloc(in.BufferSize(), sizeof(T));
                     in.GetData( rda, in.BufferSize() );
                     (**out).PutData( *rda, in.BufferSize() );

                     return(*out); break;
               }

    case       RHI :  return(NULL); break;
    case     CAPPI :  return(NULL); break;
    case     C_PPI :  return(NULL); break;
    case    Ci_RHI :  return(NULL); break;
    case  Ci_CAPPI :  return(NULL); break;
    case      C_3D :  return(NULL); break;

    case HProj_PPI :  
//cout <<" PPItransform: case       HProj_PPI"<<endl;
                     *out = new clssRadarData<T>; 
                     (**out).RadarDataType = in.RadarDataType;
                     ppi2hppi( out, in, g);

		      return(*out); break;

    default:          return(NULL); break;
    }
}
//---------------------------------------------------------------------------//
	template < class T > 
	clssRadarData<T>* clssRadarSweep<T>::RHItransform(clssRadarData<T>**out, clssRadarData<T> &in, clssRadarSweepGeometry &g)
	{

	    switch (int i= this->Geometry().swt() )
	    {
	    case       PPI :  return(NULL); break;
	    case       RHI :  return(NULL); break;
	    case     CAPPI :  return(NULL); break;
	    case     C_PPI :  return(NULL); break;
	    case    Ci_RHI :  return(NULL); break;
	    case  Ci_CAPPI :  return(NULL); break;
	    case      C_3D :  return(NULL); break;
	    case HProj_PPI :  return(NULL); break;
	    default:          return(NULL); break;
	    }
	}
	//---------------------------------------------------------------------------//
	template < class T > 
	clssRadarData<T>* clssRadarSweep<T>::ChGeometry(clssRadarData<T>**out, clssRadarData<T> &in, clssRadarSweepGeometry &g)
	{
//cout <<"ChGeometry"<<endl;
	    switch (int i= g.swt() )
	    {
	    case       PPI :  return(  PPItransform(out, in, g)  );  break;
	    case       RHI :  return(  RHItransform(out, in, g)  ); break;
/*
	    case     CAPPI :  return(NULL); break;
	    case     C_PPI :  return(NULL); break;
	    case    Ci_RHI :  return(NULL); break;
	    case  Ci_CAPPI :  return(NULL); break;
	    case      C_3D :  return(NULL); break;
	    case HProj_PPI :  return(NULL); break;
*/
	    default:          
                     *out = new clssRadarData<T>; 
                     (**out).RadarDataType = in.RadarDataType;
                     T** rda;
                     rda = (T**) calloc(1, sizeof(T*));
                     *rda = (T*) calloc(in.BufferSize(), sizeof(T));
                     in.GetData( rda, in.BufferSize() );
                     (**out).PutData( *rda, in.BufferSize() );

                     return(*out); break;
	    }
	}
	//---------------------------------------------------------------------------//
	template < class T > 
	void clssRadarSweep<T>::CleanData()
	{
	    for (int i=0; i<data_list.size();i++)
	    {
		this->data = data_list[i];
		delete this->data;
	    }
	    this->data_list.clear();
	    this->data = NULL;
	}
	//---------------------------------------------------------------------------//
	template < class T > 
	void clssRadarSweep<T>::Clean()
	{
	    this->CleanData();
	    clssRadarDataType<T> *rdty;
	    for (int i=0; i<data_type_list.size();i++)
	    {
		rdty = data_type_list[i];
		delete rdty;
	    }
	    this->data_type_list.clear();
	}
	//---------------------------------------------------------------------------//
	template < class T > 
	clssRadarDataType<T>& clssRadarSweep<T>::AddRadarDatType(clssRadarDataType<T> &rdty)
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
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::AddRadarData(clssRadarData<T> &rd)
{
    unsigned int t;
    for ( t =0; t < data_type_list.size();t++ )
    if (data_type_list[t]->RDT() == rd.RadarDataType.RDT() )
    {
	if ( data_list.size() )
	for (unsigned int i=0; i < data_list.size();i++ )
	{
	    if ( data_list[i]->RadarDataType.RDT()== rd.RadarDataType.RDT() )
	    {
                this->data= data_list[i];
                data->RadarDataType = *data_type_list[t];
                *data = rd;
                return(*data);
            }
        }

        clssRadarData<T>   *d;
        d = new clssRadarData<T>;
        d->RadarDataType = *data_type_list[t];
        *d = rd;
        data_list.push_back(d);
        this->data = data_list[data_list.size() -1];
                return(*data);
    }
                return(rd);
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarSweep<T>::PutTimes( radartime_t   start_t, radartime_t   end_t, float omega )
{
    start_time = start_t;    end_time = end_t;  
    _angular_velocity = omega;
}
//---------------------------------------------------------------------------//
template < class T > 
float clssRadarSweep<T>::AngularVelocity()
{
     return(_angular_velocity);
}
//---------------------------------------------------------------------------//
template < class T > 
int clssRadarSweep<T>::NumberOfRDT()
{
    return( data_list.size() );
}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarSweepGeometry& clssRadarSweep<T>::Geometry()
{
    return( this->__geometry );
}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarDataType<T>& clssRadarSweep<T>::operator=( clssRadarDataType<T> &dty )
{
    return( AddRadarDatType( dty ) );
}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarSweepGeometry& clssRadarSweep<T>::operator=( clssRadarSweepGeometry &g )
{
    this->__geometry = g;
    return( g );
}
//---------------------------------------------------------------------------//

// !!!!!  Before sweep/data is assigned radar dada types must be given!!!!!

template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<char> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<unsigned char> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<short> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<unsigned short> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<int> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<unsigned int> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<long> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<unsigned long> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<float> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<double> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator=( clssRadarData<long double> &rd)
#include "Sweep_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep<char> &sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep<unsigned char>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep< short>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep<unsigned  short>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep< int>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep<unsigned  int>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep< long>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep<unsigned  long>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep< float>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep< double>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarSweep<long  double>&sw)
#include "Sweep_Sweep.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan<char>&sw)
{

}
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan<unsigned char>&sw)
{
}
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan< short>&)
{
}
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan<unsigned  short>&)
{
}
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan< int>&)
{
}
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan<unsigned  int>&)
{
}
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan< long>&)
{
}
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan<unsigned  long>&)
{
}
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan< float>&)
{
}
//---------------------------------------------------------------------------//
template < class T > 
 clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan< double>&)
{
}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarSweep<T>& clssRadarSweep<T>::operator=( clssRadarVolScan<long double>&)
{
}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator[](RadarData_t ty)
// Nammjesta na tip 
{
    this->data = NULL;
    for ( int it= 0 ; it < this->data_list.size(); it++ )
    {
        if (data_list[it]->RadarDataType.RDT() == ty )
        {
//            this->data->RadarDataType = data_list[it]->RadarDataType;
            this->data = data_list[it];
            break;
        }
    }

    return( *(this->data) );
}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarSweep<T>::operator[](int i)          
// Po redu upisa
{

    if ( i < this->data_list.size() )
    {
//        this->data->RadarDataType = data_list[i]->RadarDataType;
        this->data = data_list[i];
    }

    return( *(this->data) );
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarSweep<T>::Opis()
{

    cout << endl<<" ***** Opis clssRadarSweep *****"<<endl;

    __geometry.Description();

    cout <<endl<< " * List of known tipes. *"<<endl;

    for ( int t =0; t < data_type_list.size();t++ )
    cout <<"Type "<<t<<": "<< DataName[data_type_list[t]->RDT()]<<endl;

    cout << endl<<" * List of data. *"<<endl;
    cout << data_list.size() <<" data types in sweep."<<endl;

    for ( int t =0; t < data_list.size();t++ )
//cout<<DataName[data_list[t]->RadarDataType.RDT()]<<endl;
    Opis(data_list[t]->RadarDataType.RDT());
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarSweep<T>::Opis(RadarData_t ty)
{
    T **l_data;
    T *ptuch;
    clssRadarSweepGeometry g;
    for (int i=0; i < data_list.size();i++ )
    if (data_list[i]->RadarDataType.RDT() == ty)
    {
        cout<<endl<< "Data "<<i<<" type ";
        cout<< DataName[data_list[i]->RadarDataType.RDT()] <<endl;
       l_data = (T **)calloc(1, sizeof(T*));
       *l_data = (T *)calloc(data_list[i]->BufferSize(), sizeof(T));

       data_list[i]->GetData( l_data, data_list[i]->BufferSize());

       cout<<"Tip podatka: "<<DataName[data_list[i]->RadarDataType.RDT()]<<endl;

       g= (*this).Geometry();
       ptuch = *l_data;

       cout<<"Koordinata 1.: ";
       cout<<CoordinateName[CoordSystem[g.swt()][FirstCoordinate[g.swt()]]];
       cout<<endl;
       cout<<"Koordinata 2.: ";
       cout<<CoordinateName[CoordSystem[g.swt()][SecondCoordinate[g.swt()]]];
       cout<<endl;

       for (int i= 0; 
       i < g.Qn_point(CoordSystem[g.swt()] [FirstCoordinate[g.swt()] ]); i++)
       {
            cout <<i<< ". ";
            for (int j= 0; 
            j< g.Qn_point(CoordSystem[g.swt()][SecondCoordinate[g.swt()]]); j++)
            {
                 cout << ", "<< static_cast<int>(*ptuch);
                 //cout << ", "<< (*ptuch);
                 ptuch = ptuch +1;
            }
            cout <<endl;
       }
      free(*l_data);
      free(l_data);
    }
}
//--------------------------------------------------------------------------//
/*
template < class T > 
void clssRadarSweep<T>::()
{
}
*/
//--------------------------------------------------------------------------//
/*
template < class T > 
void clssRadarSweep<T>::PrintFrequncy()
{

}
*/
//--------------------------------------------------------------------------//
