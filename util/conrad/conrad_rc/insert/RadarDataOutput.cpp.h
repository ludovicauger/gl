

template < class T >
clssRadarDataOutput<T>::clssRadarDataOutput()
{
    __volscn = NULL;
    __sweep = NULL;
    __data = NULL;
    fixedType = NODATA;
    fixedSweep = -1;;
}
//---------------------------------------------------------------------------//
template < class T >
clssRadarDataOutput<T>&clssRadarDataOutput<T>::operator[]( RadarData_t ty ) 
{    
     this->fixedType = ty;
    return( *this );
}
//---------------------------------------------------------------------------//
template < class T >
clssRadarDataOutput<T>&clssRadarDataOutput<T>::operator[]( int i )
{   
    this->fixedSweep = i;
    return( *this );
}
//---------------------------------------------------------------------------//

template < class T > 
clssRadarVolScan < T >& clssRadarDataOutput<T>::volscn()
{
    return(*this->__volscn);
}
//---------------------------------------------------------------------------//
template < class T >
int clssRadarDataOutput<T>::Write()
{
    cout << endl;
    cout<< " sweep= "<<fixedSweep<<"  data type: "<<DataName[this->fixedType];
    cout << endl;

    int i, i1 , i2;
    int t, t1 , t2;

    if ( fixedSweep > -1 )
    {
       i1 = fixedSweep; 
       i2 = i1 + 1;
    }
    else
    {
       i1 = 0; 
       i2 = __volscn->NumberOfSweeps();
    }



    for (i = i1; i < i2; i++)
    {
        if ( fixedType == NODATA )
        {
            t1 = 0;
            t2 = (*__volscn)[i].NumberOfRDT(); 
        }
        else
        {

            for (t = 0; t < (*__volscn)[i].NumberOfRDT(); t++)
            if ( (*__volscn)[i][t].RadarDataType.RDT() == fixedType)
            {
                t1 = t;
                break;
            }

            t2 = t1 + 1;
        }
    
        for (t = t1; t < t2; t++)
        (*__volscn)[i].Opis((*__volscn)[i][t].RadarDataType.RDT());

    }

}
//---------------------------------------------------------------------------//
template < class T >
int clssRadarDataOutput<T>::Write(const char *dir, const char *filename)
{
//    FILE *F_xy;

    char s[255], ssw[4], sout[255], gplot[255], sy[256];

    strcpy(__filen,dir);
    if ( dir[strlen(dir)-1] !='/') strcat(__filen,"/");
    strcat(__filen,filename);

    int i, i1, i2;
    if ( __volscn )
    {
            if ( this->fixedSweep < 0 ) 
        {
            i1 = 0;
            i2 = __volscn->NumberOfSweeps();
        }
        else
        {
            i1 = this->fixedSweep;
            i2 = this->fixedSweep +1;
            __sweep =(clssRadarSweep < T > *)&(__volscn[fixedSweep]);
        }
    }

    int j, j1, j2;
    if (this->fixedType != NODATA) 
    {
        j1 = this->fixedType;
        j2 = this->fixedType;
    }
    else
    {
        j1 = 0;
    }
    for( i = i1; i < i2; i++ )
    {
        fixedSweep = i;
        if (this->fixedType == NODATA) 
        {
            j2 = (*__volscn)[i].NumberOfRDT();
            for( j = j1; j < j2; j++ )
            {
                fixedType = (*__volscn)[i][j].RadarDataType.RDT();

                sprintf(ssw,".%s_%2.2d", DataName[fixedType ], i );
                strcpy(s,__filen);
                strcat(s,ssw);
                F_xy=fopen(s,"w");
                Write();
                fclose(F_xy);
            }
            this->fixedType = NODATA;
        }
        else
        {
            sprintf(ssw,".%s_%2.2d", DataName[this->fixedType], i );
            strcpy(s,__filen);
            strcat(s,ssw);
            F_xy=fopen(s,"w");
            Write();
            fclose(F_xy);
             
        }

    }
    fixedType = NODATA;
    fixedSweep = -1;

}
//---------------------------------------------------------------------------//
template < class T >
clssRadarDataType<T>& clssRadarDataOutput<T>::AddRadarDatType(clssRadarDataType<T> &rdty)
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
/*
//---------------------------------------------------------------------------//
template < class T >
clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator[]( RadarData_t ty )
{
cout<<"clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator[]( RadarData_t ty )"<<endl;
     fixedType = ty;
    return( *this );
}
//---------------------------------------------------------------------------//
template < class T >
clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator[]( int i )
{
cout << "clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator[]( int i )"<<endl;
    fixedSweep = i;
    return( *this );
}
//---------------------------------------------------------------------------//
*/


//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData<char>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData<unsigned char>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData< short>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData<unsigned  short>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData< int>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData<unsigned  int>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData< long>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData<unsigned  long>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData< double>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarData<long  double>&)
{
}

//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep<char>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep<unsigned char>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep< short>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep<unsigned  short>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep< int>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep<unsigned  int>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep< long>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep<unsigned  long>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep< float>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep< double>&)
{
}
//---------------------------------------------------------------------------//
template < class T >
 clssRadarDataOutput<T>& clssRadarDataOutput<T>::operator=( clssRadarSweep<long  double>&)
{
}

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan<char>&vos)
#include "RadarDataOutput_VolScan.cpp.h"
//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan<unsigned char>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan< short>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan<unsigned  short>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan< int>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan<unsigned  int>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan< long>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan<unsigned  long>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan< float>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan< double>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//
template < class T >
 clssRadarVolScan<T>& clssRadarDataOutput<T>::operator=( clssRadarVolScan<long  double>&vos)
#include "RadarDataOutput_VolScan.cpp.h"

//---------------------------------------------------------------------------//


