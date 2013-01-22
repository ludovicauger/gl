#include <cmath>
using namespace std;

//***************************************************************************//
template < class T > 
void clssRadarSweep<T>::PrintFrequncy()
{



}
//    ***
//    ***  class clssRadarData  *** //
//    ***
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>::clssRadarData()
{
//    cout << "Constructor clssRadarData "<<endl;
    this->Initialize();
}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>::~clssRadarData()
{
//cout << "Destructor: clssRadarData!!! "<<endl;
    this->Clean();
    return;
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarData<T>::Initialize()
{
//cout << "Initialize: clssRadarData!!! "<<endl;
    size = 0;
    this->data = NULL;
    no_data_flag = NULL;
    rain_flag = NULL;
    values = NULL;
    return;
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarData<T>::Clean()
{
    this->CleanData();
    RadarDataType.Initialize();
    return;
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarData<T>::CleanData()
{

    if ( no_data_flag != NULL) 
    free( no_data_flag );

    if ( rain_flag != NULL )
    free( rain_flag);

    if (this->data != NULL)
    free( this->data);

    if (values != NULL)
    free( values);

    this->Initialize();

}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarData<T>::PutData(T *n, unsigned int l)
{
    this->CleanData();

    if ( l != 0 )
    {
        this->data = (T*)calloc( l, sizeof(T) );
        size = l;
        memcpy( this->data, n, l*sizeof(T) );
    }

    return;
}
//---------------------------------------------------------------------------//
template < class T > 
T* clssRadarData<T>::GetData(T **n, unsigned int l)
{
    if ( this->data == NULL ) 
    {
        if ( (values != NULL) && (size != 0) )
        {
            this->data = (T*)calloc( l, sizeof(T) );
            size = l;
            T **ipt = (T**)calloc(1,sizeof(T*));
            *ipt=this->data;
            RadarDataType.Val2Code( ipt, values, l);
        }
    }

    if  ( this->data != NULL ) 
    {
       if (*n != NULL)
       {
           int imax;
           if (l < size )
           imax = l;
           else
           imax = size;
           memcpy( *n, this->data, l*sizeof(T) );
       }
    }
    return(*n);
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarData<T>::PutValues(float *v, unsigned int l)
{
    this->CleanData();

    if ( l != 0 )
    {
        this->values = (float*)calloc( l, sizeof(float) );
        size = l;
        memcpy( this->values, v, l*sizeof(float) );
    }
    return;
}
//---------------------------------------------------------------------------//
template < class T > 
float* clssRadarData<T>::GetValues(float **v, unsigned int l)
{

//cout<<"GetValues: ";
    if (values == NULL)
    {
        if ( (size != 0) && (this->data != NULL ) ) 
        {
            float **vv;
            vv= (float**)calloc( 1, sizeof(float*) );
            this->values = (float*)calloc( this->size, sizeof(float) );
            *vv= this->values;
            RadarDataType.Code2Val(vv, this->data,  size);
            free( vv );
        }
    }

    if (values != NULL)
    {
              if ( (v != NULL) && (*v != NULL) )
              {
                   int imax;
                   if (l < size )
                   imax = l;
                   else
                   imax = size;
                   memcpy( *v, values, imax*sizeof(float) );
              }

    }
//cout<<endl;
    return( this->values );
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarData<T>::PrintVals( int n, int l1, int l2)

{
    if (values == NULL) 

          return;


    float          **pt_values;
    pt_values = (float**)calloc(1, sizeof(float*));
    *pt_values= values;

    float          v=1000.0;
    int k = 0, l=l1 +l2;
cout<<"size: "<<size<<endl;
    GetValues(pt_values,size);
    for (int j=0; j<n; j++)
    {
       cout<<j<<": "<<k <<"..";
       if ( (k+l-1) == size)
       cout<< size << endl;
       else
       cout<<k+l-1 <<"--> ";

       for (int i=0; i<l1; i++)
       { 
/*
       if ((j==0) && (i==0))
       { 
           v=values[k];
           cout<<" "<<values[k];
           k++;
           if ( k == size )
           break;
       }
       else
       {
           if (v != (values[k]-values[k-1]))
           { 
               if ( abs (v-(values[k]-values[k-1] )) > 0.00001)
               {
           cout<<"; (" << k<<"  "<< values[k];
           cout<<" "<<values[k-1];
                   v = values[k]-values[k-1];
                   cout<<",  "<<v<<")";
               }
           } 
           k++;
           if ( k == size )
           break;
       }
*/
           cout<<" "<<values[k];
           k++;
           if ( k == size )
           break;
       }
       cout<<endl;
       k+=l2;
       if ( k == size )
       break;
    }

}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=(clssRadarData<char> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=(clssRadarData<unsigned char> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=(clssRadarData< short> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=( clssRadarData<unsigned  short> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=( clssRadarData< int> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=( clssRadarData<unsigned  int> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=( clssRadarData< long> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=( clssRadarData<unsigned  long> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=( clssRadarData< float> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=( clssRadarData< double> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
clssRadarData<T>& clssRadarData<T>::operator=( clssRadarData<long  double> &v)
#include "Data_Data.cpp.h"
//---------------------------------------------------------------------------//
template < class T > 
T& clssRadarData<T>::operator[](int i)
{
    if( (i> -1) && (i< size) )
    code = data[i];
    else 
    code = RadarDataType.NoData();
    return(code);
}
//---------------------------------------------------------------------------//
#include <queue>
#include <stack> 
using namespace std;

template < class T > 
void clssRadarData<T>::Frequencies(int **f, T** x, int *n)
{
    int nn = RadarDataType.MaxCode() - RadarDataType.MinCode()+1;
    int frq[nn+3];
    T xx[nn];
    int nnd=0; // no_data
    T no_data_val =  RadarDataType.NoData();
    

   int i;
   cout<<  "n=  "<< nn << endl;
   for (xx[ i=0] =  RadarDataType.MinCode();  xx[i]< nn; xx[i+1]=xx[i++]+1)
   {
//   cout<< i<< "  "<< x[i] << endl;
      frq[i]=0;    
   }

   T **pt_data;
   pt_data = (T**) calloc(1,sizeof(T));
   *pt_data = data;
   GetData(pt_data, size);

priority_queue<T> mypq;
   for (int i=0; i<size; i++)
   mypq.push(data[i]);
  
stack<T> mystack;
   for (int i=0; i<size; i++)
   {
//       cout<< i<< "  "<< static_cast<int>(mypq.top()) <<endl;
       mystack.push(mypq.top());
       mypq.pop();
   }

int j = 0;
   for (int i=0; i<size; i++)
   {
//       cout<< i<< "  "<< static_cast<int>(mystack.top()) <<endl;
       if (mystack.top() == no_data_val)
       nnd++;
       else
       {
           if (mystack.top() > xx[j]) 
           for (int k=j; (k<size) && (mystack.top() > xx[j=k]); k++);

           frq[j]++;
       }
       mystack.pop();
   }

   frq[nn] = nn;
   frq[nn+1] = size;
   frq[nn+2] = nnd;
    
   (*f) = (int*)calloc(nn+3,sizeof(int));
   memcpy((*f), frq, nn+3);
   (*x) = (T*)calloc(nn, sizeof(T));
   memcpy((*x), xx, nn);
   *n = nn;
/*
cout<<"KRAJ"<<endl;

   cout<<  "n=  "<< nn << endl;
   cout <<"All data: "<<(*f)[nn] << " "<<frq[nn]<< endl;
   cout <<"All data: "<<(*f)[nn+1]<< " "<<frq[nn+1] << endl;
   cout<< " No data: "<<(*f)[nn+2] << " "<<frq[nn+2]<<"  "<<static_cast<float>((*f)[nn+2])/size<<"%"<<endl;
cout <<"   Zeros: "<<*f[0]<< " "<<frq[0] << "  "<<static_cast<float>(*f[0])/size<<"%"<<endl;
cout <<"   Zeros: "<<*f[100]<< " "<<frq[100] << "  "<<static_cast<float>(*f[100])/size<<"%"<<endl;
*/
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarData<T>::PrintFrequencies()
{
    cout << "PrintFrequencies"<< endl;



    int nn = RadarDataType.MaxCode() - RadarDataType.MinCode()+1;
    int  *n;
    int **f;
    T   **x;

    n = (int*)&nn;
    f = (int**)calloc(1, sizeof(int*));
    x = (T**)calloc(1, sizeof(T*));
/*
    f[0] = (int*)calloc(nn+3,sizeof(int));
    x[0] = (T*)calloc(nn, sizeof(T));

   cout <<f[0][0] << endl;
   cout <<f[0][1] << endl;
   cout <<f[0][2] << endl;
*/
/*******************************************************************/
   Frequencies(f,  x, n);


/*******************************************************************/
    cout<<"KRAJ "<< nn<<endl;

   cout <<"All data: "<<(*f)[nn] << endl;
   cout <<"All data: "<<(*f)[nn+1] << endl;
   cout<< " No data: "<<(*f)[nn+2] <<"  "<<static_cast<float>((*f)[nn+2])/size<<"%"<<endl;
   cout <<"   Zeros: "<<(*f)[0] <<"  "<<static_cast<float>((*f)[0])/size<<"%"<<endl;
   for (int i=1; i<nn; i++)
   {
       cout<< static_cast<int>((*x)[i])<< "  "<<  (*f)[i] <<endl;

   }
/*
*/
}
//---------------------------------------------------------------------------//
