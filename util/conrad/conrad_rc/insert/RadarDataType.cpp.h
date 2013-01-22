//***************************************************************************//
//    ***
//    ***  class clssRadarDataType  *** //
//    ***
//---------------------------------------------------------------------------//
template < class T > 
clssRadarDataType<T>::clssRadarDataType()
{
    Initialize();
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarDataType<T>::Initialize()
{
    this->daty = NODATA;
    this->minval = numeric_limits<float>::signaling_NaN( );
    this->maxval = numeric_limits<float>::signaling_NaN( );
    this->mincode = numeric_limits<T>::signaling_NaN( );
    this->maxcode = numeric_limits<T>::signaling_NaN( );
    this->slope = numeric_limits<float>::signaling_NaN( );
    this->offset = numeric_limits<float>::signaling_NaN( );
    this->increment = numeric_limits<float>::signaling_NaN( );
    this->no_data_val = numeric_limits<T>::signaling_NaN( );
    return;
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarDataType<T>::Code_params_1(RadarData_t dty, float slp, T offs, T min_c, T max_c,T noDat)
{
    this->daty = dty;
    this->mincode = min_c;
    this->maxcode = max_c;
    this->slope = slp;
    this->offset = offs;
    this->minval = this->slope*(this->mincode - this->offset);
    this->maxval = this->slope*(this->maxcode - this->offset);
    this->increment = this->minval - this->slope*this->mincode;
    this->no_data_val  = noDat; 
    return;
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarDataType<T>::Code_params_2(RadarData_t dty,float min_v, float max_v, T min_c, T max_c,T noDat)
{
    this->daty = dty;
    this->minval = min_v;
    this->maxval = max_v;
    this->mincode = min_c;
    this->maxcode = max_c;
    this->slope = ( max_v - min_v )/( max_c - min_c );
    this->increment = this->minval - slope*this->mincode;
    this->offset = this->mincode - this->minval/slope;
    this->no_data_val  = noDat; 
    return;
}
//---------------------------------------------------------------------------//
template < class T > 
float clssRadarDataType<T>::Code2Val( T n)
{
    if ( n> this->maxcode )
    n= this->maxcode;
    if (n < this->mincode )
    n= this->mincode;
    return( this->slope*static_cast<float>( n - this->offset ));
}
//---------------------------------------------------------------------------//
template < class T > 
T clssRadarDataType<T>::Val2Code( float  v)
{
    if ( v> this->maxval )
    v= this->maxval;
    if (v < this->minval )
    v= this->minval;
    //return(static_cast<T>( floor(v/this->slope))+this->offset);
    float vv = (v/this->slope)+this->offset;

    if ( vv > (ceil(vv)-slope/2) )
    return(static_cast<T>( ceil(vv)));
    else
    return(static_cast<T>( floor(vv) ) );

//    return(static_cast<T>( (v/this->slope))+this->offset);
}
//---------------------------------------------------------------------------//
template < class T > 
float* clssRadarDataType<T>::Code2Val(float **v, T *n,  unsigned int l)
{
    for (int i=0; i < l; i++)
    if (n[i] == no_data_val)
        (*v)[i] = -999;
    else 
/*
*/
    {
 
        if ( n[i]> this->maxcode )
        n[i]= this->maxcode;
        if (n[i] < this->mincode )
        n[i]= this->mincode;
        (*v)[i] = this->slope*static_cast<float>( n[i] - this->offset );
    }
    return( *v );
}
//---------------------------------------------------------------------------//
template < class T > 
T* clssRadarDataType<T>::Val2Code(T **n, float *v,  unsigned int l)
{
    for (int i=0; i < l; i++)
    if (v[i] < -998)
        (*n)[i] = no_data_val;
    else
/*
*/
    {
        if ( v[i]> this->maxval )
        v[i]= this->maxval;
        if (v[i] < this->minval )
        v[i]= this->minval;
//        (*n)[i] = static_cast<T>( floor(v[i]/this->slope))+this->offset;
        (*n)[i] = static_cast<T>( (v[i]/this->slope))+this->offset;
    }
    return( *n );
}
//---------------------------------------------------------------------------//
template < class T >
RadarData_t clssRadarDataType<T>::RDT()
{
    return( daty );
}
//---------------------------------------------------------------------------//
template < class T > 
const char* clssRadarDataType<T>::PrintType()
{
   return(DataName[daty]);
}
//---------------------------------------------------------------------------//
template < class T > 
void clssRadarDataType<T>::PrintCodeParams()
{
    cout << "+++ Code Parameters +++"<<endl;
//    cout << "Data: " << daty <<endl;
    cout << "Data: " << DataName[daty] <<endl;
    cout << "slope: " << slope << endl;
    cout << "offset: "<< offset<<endl;
    cout << "increment: " << increment << endl;
    cout << "mincode: "<< 1*mincode << endl;
    cout << "maxcode: " << 1*maxcode << endl;
    cout << "minval: " << this->minval << endl;
    cout << "maxval: " <<this->maxval << endl;   
    cout << "no data: " << 1*this->no_data_val << endl;
    return;
}
//---------------------------------------------------------------------------//
template < class T > 
T clssRadarDataType<T>::MinCode()
{
   return(mincode);
}
//---------------------------------------------------------------------------//
template < class T > 
T clssRadarDataType<T>::MaxCode()
{
   return(maxcode);
}
//---------------------------------------------------------------------------//
template < class T > 
float clssRadarDataType<T>::MinValue()
{
   return(minval);
}
//---------------------------------------------------------------------------//
template < class T > 
float clssRadarDataType<T>::MaxValue()
{
   return(maxval);
}
//---------------------------------------------------------------------------//
template < class T > 
float clssRadarDataType<T>::Slope()
{
   return(slope);
}
//---------------------------------------------------------------------------//
template < class T > 
float clssRadarDataType<T>::Offset()
{
   return(offset);
}
//---------------------------------------------------------------------------//
template < class T > 
clssRadarDataType<T>& clssRadarDataType<T>::operator=(clssRadarDataType< T > &v )
{
    if(this == &v )
    return( *this  );

    this->daty = v.daty;
    this->minval = v.minval;
    this->maxval = v.maxval;
    this->slope = v.slope;
    this->offset = v.offset;
    this->increment = v.increment;
    this->mincode = v.mincode;
    this->maxcode = v.maxcode;
    this->no_data_val = v.no_data_val;
}
