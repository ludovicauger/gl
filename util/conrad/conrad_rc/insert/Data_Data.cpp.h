{
    if(this == (clssRadarData<T>*)(&v))
    return( *this );

    this->PutValues( v.GetValues(NULL,v.Getsize()), v.Getsize() );
    return( *this );
}
