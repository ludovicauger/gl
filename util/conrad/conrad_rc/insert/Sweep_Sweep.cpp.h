{

    if(this == (clssRadarSweep<T>*)&sw)
    return( *this );

    clssRadarData<T>   v;
    clssRadarData<T>** out;
    out = (clssRadarData<T>**) calloc(1,sizeof(clssRadarData<T>*));
    *out = NULL;

    clssRadarData<T>* rd;
 

    for ( int i =0; i < data_list.size();i++ )
    {
        rd = data_list[i];
        delete(rd);
    }
    this->data_list.clear();


    for (unsigned int i=0; i < sw.NumberOfRDT(); i++ )
    {

    for ( int t =0; t < data_type_list.size();t++ )
    {

        if (data_type_list[t]->RDT() == sw[ i ].RadarDataType.RDT() )
        {

            v.RadarDataType = *data_type_list[t];

            v = sw[ i ]; 
            if (__geometry.swt() == NONE )
            __geometry = sw.Geometry();
           
            if ( ChGeometry( out,  v, sw.Geometry() ) )
            {
                AddRadarData(**out);
                free(*out);
                *out = NULL;
            }

            break;
        }
    }

    }
    return( *this );
}

