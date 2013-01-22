// Data must have the same basic tipe as sweep. 
// Here they are convereted in tyle <T> and than added to sweep by AddRadarData.

{
    unsigned int     t;    
    clssRadarData<T> v;


    for ( t =0; t < data_type_list.size();t++ )
    {

    if (data_type_list[t]->RDT() == rd.RadarDataType.RDT() )
    {
        v.RadarDataType = *data_type_list[t];
//        break;
        v = rd;

            return( AddRadarData(v) );

    }
    }
}
