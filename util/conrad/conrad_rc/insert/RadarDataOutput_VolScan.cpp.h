{
//cout <<"RadarDataOutput_VolScan.cpp: Assigning VolScan." <<endl;
    if( __volscn != NULL )
    __volscn->~clssRadarVolScan();
    __volscn = new clssRadarVolScan< T >;

    *__volscn = vos.Radar();

    for (int t = 0; t < this->data_type_list.size();t++)
    __volscn->AddRadarDatType(*(this->data_type_list[t]));

    *__volscn = vos;
}

