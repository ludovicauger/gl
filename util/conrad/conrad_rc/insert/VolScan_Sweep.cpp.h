{ 
    clssRadarSweep<T> *s; 
    s = new clssRadarSweep<T>; 
    for (int i=0; i < data_type_list.size(); i++ )
    s->AddRadarDatType(*data_type_list[i]);
    *s = sw; 
    this->__sweep.push_back(s);    
    return(*s); 
}
