//template < class T >
// clssRadarVolScan<T>& clssRadarVolScan<T>::operator=(clssRadarVolScan<char> &vs)
{
/*
    if (__geometry.size())
    this->ChGeometry(vs);
    else
*/
    {
        clssRadarSweep<T> *s;
        this->__radar = vs.Radar();
        memcpy(&this->start_time,&vs.GetStartTime(),sizeof(radartime_t));
        memcpy(&this->end_time,&vs.GetEndTime(),sizeof(radartime_t));
        for (int i = 0; i < vs.NumberOfSweeps(); i++)
        {
            s = new clssRadarSweep<T>;
            *s = vs[i];
            (*this) = vs[i];
        }
    }

//cout<< "VolScan_VolScan.cpp: kraj"<<endl;
    return(*this);

}
