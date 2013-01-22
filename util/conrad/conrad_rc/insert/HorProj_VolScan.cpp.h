
{
    clssRadarSweepGeometry   rsg;
    clssRadarDataType<T>     rdt_refl;
    clssRadarDataType<T>     rdt_vel;
    clssRadarData<T>         rd;
    clssRadarSweep<T>        rdsw;
    clssRadarSweep<T>        l_sweep;

    rsg.swt( HProj_PPI );

// ***************** Ovo treba staviti van!!!!
    rsg.Q( X, 0, this->__nx, 1, this->__nx );
    rsg.Q( Y, 0, this->__ny, 1, this->__ny );
/*
    rdt_refl.Code_params_1(  DBZ,  1,  0,  0, 254, 255 );
    rdt_vel.Code_params_2 (  VEL,-30, 30,  1, 255, 0);

    AddRadarDatType(rdt_refl);
    AddRadarDatType(rdt_vel);
*/
// ***************** Ovo treba staviti van!!!! - KRAJ.

//    rdt_refl.Code_params_1(  DBZ,  1,  0,  0, -32, 95 );
//    rdt_refl.Code_params_1(  DBZ, 0.5 ,  64,  0, 254, 255 );
    if( this->__volscn != NULL )
    {
    this->__volscn->~clssRadarVolScan();
    free(this->__volscn);
    }
    this->__volscn = new clssRadarVolScan< T >;

    *this->__volscn = vos.Radar();

    for (int i=0; i < this->data_type_list.size(); i++ )
    {
         this->__volscn->AddRadarDatType(*(this->data_type_list[i]));
         l_sweep = *(this->data_type_list[i]);
    }


    for ( int i = 0; i < vos.NumberOfSweeps(); i++)
    {

        rsg.Q( ELEVATION, (vos[i].Geometry()).Qmin(ELEVATION) );
//        l_sweep.AddRadarDatType(rdt_refl);
//        l_sweep.AddRadarDatType(rdt_vel);
        l_sweep = rsg;
        l_sweep = vos[i];
        this->__volscn->PutSweep(l_sweep);
/*
*/
    }

    this->__volscn->PutTimes(vos.GetStartTime(), vos.GetEndTime());


}

