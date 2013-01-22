
//#include <iostream>


#include "clssSimpleFormat.h"

using namespace std;


template < class MYTYPE >
int clssSimpleFormat<MYTYPE>::Read(const char * fn)
{
//    fread (buffer,1,lSize,pFile);
    FILE* fle;
    if ( NULL != (fle=fopen( fn,"r")) )
    {
        fread ( &header, 1 , sizeof(struct header_st) , fle );
        fread ( &DBZ_code, 1 , sizeof(struct data_code_st) , fle );
        fread ( &VEL_code, 1 , sizeof(struct data_code_st) , fle );
//        bytes_in_sweep = (int*)calloc(header.number_of_sweeps,sizeof(int));
//        fread ( (void*)bytes_in_sweep, header.number_of_sweeps , sizeof(int ),fle);
        this->sweep = (struct sweep_st *)
        calloc( header.number_of_sweeps,sizeof(struct sweep_st));
        int i;
        for ( i=0; i < header.number_of_sweeps; i++)
        fread ( &(this->sweep[i]), 1 , sizeof(struct sweep_st) , fle );
        for ( i=0; i < header.number_of_sweeps; i++)
        {
            if (sweep[i].DBZ_available)
            {
                this->sweep[i].DBZ_data = (MYTYPE*)calloc(this->sweep[i].size ,sizeof(MYTYPE));
           fread ( (this->sweep[i].DBZ_data), this->sweep[i].size ,sizeof(MYTYPE) , fle);
            }
            else
            this->sweep[i].DBZ_data = NULL;

            if (sweep[i].VEL_available)
            {
                this->sweep[i].VEL_data = (MYTYPE*)calloc(this->sweep[i].size ,sizeof(MYTYPE));
           fread ( (this->sweep[i].VEL_data), this->sweep[i].size ,sizeof(MYTYPE) , fle);
            }
            else
            this->sweep[i].VEL_data = NULL;
        }
return(0);
    }
}

template < class MYTYPE >
void clssSimpleFormat<MYTYPE>::Write(const char * fn)
{
    FILE* fle;
    if ( NULL != (fle=fopen( fn,"w")) )
    {

        fwrite ( &header, 1 , sizeof(struct header_st) , fle );
        fwrite ( &DBZ_code, 1 , sizeof(struct data_code_st) , fle );
        fwrite ( &VEL_code, 1 , sizeof(struct data_code_st) , fle );
cout << ">>>DOSAO!!!!!"<< sizeof(struct header_st) <<endl;
//        fwrite ( (void*)bytes_in_sweep, header.number_of_sweeps , sizeof(int ),fle);
        for (int i=0; i < header.number_of_sweeps; i++)
{
cout <<" clssSimpleFormat.Write sizeof(struct sweep_st)";
cout << sizeof(struct sweep_st) <<endl;
        fwrite ( &(this->sweep[i]), 1 , sizeof(struct sweep_st) , fle );
}
        for (int i=0; i < header.number_of_sweeps; i++)
        {
            if (sweep[i].DBZ_available)
            fwrite ( (this->sweep[i].DBZ_data), this->sweep[i].size ,sizeof(MYTYPE) , fle);
            if (sweep[i].VEL_available)
            fwrite ( (this->sweep[i].VEL_data), this->sweep[i].size ,sizeof(MYTYPE) , fle);
        }
    }
}

template < class MYTYPE >
void clssSimpleFormat<MYTYPE>::PrintHeader()
{
    cout<<this->header.iwmo<<endl;
    cout<<this->header.radar_longitude<<endl;
    cout<<this->header.radar_latitude<<endl;
    cout<<this->header.radar_ground_hieght<<endl;
    cout<<this->header.radar_tower_hieght<<endl;
    cout<<this->header.radar_w_lengh<<endl;
    cout<<this->header.radar_beamwidth<<endl;
    cout<<this->header.radar_sensibility<<endl;
    cout<<this->header.radar_constant<<endl;
    cout<<this->header.radar_PRF<<endl;
    cout<<this->header.radar_puls_width<<endl;
  //--- Start time_
    cout<<this->header.start_time_year<<endl;
    cout<<this->header.start_time_month<<endl;
    cout<<this->header.start_time_day<<endl;
    cout<<this->header.start_time_hour<<endl;
    cout<<this->header.start_time_minute<<endl;
    cout<<this->header.start_time_second<<endl;
  //--- End time
    cout<<this->header.end_time_year<<endl;
    cout<<this->header.end_time_month<<endl;
    cout<<this->header.end_time_day<<endl;
    cout<<this->header.end_time_hour<<endl;
    cout<<this->header.end_time_minute<<endl;
    cout<<this->header.end_time_second<<endl;
    cout<<this->header.number_of_sweeps<<endl;

}

template < class MYTYPE >
void clssSimpleFormat<MYTYPE>::PrintCode()
{
    cout<<this->DBZ_code.minval<<endl;
    cout<<this->DBZ_code.maxval<<endl;
    cout<<this->DBZ_code.slope<<endl;
    cout<<this->DBZ_code.offset<<endl;
    cout<<static_cast<int>(this->DBZ_code.mincode)<<endl;
    cout<<static_cast<int>(this->DBZ_code.maxcode)<<endl;
    cout<<static_cast<int>(this->DBZ_code.no_data_val)<<endl;

    cout<<this->VEL_code.minval<<endl;
    cout<<this->VEL_code.maxval<<endl;
    cout<<this->VEL_code.slope<<endl;
    cout<<this->VEL_code.offset<<endl;
    cout<<static_cast<int>(this->VEL_code.mincode)<<endl;
    cout<<static_cast<int>(this->VEL_code.maxcode)<<endl;
    cout<<static_cast<int>(this->VEL_code.no_data_val)<<endl;
}

template < class MYTYPE >
void clssSimpleFormat<MYTYPE>::PrintSweeps()
{
    for (int i=0; i < this->header.number_of_sweeps; i++)
    {
    cout <<"SWEEP "<< i <<endl;
    cout<<this->sweep[i].azimuth_min   <<endl;
    cout<<this->sweep[i].azimuth_max   <<endl;
    cout<<this->sweep[i].azimuth_step  <<endl;
    cout<<this->sweep[i].number_of_rays<<endl;
    cout<<this->sweep[i].R_min         <<endl;
    cout<<this->sweep[i].R_max         <<endl;
    cout<<this->sweep[i].R_step        <<endl;
    cout<<this->sweep[i].number_of_bins<<endl;
    cout<<this->sweep[i].elevation     <<endl;
    cout<<this->sweep[i].refl_data<<endl;
    cout<<this->sweep[i].vel_data<<endl;
    cout<<this->sweep[i].size<<endl;
    cout<<this->sweep[i].DBZ_available<<endl;
    cout<<this->sweep[i].VEL_available<<endl;
    }

}

//---------------------------------------------------------------------------//

template class  clssSimpleFormat<unsigned char>;

