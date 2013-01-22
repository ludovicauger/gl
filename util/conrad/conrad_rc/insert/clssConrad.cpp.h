//---------------------------------------------------------------------------//
template < class T >
clssConrad<T>::clssConrad(int nx, int ny)
{
    this->__volscn = NULL;
    this->__nx= nx;  
    this->__ny= ny;
}
//---------------------------------------------------------------------------//
template < class T >
int clssConrad<T>::Write()
{

int i_dobri1=0, i_dobri2=0, pixel; //???

cout<<endl;
cout<<endl;
cout << "  *** Writing binary files for CONRAD. ***" << endl;
cout<<endl;


// ---------------------------------------------
//  Checking volume scan.
//  ---------------------

    if ( this->__volscn==NULL )

         return(1);

/*
    switch ( this->__volscn->GeometryType() )
    {

        case PPI:
             break;


        default:

             return(2);
    }
*/
    
// ---------------------------------------------

#define   kindOfInt     int 
#define   kindOfReal    double
#define   kindOfLong    long 
#define   kindOfLogical int
#define   KindOfByteInt unsigned char

// ---------------------------------------------
    const int charLen      = 255+1;
  // Missing value indicators:
    const kindOfInt  iprmiss = -1;
    const kindOfReal rprmiss = -1.;
    const char       cprmiss[5]="****";

// ---------------------------------------------????
    char conraddir[256];
    strcpy(conraddir,"");
// ---------------------------------------------

//  Deifunition of no data and not scaned code.
    int nodata=0, not_scaned=255;

// Data types.
    int n_conrad_dty = 2;
    RadarData_t daty[2] = {DBZ,VEL};
//   RadarData_t daty[1] = {DBZ};

// ---------------------------------------------
//   Opening output files.     
//   ---------------------

    char s[256];
    FILE *outf_i;
    FILE *outf_r;
    FILE *outf_d;
    FILE *outf_c;


// ---------------------------------------------
//    From conrad_types
//    -----------------

    kindOfInt year;
    kindOfInt month;
    kindOfInt day;
    kindOfInt hour;
    kindOfInt minute;
    kindOfInt second;

        kindOfInt  wmoid;
//    struct st {
//        kindOfReal radar_lat;
//        kindOfReal radar_lon;
        kindOfReal base_alt;
        kindOfReal antena_height;
        kindOfReal radar_lat_sphere;
        kindOfReal radar_lon_sphere;
        char       sitename[charLen];
//        char       radar_system[charLen];
//        char       software[charLen];
//        kindOfReal wavelength;
//        kindOfReal beamwidth;
//    } 


//    typedef struct prorad_flags_st {
     kindOfLogical is_nodata;
     kindOfLogical is_blocked;
     kindOfInt     block_percent;
     kindOfLogical is_seaclutter;
     kindOfLogical is_groundclutter;
     kindOfLogical is_otherclutter;
     kindOfInt     clutter_probability;
     //>mwidth Classification (as in Meteo-France BUFR)
     KindOfByteInt is_drizzle; 
     KindOfByteInt is_rain; 
     KindOfByteInt is_largedrops; 
     KindOfByteInt is_rainhail; 
     KindOfByteInt is_sleet; 
     KindOfByteInt is_hail; 
     KindOfByteInt is_drysnow; 
     KindOfByteInt is_slush; 
     KindOfByteInt is_crystals; 

//    } prorad_flags;

//    struct st {
     kindOfReal             ppi_elevation;
     radartime_t            start_epoch;
     radartime_t            end_epoch;
     kindOfReal             alfa;
     kindOfReal             beta;
     kindOfReal             radar_sensibility;
     kindOfReal             radar_constant;
     kindOfReal             azimuth_speed;
     KindOfByteInt          is_doppler_mode;
     kindOfReal             mean_freq;
     kindOfReal             beamwidth;
     kindOfReal             zr_a;
     kindOfReal             zr_b;
     kindOfInt              x_size;
     kindOfInt              y_size;
     kindOfReal             x_pix_size;
     kindOfReal             y_pix_size;

     kindOfInt              buffer_size;
     kindOfInt              flags_size;
     kindOfInt              pix_obs_min;
     kindOfInt              pix_obs_max;
     char                   datatype[charLen];

     kindOfReal             data_min;
     kindOfReal             data_max;

//     kindOfReal            *height;
//     char                   nodes[charLen];
//     kindOfReal             cappi_level;
//     char                   projalias[charLen];
//     char                   projdef[charLen];
//     char                   projdef_org[charLen];
//     kindOfReal             north_ucs;
//     kindOfReal             east_ucs;
//     kindOfReal             south_ucs;
//     kindOfReal             west_ucs;
//     kindOfReal             north_east_lat;
//     kindOfReal             north_east_lon;
//     kindOfReal             south_west_lat;
//     kindOfReal             south_west_lon;
//     kindOfReal             north_west_lat;
//     kindOfReal             north_west_lon;
//     kindOfReal             south_east_lat;
//     kindOfReal             south_east_lon;
//    } 


// ---------------------------------------------
//            MEMORY
//            ------
 
    T*             buffer=NULL;
    T**            pt_buffer;
    pt_buffer = (T**)calloc(1,sizeof(T*));
//    prorad_flags          *flags=NULL;
    kindOfLogical         *flags_d=NULL;
    KindOfByteInt         *flags_r=NULL;

    kindOfInt             *bpt;
//    prorad_flags          *fpt;
    kindOfLogical         *dpt=NULL;
    KindOfByteInt         *rpt=NULL;
    
    kindOfInt              nby;

    kindOfInt  n_of_slices=0;
    int i;
    int ix, iy;
    int istart, iend, reverse=0;
// ---------------------------------------------
//  Putng the radar info.
// ----------------------
cout <<"clssConrad.Write(): PROSAP"<<endl; 
    radar_t radar;
    radar = this->__volscn->Radar();
    strcpy( sitename, radar.name);
    wmoid = radar.iwmo;
    base_alt=radar.ground_hieght;
    antena_height=radar.tower_hieght;
    radar_lat_sphere=radar.latitude;
    radar_lon_sphere=radar.longitude;
//    strcpy( radar_system, radar.radarsystem);
//    strcpy( software, radar.radarsoftware);
    beamwidth = radar.beamwidth;

// --------------------------------------------------------
//   LOOP over data types excepted by CONRAD. (DBZ), (VEL)
//   -----------------------------------------
    for (int ity=0; ity < n_conrad_dty; ity++)
    {

        // ---------------------------------------------
        //   Opening output files. DBZ and VEL are in separate files.
        //   ---------------------
        strcpy(s,conraddir);
        strcat(s,"conrad_i.out");
        strcat(s, DataName[ daty[ity] ]);
        outf_i=fopen(s,"w");    
//cout<<s<<endl;

        strcpy(s,conraddir);
        strcat(s,"conrad_r.out");
        strcat(s, DataName[ daty[ity] ]);
        outf_r=fopen(s,"w");    
//cout<<s<<endl;

        strcpy(s,conraddir);
        strcat(s,"conrad_d.out");
        strcat(s, DataName[ daty[ity] ]);
        outf_d=fopen(s,"w");    
//cout<<s<<endl;

        strcpy(s,conraddir);
        strcat(s,"conrad_c.out");
        strcat(s, DataName[ daty[ity] ]);
        outf_c=fopen(s,"w");    
//cout<<s<<endl;

        // ---------------------------------------------
        //    Writing radarinfo
        //    -----------------
        fwrite( sitename,  charLen  , 1, outf_c);
        fwrite( &wmoid , sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &base_alt ,sizeof( kindOfReal ), 1, outf_r);
        fwrite( &antena_height ,sizeof( kindOfReal ), 1, outf_r);
        fwrite( &radar_lat_sphere ,sizeof( kindOfReal ), 1, outf_r);
        fwrite( &radar_lon_sphere ,sizeof( kindOfReal ), 1, outf_r);
        // ---------------------------------------------
        //    TIME
        //    -----------------------------
        //  Start time.
        radartime_t scan_start_epoch;
        memcpy(&scan_start_epoch, &(this->__volscn->GetStartTime()),sizeof(radartime_t));

        year=static_cast<kindOfInt>(scan_start_epoch.year);
        year=scan_start_epoch.year;
        month=static_cast<kindOfInt>(scan_start_epoch.month);
        day=static_cast<kindOfInt>(scan_start_epoch.day);
        hour=static_cast<kindOfInt>(scan_start_epoch.hour);
        minute=static_cast<kindOfInt>(scan_start_epoch.minute);
        second=static_cast<kindOfInt>(scan_start_epoch.second);
        //    Writing      scan_start_epoch
        fwrite( &year ,   sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &month ,  sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &day ,    sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &hour ,   sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &minute , sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &second , sizeof(kindOfInt  ), 1, outf_i);

        //  End time.
        radartime_t scan_end_epoch;

        memcpy(&scan_end_epoch, &(this->__volscn->GetEndTime()),sizeof(radartime_t));
        year=static_cast<kindOfInt>(scan_end_epoch.year);
        month=static_cast<kindOfInt>(scan_end_epoch.month);
        day=static_cast<kindOfInt>(scan_end_epoch.day);
        hour=static_cast<kindOfInt>(scan_end_epoch.hour);
        minute=static_cast<kindOfInt>(scan_end_epoch.minute);
        second=static_cast<kindOfInt>(scan_end_epoch.second);
        //    Writing      scan_end_epoch
        fwrite( &year ,   sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &month ,  sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &day ,    sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &hour ,   sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &minute , sizeof(kindOfInt  ), 1, outf_i);
        fwrite( &second , sizeof(kindOfInt  ), 1, outf_i);
        // ---------------------------------------------
        //    Total number of slices. (Trebalo bi razdvojiti DBZ I VEL.)
        //    -----------------------
cout<< "this->__volscn->NumberOfSweeps()= "<<this->__volscn->NumberOfSweeps()<<
" data type:"<<  DataName[daty[ity]]   <<endl;
        n_of_slices= 0;
        for (i=0; i < this->__volscn->NumberOfSweeps(); i++)
        {
            for (int j= 0; j< (*this->__volscn)[i]. NumberOfRDT(); j++)
            {
cout<<  DataName[ (*this->__volscn)[i][j].RadarDataType.RDT() ]<<endl;
                  if( (*this->__volscn)[i][j].RadarDataType.RDT()== daty[ity] ) 
                  n_of_slices++;
cout<<"n_of_slices= "<<n_of_slices<<endl;
            }
        }
cout<<"Conrad: n_of_slices= "<<n_of_slices<<endl;
        //    Writing      n_of_slices
        fwrite( &n_of_slices, sizeof(kindOfInt  ), 1, outf_i);
        // ---------------------------------------------
        //  General flags.
        //  -----------------------
        is_blocked= 0; //=static_cast<kindOfLogical>(); 
        block_percent=0; //=static_cast<kindOfInt>();     
        is_seaclutter=0; //=static_cast<kindOfLogical>(); 
        is_groundclutter=0; //=static_cast<kindOfLogical>(); 
        is_otherclutter=0;  //=static_cast<kindOfLogical>(); 
        clutter_probability=0; //=static_cast<kindOfInt>();     
        //>mwidth Classification (as in Meteo-France BUFR)
        // ---------------------------------------------
        //  Reflectivity flags.
        //  -----------------------
        is_drizzle = 0; //static_cast<KindOfByteInt>(); 
        is_largedrops = 0; //static_cast<KindOfByteInt>(); 
        is_rainhail = 0; //static_cast<KindOfByteInt>(); 
        is_sleet = 0; //static_cast<KindOfByteInt>(); 
        is_hail = 0; //static_cast<KindOfByteInt>(); 
        is_drysnow = 0; //static_cast<KindOfByteInt>(); 
        is_slush = 0; //static_cast<KindOfByteInt>(); 
        is_crystals = 0; //static_cast<KindOfByteInt>(); 
        // ---------------------------------------------
        // Order of slices: rising or faling elevation.  
        // ----------------------------
        istart = 0;
        iend   = this->__volscn->NumberOfSweeps();

        if ( iend > 1)
        {
            if (reverse = (*this->__volscn)[0].Geometry().Qmin(ELEVATION)
            >  (*this->__volscn)[iend-1].Geometry().Qmin(ELEVATION))
            {
                istart = iend - 1;
                iend   = -1;
            }
        }

        // ---------------------------------------------
        // LOOPS
        // -----

    
        for( i=istart; reverse ? i > iend  : i < iend ;reverse ? i-- : i++ )
        {

        for ( int j = 0; j < (*this->__volscn)[i].NumberOfRDT(); j++ )
        if (  (*this->__volscn)[i][ j ].RadarDataType.RDT() == daty[ity] ) 
        {
            strcpy( datatype, DataName[ daty[ity] ] );
            ppi_elevation = static_cast<kindOfReal>
              ((*this->__volscn)[i].Geometry().Qmin(ELEVATION));

            scan_start_epoch=this->__volscn->GetStartTime();
            scan_end_epoch=this->__volscn->GetEndTime();


            alfa= static_cast<kindOfReal>
              ( (*this->__volscn)[i][ daty[ity] ].RadarDataType.Slope() );
            beta= static_cast<kindOfReal>
              ((*this->__volscn)[i][ daty[ity] ].RadarDataType.Offset() );

            radar_sensibility= static_cast<kindOfReal>
              ( (*this->__volscn).Radar().sensibility );
            radar_constant   = static_cast<kindOfReal>
              ( (*this->__volscn).Radar().constant );
            azimuth_speed=(*this->__volscn)[i].AngularVelocity(); 
            is_doppler_mode= (*this->__volscn)[i][ j ].RadarDataType.RDT() 
            == VEL ? 1  : 0 ;

            mean_freq= 299792458.0/(*this->__volscn).Radar().w_lengh; //[Hz]
            beamwidth=(*this->__volscn).Radar().beamwidth ;

            zr_a=rprmiss;
            zr_b =rprmiss;

            if ( daty[ity] == DBZ )
            {
                zr_a=rprmiss;
                zr_b =rprmiss;
            }
            else
            {
                zr_a=rprmiss;
                zr_b =rprmiss;
            }


            x_size=     static_cast<kindOfInt>
              ( (*this->__volscn)[i].Geometry().Qn_point(X) );
            y_size=     static_cast<kindOfInt>
              ((*this->__volscn)[i].Geometry().Qn_point(Y));
            x_pix_size= static_cast<kindOfReal>
              ((*this->__volscn)[i].Geometry().Qstep(X))*1000.0; // [m]
            y_pix_size= static_cast<kindOfReal>
              ((*this->__volscn)[i].Geometry().Qstep(Y))*1000.0; // [m]

            buffer_size=static_cast<kindOfInt>(x_size*y_size);              

            flags_size= buffer_size;


//    Writing    prorad_cartesianslice

            fwrite( datatype,  charLen  , 1, outf_c);
            fwrite( &ppi_elevation ,    sizeof( kindOfReal ), 1, outf_r);
            fwrite( &alfa ,             sizeof( kindOfReal ), 1, outf_r);
            fwrite( &beta ,             sizeof( kindOfReal ), 1, outf_r);
            fwrite( &radar_sensibility ,sizeof( kindOfReal ), 1, outf_r);
            fwrite( &radar_constant ,   sizeof( kindOfReal ), 1, outf_r);
            fwrite( &azimuth_speed ,    sizeof( kindOfReal ), 1, outf_r);
            fwrite( &mean_freq ,        sizeof( kindOfReal ), 1, outf_r);
            fwrite( &beamwidth ,        sizeof( kindOfReal ), 1, outf_r);
            fwrite( &zr_a ,             sizeof( kindOfReal ), 1, outf_r);
            fwrite( &zr_b ,             sizeof( kindOfReal ), 1, outf_r);
            fwrite( &x_pix_size ,       sizeof( kindOfReal ), 1, outf_r);
            fwrite( &y_pix_size ,       sizeof( kindOfReal ), 1, outf_r);

            fwrite( &x_size ,      sizeof(kindOfInt  ), 1, outf_i);
            fwrite( &y_size ,      sizeof(kindOfInt  ), 1, outf_i);
            fwrite( &buffer_size , sizeof(kindOfInt  ), 1, outf_i);
            fwrite( &flags_size ,  sizeof(kindOfInt  ), 1, outf_i);

            buffer_size = ( (*this->__volscn)[i][ daty[ity] ].BufferSize() );


            if (!buffer)
            buffer=(T*)calloc(buffer_size,sizeof(T));
           
            *pt_buffer = buffer;
            (*this->__volscn)[i][ daty[ity] ].GetData( pt_buffer, buffer_size );
//            (*this->__volscn)[i][ daty[ity] ].PrintVals(512, 150,512- 150);

            //    Writing     buffer 
            fwrite(buffer,buffer_size*sizeof(T),1,outf_d);
            free(buffer);
            
            buffer = NULL;
            

/*   --------------- F L A G S ------------------------

//           bpt=buffer;

           if (!flags_d)
           flags_d=(kindOfLogical*)calloc(buffer_size,sizeof(kindOfLogical));
           dpt=flags_d;

           if (!flags_r)
           flags_r=(KindOfByteInt*)calloc(buffer_size,sizeof(KindOfByteInt));
           rpt=flags_r;

           for (iy=0; iy < y_size; iy++)
           for (ix=0; ix < x_size; ix++)
           {

               if (*bpt==255)
               {
                   is_nodata= 1;
                   is_rain =0;
               }
               else
               {
                   is_nodata= 0;
           
                   if (*bpt==0)
                   is_rain = 0;
                   else
                   {
                       is_rain = 1;
                       i_dobri1++;
                   }
               }
               bpt++;
           }

        printf("i_dobri1 = %d\n",i_dobri1);
        nby=static_cast<kindOfInt>(buffer_size*sizeof(kindOfInt));
       for (pixel=0; pixel < buffer_size; pixel++)
       if( buffer[pixel]!=255 and buffer[pixel] > 32)
       i_dobri2++;

//    Writing     flags 

//       nby=static_cast<kindOfInt>(flags_size*sizeof(prorad_flags));
//       fwrite(&nby,sizeof(kindOfInt),1,outf);
//       fwrite(flags,nby,1,outf);

*/
            break;
        } // j
        } // i

        fclose(outf_i);
        fclose(outf_r);
        fclose(outf_d);
        fclose(outf_c);

    } //ity
             return(0);

}
//---------------------------------------------------------------------------//

template < class T >
int clssConrad<T>::Write(const char *dir, const char *filename)
{

}
//---------------------------------------------------------------------------//
