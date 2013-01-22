
/*

      >>>>>>> Instructions <<<<<<<<<<<<<<<<

1. Replace NEWFORMAT with your format name. Use the same name as in the file name.
2. Replace MYTYPE with type of your radar data.
3. Follow subsequent instrucrions.

*/
//-------------------------------------------------------------------------//



using namespace std;
//-------------------------------------------------------------------------//
//              COMMAND LINE ARGUMENTS
//              argv:
//              1: $format 
//              2: $wmoid 
//              3: ${indir}$filename 
//              4  $plot_ppi 
//              --> Add your arguments if needed.
//-------------------------------------------------------------------------//

int ReadingNEWFORMATData(int args, char** argv, clssRadarVolScan< MYTYPE >  &vols)
{
/*
   1. You must have library for reding your data format.
   2. Read radar data from your file using your libraries.
   3. Replace ellipses (...) with your data.
   4. Replace MYTYPE with data type of your radar data. This can be any 
      of  basic C++ types; char, int, float, ... 
*/

    clssRadarDataType<MYTYPE> rdt;

    char *fn;
    if ( args > 1)
    fn = argv[3];
    else
    {
        cout << "File name is missing!" << endl;
        return(1);
    }

           //   READ YOUR RADAR DATA USING YOUR LIBRARIES !!!

cout << endl;
cout << "//=============================================="<<endl;
cout << "//      === Reading NEWFORMAT format data ==="<<endl;
cout << "//=============================================="<<endl;
cout << endl;

// >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
// -->  Put here reading of your radar data!
// -->   ...
// >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

cout << endl;
cout << "//   === End of reading NEWFORMAT format data ==="<<endl;
cout << "//=============================================="<<endl;
cout << endl;


 //--- Check that your volume scan is PPI type. 
  //              Return if not PPI.
    switch (...)
    {
    case ...:  //PPI
        break;
    default:
        return(2);
    }

//*****************************************************************************
//   Some declarations.
//*****************************************************************************
    MYTYPE                  *data=NULL;
    int                      data_size;
    clssRadarSweepGeometry   rsg;
    clssRadarData< MYTYPE >  rd;
    clssRadarSweep< MYTYPE > rdsw;

    radartime_t   start_time,   end_time;

    int number_of_sweeps ;
    double azimuth_min   ;
    double azimuth_max   ;
    double azimuth_step  ;
    int    number_of_rays;
    double R_min         ;
    double R_max         ;
    double R_step        ;
    int    number_of_bins; 
    double elevation     ;

    
    //     --  CODE --
    //      V = slope*( n - offset )
    //      V: physical value (reflectivity or  velocity)
    //      n: coded datas, those saved in file
    //      offset: codded value of V=0
    float          minval;        // Vi: min. vlue 
    float          maxval;        // Vx: max. value
    float          slope;         //  slope = alpha = (Vx - Vi)/(nx-ni)
    float          offset;        // 0=alpha*offs + beta
    MYTYPE         mincode;       // ni: min. code
    MYTYPE         maxcode;       // nx: max. code
    MYTYPE         no_data_val;


//*****************************************************************************
//  Fill in missing data!
//*****************************************************************************

    // - Radar site, radar charachteristics and measurement characterictics.
    radar_t radar;

    sscanf(argv[2],"%d",&radar.iwmo);

    /*double*/ radar.longitude      = ... 
    /*double*/ radar.latitude       = ...;
    /*double*/ radar.ground_hieght  = ...;
    /*double*/ radar.tower_hieght   = ...;
    /*double*/ radar.w_lengh        = ...;
    /*double*/ radar.beamwidth      = ...;
    /*float*/    radar.sensibility  = ...;
    /*float*/    radar.constant     = ...;
    /*double*/ radar.PRF            = ...;
    /*double*/ radar.puls_width     = ...;

    vols = radar;

  //--- Start time.
    start_time.year= ...;
    start_time.month= ...;
    start_time.day= ...;
    start_time.hour= ...;
    start_time.minute= ...;
    start_time.second= ...;

  //--- End time
    end_time.year= ...;
    end_time.month= ...;
    end_time.day= ...;
    end_time.hour= ...;
    end_time.minute= ...;
    end_time.second= ...;

    vols.PutTimes( start_time, end_time );

    // 1. Geometry (scan strategy).
    rsg.swt(PPI);

    number_of_sweeps = ...;

    for (int isw=0; isw < number_of_sweeps; isw++)
    {
    //  2. Description of PPI.
        azimuth_min    = ...;
        azimuth_max    = ...;
        azimuth_min    = ...;
        azimuth_max    = ...;
        azimuth_step   = ...;
        number_of_rays = ...;
        rsg.Q( AZIMUTH, azimuth_min, azimuth_max, azimuth_step, number_of_rays);

        R_min          = ...;
        R_max          = ...;
        R_step         = ...;
        number_of_bins = ...;
        rsg.Q( R, R_min, R_max, R_step,  number_of_bins);

        elevation      = ...;
        rsg.Q( ELEVATION,    elevation);

        rdsw = rsg;  // -providing sweep with geometry.

        rdsw.PutTimes( start_time, end_time,36 );

    // 3. Putting data in sweep.

        //  PREPARING DATA BUFFER.
        
        //  Data are saved in buffer one ray after another starting with 
        //  first ray at azimuth azimuth_min. Each ray is suposed to have 
        //  equal number of measurements, first one at R_min, next is at 
        //  R_min + R_step and so on.

        // -- Calculating the size of data buffer in bytes. --
        // All rays have the same number of bins. 
        data_size= number_of_rays*number_of_bins*sizeof(MYTYPE);
        //  -- Allocating memory for data buffer. --
        data=(MYTYPE*)calloc( data_size, sizeof( MYTYPE ) );

        //         R E F L E C T I V I T Y
        
        {  // Put reflectivity data, if available.

        // -- Giving a code for reflectivity. --
        // Physiscal value is calculated with formula: 
        //               physical_value = slope*( coded_value - offset)
        //It is also possible to use method Code_params_2 (see radial velocity).
        slope       =...;
        offset      =...;
        mincode     =...;
        maxcode     =...;
        no_data_val =...;
        rdt.Code_params_1(DBZ, slope, offset, mincode, maxcode, no_data_val );
        rd.RadarDataType = rdt;
        // Initializing data buffer. 
        for (int i=0; i < data_size; i++)
        data[i] = no_data_val;

//=================================================================
//  Fill data buffer with reflectevity.
// -->  ...
//=================================================================
        rd.PutData(  data, data_size);

        rdsw.AddRadarDatType(rdt);
        rdsw = rd;

        vols .AddRadarDatType(rdt);
        } // End of reflectivity data.

        //         R A D I A L  V E L O C I T Y
        
        {  // Put radial velocity data, if available.
        // -- Giving a code for radial velocity. --
        //It is also possible to use method Code_params_1 (see reflectivity).
        minval      =...;
        maxval      =...;
        mincode     =...;
        maxcode     =...;
        no_data_val =...;
        rdt.Code_params_2( VEL, minval, maxval, mincode, maxcode, no_data_val);
        rd.RadarDataType = rdt;
        // Initializing data buffer. 
        for (int i=0; i < data_size; i++)
        data[i] = no_data_val;
//=================================================================
//  Fill data buffer with radial velocity.
// -->  ...
//=================================================================
        rd.PutData(  data, data_size);

        rdsw.AddRadarDatType(rdt);
        rdsw = rd;

        vols .AddRadarDatType(rdt);
        } // End of radial velocity data.

        vols = rdsw;  // Adding sweep to the volume scan.
        free(data);
    }

cout << "================================================"<<endl;
cout <<  endl;
cout << "   --- Reading radar data --- END." << endl;
cout <<  endl;

    return(0);

}

