
#include "clssSimpleFormat.h"

//-------------------------------------------------------------------------//



using namespace std;
//-------------------------------------------------------------------------//
//              COMMAND LINE ARGUMENTS
//              argv:
//              1: $format 
//              2: $wmoid 
//              3: ${indir}$filename 
//              4: $plot_ppi 
//              --> Add your arguments if needed.
//-------------------------------------------------------------------------//

int ReadingSimpleFormatData(int args, char** argv, clssRadarVolScan< unsigned char >  &vols)
{
/*
   1. You must have library for reding your data format.
   2. Read radar data from your file using your libraries.
   3. Replace ellipses (...) with your data.
   4. Replace unsigned char with data type of your radar data. This can be any 
      of  basic C++ types; char, int, float, ... 
*/

    clssRadarDataType<unsigned char> rdt;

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
cout << "//      === Reading SimpleFormat format data ==="<<endl;
cout << "//=============================================="<<endl;
cout << endl;

// >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
// -->  Put here reading of your radar data!
// -->   ...
// >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    clssSimpleFormat<unsigned char> simple_data;

    simple_data.Read(fn);
cout<< "HEADER"<<endl;
    simple_data.PrintHeader();
cout<< "CODE"<<endl;
    simple_data.PrintCode();
    simple_data.PrintSweeps();
cout << endl;
cout << "//   === End of reading SimpleFormat format data ==="<<endl;
cout << "//=============================================="<<endl;
cout << endl;

 //--- Check that your volume scan is PPI type. 
  //              Return if not PPI.
/*
    switch ()
    {
    case ...:  //PPI
        break;
    default:
        return(2);
    }
*/
//*****************************************************************************
//   Some declarations.
//*****************************************************************************
    unsigned char                  *data=NULL;
    int                      data_size;
    clssRadarSweepGeometry   rsg;
    clssRadarData< unsigned char >  rd;
    clssRadarSweep< unsigned char > rdsw;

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
    unsigned char         mincode;       // ni: min. code
    unsigned char         maxcode;       // nx: max. code
    unsigned char         no_data_val;



//*****************************************************************************
//  Fill in missing data!
//*****************************************************************************

    // - Radar site, radar charachteristics and measurement characterictics.
    radar_t radar;

    sscanf(argv[2],"%d",&radar.iwmo);

    /*double*/ radar.longitude      = simple_data.header.radar_longitude;
    /*double*/ radar.latitude       = simple_data.header.radar_latitude;
    /*double*/ radar.ground_hieght  = simple_data.header.radar_ground_hieght;
    /*double*/ radar.tower_hieght   = simple_data.header.radar_tower_hieght;
    /*double*/ radar.w_lengh        = simple_data.header.radar_w_lengh;
    /*double*/ radar.beamwidth      = simple_data.header.radar_beamwidth;
    /*float*/    radar.sensibility  = simple_data.header.radar_sensibility;
    /*float*/    radar.constant     = simple_data.header.radar_constant;
    /*double*/ radar.PRF            = simple_data.header.radar_PRF;
    /*double*/ radar.puls_width     = simple_data.header.radar_puls_width;

    vols = radar;

  //--- Start time.
    start_time.year= simple_data.header.start_time_year;
    start_time.month= simple_data.header.start_time_month;
    start_time.day= simple_data.header.start_time_day;
    start_time.hour= simple_data.header.start_time_hour;
    start_time.minute= simple_data.header.start_time_minute;
    start_time.second= simple_data.header.start_time_second;

  //--- End time
    end_time.year= simple_data.header.end_time_year;
    end_time.month= simple_data.header.end_time_month;
    end_time.day= simple_data.header.end_time_day;
    end_time.hour= simple_data.header.end_time_hour;
    end_time.minute= simple_data.header.end_time_minute;
    end_time.second= simple_data.header.end_time_second;

    vols.PutTimes( start_time, end_time );

    // 1. Geometry (scan strategy).
    rsg.swt(PPI);

    number_of_sweeps = simple_data.header.number_of_sweeps;

cout <<"ReadingSimpleFormatData"<<" number_of_sweeps= "<<number_of_sweeps<<endl;
    for (int isw=0; isw < number_of_sweeps; isw++)
    {
cout<<endl <<"ReadingSimpleFormatData  "<<"isw= "<<isw<<endl;
    //  2. Description of PPI.
        azimuth_min    = simple_data.sweep[isw].azimuth_min;
        azimuth_max    = simple_data.sweep[isw].azimuth_max;
        azimuth_step   = simple_data.sweep[isw].azimuth_step;
        number_of_rays = simple_data.sweep[isw].number_of_rays;
        rsg.Q( AZIMUTH, azimuth_min, azimuth_max, azimuth_step, number_of_rays);

        R_min          = simple_data.sweep[isw].R_min;
        R_max          = simple_data.sweep[isw].R_max;
        R_step         = simple_data.sweep[isw].R_step;
        number_of_bins = simple_data.sweep[isw].number_of_bins;
//cout <<"ReadingSimpleFormatData"<<R_min<<endl;
//cout <<"ReadingSimpleFormatData"<<R_max<<endl;
//cout <<"ReadingSimpleFormatData"<<R_step<<endl;
//cout <<"ReadingSimpleFormatData"<<number_of_bins<<endl;
        rsg.Q( R, R_min, R_max, R_step,  number_of_bins);
//cout <<"ReadingSimpleFormatData"<<endl;

        elevation      = simple_data.sweep[isw].elevation;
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
        data_size= number_of_rays*number_of_bins*sizeof(unsigned char);
        //  -- Allocating memory for data buffer. --
        data=(unsigned char*)calloc( data_size, sizeof( unsigned char ) );

        //         R E F L E C T I V I T Y
        
        {  // Put reflectivity data, if available.

        // -- Giving a code for reflectivity. --
        // Physiscal value is calculated with formula: 
        //               physical_value = slope*( codeed_value - offset)
        //It is also possible to use method Code_params_2 (see radial velocity).
        slope       =simple_data.DBZ_code.slope;
        offset      =simple_data.DBZ_code.offset;
        mincode     =simple_data.DBZ_code.mincode;
        maxcode     =simple_data.DBZ_code.maxcode;
        no_data_val =simple_data.DBZ_code.no_data_val;
        rdt.Code_params_1(DBZ, slope, offset, mincode, maxcode, no_data_val );
        rd.RadarDataType = rdt;
        // Initializing data buffer. 
        for (int i=0; i < data_size; i++)
        data[i] = no_data_val;

//=================================================================
//  Fill data buffer with reflectevity.
// -->  ...
        memcpy (data, simple_data.sweep[isw].DBZ_data, data_size );
//=================================================================
cout <<"simple_data.sweep["<<isw<<"].DBZ_data"<<endl;
        rd.PutData(  data, data_size);
        rdsw.AddRadarDatType(rdt);
        rdsw = rd;
        vols .AddRadarDatType(rdt);
        } // End of reflectivity data.

        //         R A D I A L  V E L O C I T Y
        
        {  // Put radial velocity data, if available.
        // -- Giving a code for radial velocity. --
        //It is also possible to use method Code_params_1 (see ireflectivity).
        minval      =simple_data.VEL_code.minval;
        maxval      =simple_data.VEL_code.maxval;
        mincode     =simple_data.VEL_code.mincode;
        maxcode     =simple_data.VEL_code.maxcode;
        no_data_val =simple_data.VEL_code.no_data_val;
        rdt.Code_params_2( VEL, minval, maxval, mincode, maxcode, no_data_val);
        rd.RadarDataType = rdt;
        // Initializing data buffer. 
        for (int i=0; i < data_size; i++)
        data[i] = no_data_val;
//=================================================================
//  Fill data buffer with radial velocity.
// -->  ...
        memcpy (data, simple_data.sweep[isw].VEL_data, data_size );
//=================================================================
cout <<"simple_data.sweep["<<isw<<"].VEL_data"<<endl;
        rd.PutData(  data, data_size);
        rdsw.AddRadarDatType(rdt);
        rdsw = rd;
        vols .AddRadarDatType(rdt);
        } // End of radial velocity data.

cout <<isw<<"  vols = rdsw"<<endl;
cout << "vols.NumberOfSweeps(): "<<vols.NumberOfSweeps()<<endl;
        vols = rdsw;  // Adding sweep to the volume scan.
        free(data);
    }

cout << "================================================"<<endl;
cout <<  endl;
cout << "   --- Control output ---" <<endl;
cout <<  endl;
cout << "vols.NumberOfSweeps(): "<<vols.NumberOfSweeps()<<endl;
    for ( int i = 0; i < vols.NumberOfSweeps(); i++)
    {

        vols[i].Geometry().Description();
//        vols[i][DBZ].PrintVals(360, 240,0);

    }

cout << "================================================"<<endl;

cout << "   --- Reading radar data --- END." << endl;
cout <<  endl;

    return(0);

}

