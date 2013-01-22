
#include "clssIRIS.h"

//-------------------------------------------------------------------------//

    clssRadarDataType<unsigned char> iris_rdt;
    RadarData_t     *AvailableDataType;

    int MeasuredDataTypes();
    int CheckDataType(int it);
//-------------------------------------------------------------------------//
    clssIRIS IRISdata;

using namespace std;
//-------------------------------------------------------------------------//
//  argv:
// 1: $format 
// 2: $wmoid 
// 3: ${indir}$filename 
// 4: $plot_ppi 
//-------------------------------------------------------------------------//

int ReadingIRISRAWData(int args, char** argv, clssRadarVolScan< unsigned char >  &vols)
{
cout <<  endl;
cout << "   --- ReadingIRISRAWData ---" << endl;
cout <<  endl;
/*
   1. You must have library for reding your data format.
   2. Read radar data from your file using your libraries.
   3. Replace ellipses (...) with your data.
   4. Replace unsigned char with data type of your radar data. This can be any 
      of  basic C++ types; char, int, float, ... 
*/
           //   READ YOUR RADAR DATA USING YOUR LIBRARIES !!!

cout << endl;
cout << "//=============================================="<<endl;
cout << "//      === Reading IRISRAW format data ==="<<endl;
cout << "//=============================================="<<endl;
cout << endl;
//  Put here reading of your radar data!
    char *fn;
    if ( args > 1)
    fn = argv[3];
    else
    {
        cout << "File name is missing!" << endl;
        return(1);
    }
cout <<"fn= "<<fn<<endl; 
system("pwd");
    IRISdata.ReadIRISRAW(fn);
 //--- Check that your volume scan is PPI type. 
  //              Return if not PPI.
    switch (IRISdata.IngSummHea.tcf.scan.ant_scan_mod)
    {
    case 1:  //PPI
        break;
    case 4:  //PPI cnont.
        break;
    default:
cout<< IRISdata.IngSummHea.tcf.scan.ant_scan_mod <<endl; 
cout<< "ReadingIRISRAWData: DOSAO!!!!"<<endl;
        return(2);
    }

cout << endl;
cout << "//   === End of reading IRISRAW format data ==="<<endl;
cout << "//=============================================="<<endl;
cout << endl;


//*****************************************************************************
//  Fill in missing data!
//*****************************************************************************


    unsigned char                 *data=NULL;
    int                      data_size;
    clssRadarSweepGeometry   rsg;
    clssRadarData< unsigned char >     rd;
    clssRadarSweep< unsigned char >    rdsw;

    radartime_t   start_time,   end_time;

    int number_of_sweeps ;
    double azimuth_min   ;
    double azimuth_max   ;
    double azimuth_step  ;
    int    number_of_rays;
    double R_min         ;
    double R_max         ;
    double R_step        ;
    int    number_of_bins; // == (R_max - R_min) / R_step
    double elevation     ;

    float       minval;        // Vi: min. vlue 
    float       maxval;        // Vx: max. value
    float       slope;         //  slope = alpha = (Vx - Vi)/(nx-ni)
    float       offset;        // 0=alpha*offs + beta
    unsigned char         mincode;       // ni: min. code
    unsigned char         maxcode;       // nx: max. code
    unsigned char         no_data_val;

//*****************************************************************************

    // - Radar site amd charachteristics, and measurement characterictics.
    radar_t radar;
    // - radar site
//    strcpy ( radar.name/*[41]*/           , ... );

    /*int*/  //  radar.iwmo           = 14256;

        sscanf(argv[2],"%d",&radar.iwmo);

    /*double*/ radar.longitude      = 45.0*((1.0*IRISdata.IngSummHea.icf.longitude)/0x20000000);
    /*double*/ radar.latitude       = 45.0*((1.0*IRISdata.IngSummHea.icf.latitude)/0x20000000);
if (radar.iwmo == 14024 )
{
    /*double*/ radar.ground_hieght  = IRISdata.IngSummHea.icf.h_of_radar -18;
    /*double*/ radar.tower_hieght   = 18;
}
else
{
    /*double*/ radar.ground_hieght  = IRISdata.IngSummHea.icf.h_of_ground;
    /*double*/ radar.tower_hieght   = IRISdata.IngSummHea.icf.h_of_radar;
}
    // - radar characteristics
//    /*double*/ radar.transm_freq    = ...;
    /*double*/ radar.w_lengh        = IRISdata.IngSummHea.tcf.misc.w_len/10000.0000; // [m]
    /*double*/ radar.beamwidth      = 2; // [Deg]
//    /*double*/ radar.pik_power      = ...;
//    /*double*/ radar.mean_power     = ...;
//    /*int*/    radar.polarisation   = ...; // 0: horizontal, 1: vertical, 4: double
//    /*double*/ radar.gain           = ...;
    /*float*/    radar.sensibility       = -112;
    /*float*/    radar.constant          = -112+30;

    // - signal processing
//    /*int*/    radar.side_lob       = ...;     // suppressino of side lobs
//    /*int*/    radar.polariz_decoup = ...;
//    /*int*/    radar.echo_treatm    = ...;
    // - antena rotaion
//    /*double*/ radar.azim_velocity  = ...;
//    /*double*/ radar.elev_velocity  = ...;
//    /*double*/ radar.azim_error     = ...;
//    /*double*/ radar.elev_error     = ...;
//    /*double*/ radar.rotation_sens  = ...;
    // - signal
    /*double*/ radar.PRF            = IRISdata.IngSummHea.tcf.dsp.PRF;
    /*double*/ radar.puls_width     = IRISdata.IngSummHea.tcf.dsp.Pulse_with;
    // - range averaginag
//    /*int*/    radar.range_ave      = ...;
//    /*int*/    radar.samples        = ...;
    // - other
//    strcpy ( radar.radarsystem/*[51]*/    , ... );
//    strcpy ( radar.radarsoftware/*[101]*/ , ... );

    vols = radar;

//  Kinds of radar data.

    // Reflectivity.
    // Velocity.
    MeasuredDataTypes();
    {
  //--- Start time.
        int s=IRISdata.phdr.pcf.ing_time.sec_snc_mdngt;

        start_time.year=IRISdata.phdr.pcf.ing_time.year;
        start_time.month=IRISdata.phdr.pcf.ing_time.month;
        start_time.day=IRISdata.phdr.pcf.ing_time.day;
        start_time.hour=s/3600;
        s=s%3600;
        start_time.minute=s/60;
        start_time.second=s%60;

  //--- End time
        s=IRISdata.phdr.pcf.ing_time.sec_snc_mdngt+5*3600;

        end_time.year=IRISdata.phdr.pcf.ing_time.year;
        end_time.month=IRISdata.phdr.pcf.ing_time.month;
        end_time.day=IRISdata.phdr.pcf.ing_time.day;
        end_time.hour=s/3600;
        s=s%3600;
        end_time.minute=s/60;
        end_time.second=s%60;
    }
/*
*/
 //-------------------------------------------------------------------------//
    int ity;
 //--- My declarations ---------------------------------------------------//
    unsigned char   *ray_buffer = NULL;
    unsigned char   *ptbuff;
    unsigned char   **ray =NULL;
    int             *ray_lenght = NULL;
    unsigned long    buffer_size=0;
 //-------------------------------------------------------------------------//


//  Preparing a sweep.

    // 1. Geometry (scan strategy).

    rsg.swt(PPI);

    azimuth_min    = 360*(static_cast<double>(IRISdata.IngSummHea.tcf.scan.ppi.start_azim)
                     /65536.0);
    azimuth_max    = 360*(static_cast<double>(IRISdata.IngSummHea.tcf.scan.ppi.end_azim)
                     /65536.0);
    azimuth_min    = 0.0;
    azimuth_max    = 360.0;
    azimuth_step   = static_cast<double>(IRISdata.IngSummHea.tcf.scan.ang_res)/1000;
//cout<< "azimuth_min= "<<azimuth_min <<" azimuth_max= " << azimuth_max<<endl;

    number_of_sweeps =  IRISdata.IngSummHea.icf.nu_sweep_done;

        vols.PutTimes( start_time, end_time );

    for (int isw=0; isw < number_of_sweeps; isw++)
    if (IRISdata.IRISrays[0][isw] != NULL )
    {
//    number_of_rays = IRISdata.IDhdr[0][0].nu_of_ray;
//    number_of_rays = IRISdata.IDhdr[isw][0].nu_of_ray;
    number_of_rays = IRISdata.IDhdr[isw][0].nu_ray_in_360;

    rsg.Q(  AZIMUTH,  azimuth_min,  azimuth_max,  azimuth_step,  number_of_rays );


        R_min          = static_cast<double>(IRISdata.IngSummHea.tcf.rng.range_first_bin)
                         /100000;
        R_max          = static_cast<double>(IRISdata.IngSummHea.tcf.rng.range_last_bin)
                         /100000;
        R_step         = static_cast<double>(IRISdata.IngSummHea.tcf.rng.out_bin_step)
                         /100000;
        number_of_bins = IRISdata.IngSummHea.tcf.rng.n_out_range_bin; 
        number_of_bins = 0;

        for (  ity=0; ity < IRISdata.n_types ; ity++ )
        for (int ir=0; ir < number_of_rays; ir++)
        {
            if(number_of_bins<IRISdata.IRISrays[ity][isw][ir]->hdr.nu_bin_in_ray)
            number_of_bins = IRISdata.IRISrays[ity][isw][ir]->hdr.nu_bin_in_ray;
            R_max          = R_min + R_step*number_of_bins;
            rsg.Q( R, R_min, R_max, R_step,  number_of_bins);
        }
cout<<"isw= "<<isw<<"number_of_bins= "<< number_of_bins<<endl;

        for (  ity=0; ity < IRISdata.n_types ; ity++ )
        {
        elevation      = IRISdata.IngSummHea.tcf.scan.ppi.elev_list[isw]/182.;
//cout<<isw <<"  R_min= "<<R_min<<" R_max= " << R_max<<" R_step= "<<R_step;
//cout << "number_of_bins= "<< number_of_bins <<endl;
        rsg.Q( ELEVATION,    elevation);
        rdsw = rsg;  // -providing sweep with geometry.
        rdsw.PutTimes( start_time, end_time,36 );
//        rsg.Description();


    // 3. Putting data in sweep.
    
            if( CheckDataType( ity ) )
            {
                data_size=0;
                if (ray_lenght )
                free ( ray_lenght  );
                ray_lenght=(int*)calloc(IRISdata.IDhdr[isw][ity].nu_of_ray+1,sizeof(int));
                if ( ray )
                free ( ray );
                ray=(unsigned char**)calloc(IRISdata.IDhdr[isw][ity].nu_of_ray+1, 
                sizeof(unsigned char *));
                for (int ir=0; ir < IRISdata.IDhdr[isw][ity].nu_of_ray; ir++)
                {
                    ray[ir]        = ((unsigned char*)IRISdata.IRISrays[ity][isw][ir]+12);
                    ray_lenght[ir] = IRISdata.IRISrays[ity][isw][ir]->hdr.nu_bin_in_ray;
                    data_size     += ray_lenght[ir];
                }

                if( data )
                free ( data  );
                data=(unsigned char*)calloc( data_size, sizeof( unsigned char ) );
                ptbuff = data;
                for (int ir=0; ir < IRISdata.IDhdr[isw][ity].nu_of_ray; ir++)
                {
                    memcpy(ptbuff, ray[ir], ray_lenght[ir]*sizeof(unsigned char));
                    ptbuff += ray_lenght[ir];
                }

                rd.RadarDataType = iris_rdt;
                rd.PutData(  data, data_size);

                rdsw.AddRadarDatType(iris_rdt);
                rdsw = rd;

                vols .AddRadarDatType(iris_rdt);

            }
        }
//        rdsw.Geometry().Description();
        vols = rdsw;  // Adding sweep to the volume scan.
//        vols[isw].Geometry().Description();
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
cout <<  endl;
cout << "   --- ReadingIRISRAWData --- END" << endl;
cout <<  endl;

    return(0);

}

/////////////////////////////////////////////////////////////////////



int MeasuredDataTypes()
{
    int i;
    int ity;
    ity=0;
    AvailableDataType = (RadarData_t *) calloc(IRISdata.n_types, sizeof(RadarData_t) );
    // Repeat this for each data type.
    for (i = 0; i < SIGMET_NTYPES; i++) 
    if ( IRISdata.IngSummHea.tcf.dsp.curr_dat_ty_msk.word_0 & type_masks[i]) 
    {
        if (i == DB_XHDR) {
            AvailableDataType[ity++] = NODATA;
        }
        else
        if (i == DB_DBT) {
            AvailableDataType[ity++]=DBT;
        }
        else
        if (i == DB_DBZ) {
            AvailableDataType[ity++]=DBZ;
        }
        else
        if (i == DB_ZDR) {
            AvailableDataType[ity++]=ZDR;
        }
        else
        if (i == DB_VEL) {
            AvailableDataType[ity++]=VEL ;
        }
        else
        if (i == DB_WIDTH) {
            AvailableDataType[ity++]=WIDTH ;
        }
        else
        AvailableDataType[ity++] = NODATA;
    }
/*
*/
    return( ity );
}

int CheckDataType(int it)
{
    switch ( AvailableDataType[it] )
    {
    case DBZ:
//                cout << DataName[AvailableDataType[it]] <<endl;
                iris_rdt.Code_params_1(DBZ, 0.5, 64, 0, 254,255);
                return ( 1 );
    case DBT:
//                cout << DataName[AvailableDataType[it]] <<endl;
                iris_rdt.Code_params_1(DBZ, 0.5, 64, 0, 254,255);
                return ( 1 );
/*
*/
    case VEL:
                float            vNyquist;
//                cout << DataName[AvailableDataType[it]] <<endl;
                vNyquist = IRISdata.IngSummHea.tcf.dsp.PRF*IRISdata.IngSummHea.tcf.misc.w_len/40000.0000;
                switch (IRISdata.IngSummHea.tcf.dsp.multi_PRF_mode)
                {
                case 0:
//                     cout<< "       Unfolding: 1:1"<<endl;
                     break;
                case 1:
                     vNyquist=2*vNyquist;
//                     cout<< "       Unfolding: 2:3"<<endl;
                     break;
                case 2:
                     vNyquist=3*vNyquist;
//                     cout<< "       Unfolding: 3:4"<<endl;
                     break;
                case 3:
                     vNyquist=4*vNyquist;
//                     cout<< "       Unfolding: 4:5"<<endl;
                     break;
                }
                iris_rdt.Code_params_2( VEL, -vNyquist, vNyquist, 1, 255,0);
                return ( 1 );
    default:
                return ( 0 );
    }
}

//*****************************************************************************

