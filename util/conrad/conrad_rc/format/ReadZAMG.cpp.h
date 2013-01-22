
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

int ReadingZAMGData(int args, char** argv, clssRadarVolScan< unsigned char >  &vols)
{
/*
   1. You must have library for reding your data format.
   2. Read radar data from your file using your libraries.
   3. Replace ellipses (...) with your data.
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
cout << "//      === Reading ZAMG format data ==="<<endl;
cout << "//=============================================="<<endl;
cout << endl;

// >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
// -->  Put here reading of your radar data!
// -->   ...
// >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
// INPUT
        string zhfile, vhfile;
        char iswstr[2];
// BUFR
        bufr_t bufr_msg ;   /* structure holding encoded bufr message */
        varfl *vals=NULL;
        sect_1_t s1;
        dd *descriptor_base = NULL;
        int number_descriptors, nvals, nrows, ncols, ind, valpos, number_of_rays, number_of_bins;
        unsigned short *ImgBuffer=NULL;
        size_t number_values, found;

        memset (&s1, 0, sizeof (sect_1_t));


        isw = 0;
	zhfile=fn;

 	found=zhfile.find("sweep");
	sprintf(iswstr,"%d",isw);
	zhfile.replace(found,5,iswstr);
	cout << (char *)zhfile.c_str() << endl;

	memset (&bufr_msg, 0, sizeof (bufr_t));
	bufr_read_file (&bufr_msg,(char *)zhfile.c_str());

	   /* decode section 1 */
	if (isw == 0) {
	  if (!bufr_decode_sections01 (&s1, &bufr_msg)) {
		bufr_free_data (&bufr_msg);
		exit (EXIT_FAILURE);
	  }

	  /* read descriptor tables */
	  if (read_tables ((char *)".", s1.vmtab, s1.vltab, s1.subcent, s1.gencent) < 0) {
        	bufr_free_data (&bufr_msg);
		free_descs();
		exit (EXIT_FAILURE);
	  }
	}
	bufr_read_msg ((char *)bufr_msg.sec[4], (char *)bufr_msg.sec[3], (size_t)bufr_msg.secl[4], (size_t)bufr_msg.secl[3],
                    &descriptor_base, &number_descriptors, &vals, &number_values);


//***************************************************************************** 


cout << "//   === End of reading ZAMG format data ==="<<endl;
cout << "//=============================================="<<endl;
cout << endl;

 //--- Check that your volume scan is PPI type. 
  //              Return if not PPI.

    switch ()
    {
    case ...:  //PPI
        break;
    default:
        return(2);
    }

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

    /*double*/ radar.ground_hieght  = 200.;
    /*double*/ radar.tower_hieght   = 20.;
    /*double*/ radar.w_lengh        = 0.05;
    /*double*/ radar.beamwidth      = ...;
    /*float*/    radar.sensibility  = -112.0;
    /*float*/    radar.constant     = -112.0 +30.0;
    /*double*/ radar.PRF            = ...;
    /*double*/ radar.puls_width     = ...;


	for (ind = 0, valpos=-1; ind < number_values; ind++) {
		if (descriptor_base[ind].f == 0 || descriptor_base[ind].f == 3) valpos++;
		if (bufr_check_fxy (descriptor_base+ind, 0,4,1)) start_time.year=end_time.year=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,4,2)) start_time.month=end_time.month=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,4,3)) start_time.day=end_time.day=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,4,4)) start_time.hour=end_time.hour=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,4,5)) start_time.minute=end_time.minute=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,5,2)) radar.lat=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,6,2)) radar.lon=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,30,195)) number_of_rays=(int)vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,30,194)) number_of_bins=(int)vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,21,203)) r_1=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,21,204)) azimuth_1=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,21,202)) delta_azimuth=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,21,201)) delta_r=vals[valpos]/1000.;
		if (bufr_check_fxy (descriptor_base+ind, 0,2,135)) fix=vals[valpos];
		if (bufr_check_fxy (descriptor_base+ind, 0,31,1)) valpos+=vals[valpos]-1;
		if (bufr_check_fxy (descriptor_base+ind, 3,13,9)) {
		      valpos+=vals[valpos+1]+1;
		}
		if (bufr_check_fxy (descriptor_base+ind, 3,21,193)) {
		  rldec_to_mem (vals+valpos, &ImgBuffer, &nvals, &nrows, &ncols);
		  break;
		}
	}

    vols = radar;
    vols.PutTimes( start_time, end_time );

    // 1. Geometry (scan strategy).
    rsg.swt(PPI);

    number_of_sweeps = 7;

cout <<"ReadingZAMGData"<<" number_of_sweeps= "<<number_of_sweeps<<endl;
    for (int isw=0; isw < number_of_sweeps; isw++)
    {
        zhfile=fn;
        found=zhfile.find("sweep");
        sprintf(iswstr,"%d",isw);
        zhfile.replace(found,5,iswstr);
        cout << (char *)zhfile.c_str() << endl;

        memset (&bufr_msg, 0, sizeof (bufr_t));
        bufr_read_file (&bufr_msg,(char *)zhfile.c_str());

        bufr_read_msg ((char *)bufr_msg.sec[4], (char *)bufr_msg.sec[3], (size_t)bufr_msg.secl[4], (size_t)bufr_msg.secl[3],
                    &descriptor_base, &number_descriptors, &vals, &number_values);
        for (ind = 0, valpos=-1; ind < number_values; ind++) {
                if (descriptor_base[ind].f == 0 || descriptor_base[ind].f == 3) valpos++;
                //if (bufr_check_fxy (descriptor_base+ind, 0,4,1)) start_time.year=end_time.year=vals[valpos];
                //if (bufr_check_fxy (descriptor_base+ind, 0,4,2)) start_time.month=end_time.month=vals[valpos];
                //if (bufr_check_fxy (descriptor_base+ind, 0,4,3)) start_time.day=end_time.day=vals[valpos];
                //if (bufr_check_fxy (descriptor_base+ind, 0,4,4)) start_time.hour=end_time.hour=vals[valpos];
                //if (bufr_check_fxy (descriptor_base+ind, 0,4,5)) start_time.minute=end_time.minute=vals[valpos];

                if (bufr_check_fxy (descriptor_base+ind, 0,30,195)) number_of_rays=(int)vals[valpos];
                if (bufr_check_fxy (descriptor_base+ind, 0,30,194)) number_of_bins=(int)vals[valpos];

                if (bufr_check_fxy (descriptor_base+ind, 0,21,203)) R_min        = vals[valpos];
                if (bufr_check_fxy (descriptor_base+ind, 0,21,204)) azimuth_min  = vals[valpos];
                if (bufr_check_fxy (descriptor_base+ind, 0,21,202)) azimuth_step = vals[valpos];
                if (bufr_check_fxy (descriptor_base+ind, 0,21,201)) R_step       = vals[valpos]/1000.;
                if (bufr_check_fxy (descriptor_base+ind, 0,2,135))  elevation    = vals[valpos];

                if (bufr_check_fxy (descriptor_base+ind, 0,31,1)) valpos+=vals[valpos]-1;
                if (bufr_check_fxy (descriptor_base+ind, 3,13,9)) {
                      valpos+=vals[valpos+1]+1;
                }
                if (bufr_check_fxy (descriptor_base+ind, 3,21,193)) {
                  rldec_to_mem (vals+valpos, &ImgBuffer, &nvals, &nrows, &ncols);
                  break;
                }
        }

    //  2. Description of PPI.
        azimuth_max    = azimuth_min + 360;
        rsg.Q( AZIMUTH, azimuth_min, azimuth_max, azimuth_step, number_of_rays);

        R_max          = R_min + (number_of_bins-1)*R_step;
        rsg.Q( R, R_min, R_max, R_step,  number_of_bins);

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

        ucharBuffer = data;

        // -- Giving a code for reflectivity. --
        // Physiscal value is calculated with formula: 
        //               physical_value = slope*( codeed_value - offset)
        //It is also possible to use method Code_params_2 (see radial velocity).
        slope       = 1.0;
        offset      = 32;
        mincode     =...; //I suppose: 0
        maxcode     =...; //I suppose: 254
        no_data_val =...; //I suppose: 255
        rdt.Code_params_1(DBZ, slope, offset, mincode, maxcode, no_data_val );
        rd.RadarDataType = rdt;
        // Initializing data buffer. 
        for (int i=0; i < data_size; i++)
        data[i] = no_data_val;

//=================================================================
//  Fill data buffer with reflectevity.
// -->  ...
        for (ind=onedindex=0; ind<number_of_rays; ind++) {
                for (j=0; j<number_of_bins; j++,onedindex++) ucharBuffer[onedindex]=ImgBuffer[onedindex];
        }
//=================================================================
        rd.PutData(  data, data_size);
        rdsw.AddRadarDatType(rdt);
        rdsw = rd;
        vols .AddRadarDatType(rdt);
        } // End of reflectivity data.

        free(ImgBuffer); ImgBuffer=NULL;
        free(vals); vals=NULL;

        //         R A D I A L  V E L O C I T Y
        
        {  // Put radial velocity data, if available.

        vcharBuffer = data;

        // -- Giving a code for radial velocity. --
        //It is also possible to use method Code_params_1 (see ireflectivity).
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
        vhfile=zhfile;
        found=vhfile.find("ZH");
        vhfile.replace(found,2,"VH");

        memset (&bufr_msg, 0, sizeof (bufr_t));
        bufr_read_file (&bufr_msg, (char *)vhfile.c_str());
        bufr_read_msg ((char *)bufr_msg.sec[4], (char *)bufr_msg.sec[3], (size_t)bufr_msg.secl[4], (size_t)bufr_msg.secl[3],
                    &descriptor_base, &number_descriptors, &vals, &number_values);
        for (ind = 0, valpos=-1; ind < number_values; ind++) {
                if (descriptor_base[ind].f == 0 || descriptor_base[ind].f == 3) valpos++;
// I commented these two lines because I supposed that number_of_rays and number_of_bins are the same as for reflectivity. If this is not true you must free data and than allocate again, and vcharBuffer = data; and initialization of data, too.
                //              if (bufr_check_fxy (descriptor_base+ind, 0,30,195)) number_of_rays=(int)vals[valpos];
                //              if (bufr_check_fxy (descriptor_base+ind, 0,30,194)) number_of_bins=(int)vals[valpos];
                if (bufr_check_fxy (descriptor_base+ind, 0,31,1)) valpos+=vals[valpos]-1;
                if (bufr_check_fxy (descriptor_base+ind, 3,21,193)) {
                        rldec_to_mem (vals+valpos, &ImgBuffer, &nvals, &nrows, &ncols);
                        break;
                }
        }

        for (ind=onedindex=0; ind<number_of_rays; ind++) {
                vrays[ind]=vcharBuffer+onedindex;
                for (j=0; j<number_of_bins; j++,onedindex++) vcharBuffer[onedindex]=ImgBuffer[onedindex];
        }

//=================================================================
        rd.PutData(  data, data_size);
        rdsw.AddRadarDatType(rdt);
        rdsw = rd;
        vols .AddRadarDatType(rdt);
        } // End of radial velocity data.
        free(ImgBuffer); ImgBuffer=NULL;
        free(vals); vals=NULL;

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


