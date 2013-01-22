#include <iostream>
#include <limits>
#include <float.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <list>
//#include <iostream>


using namespace std;

#include "RadarClasses.h"


//***************************************************************************//

#include "formatincl.h"

//----------------------------------------------------------------------------//
//                     ---  Radar data types  ---                             //

    RadarData_t daty;

    float       minval;

    float       maxval;

    float       slope;

    float       offset;

    unsigned char           offset_uc;

    unsigned char           mincode_uc;

    unsigned char           maxcode_uc;

    unsigned char           no_data_val_uc;


    float           offset_f;

    float           mincode_f;

    float           maxcode_f;

    float           no_data_val_f;


    float           offset_int;

    float           mincode_int;

    float           maxcode_int;

    float           no_data_val_int;


    float min_v;

    float max_v;

  clssRadarDataType<unsigned char> dt_uc_dbz;
  clssRadarDataType<unsigned char> dt_uc_vel;

  clssRadarDataType<float>         dt_f_vel;
  clssRadarDataType<float>         dt_f_dbz;

  clssRadarDataType<int>         dt_int_vel;
  clssRadarDataType<int>         dt_int_dbz;

  void MakeRadarDataTypes();
//----------------------------------------------------------------------------//

  float          values[360*10];

  float          **pt_values;

  clssRadarData<unsigned char> rd_uc_dbz;
  clssRadarData<unsigned char> rd_uc_vel;

  clssRadarData<float>         rd_f_dbz;
  clssRadarData<float>         rd_f_vel;

  clssRadarData<float>         rd_int_dbz;
  clssRadarData<float>         rd_int_vel;

  void MakeData();
//----------------------------------------------------------------------------//
  clssRadarSweepGeometry PPIgeometry;
  clssRadarSweepGeometry hPPIgeometry;

  void MakeGeometry();
//----------------------------------------------------------------------------//
  clssRadarSweep<unsigned char> sw_uc;
  clssRadarSweep<float> sw_f;
  clssRadarSweep<float> sw_f_hppi;
  clssRadarSweep<int> sw_int;
  clssRadarSweep<int> sw_int_hppi;

//----------------------------------------------------------------------------//
  radar_t radar;

  clssRadarVolScan<unsigned char> vs_uc;
  clssRadarVolScan<float> vs_f;
  clssRadarVolScan<float> vs_f_hppi;
  clssRadarVolScan<int> vs_int;
  clssRadarVolScan<int> vs_int_hppi;


  void MakePlot();

  clssConrad<int>        outConrad(512,512);

/*****************************************************************************/

list<char *> fmtname;

void add(const char * fna)
{
    char *s;
    s=(char*)calloc(strlen(fna),sizeof(char));
    strcpy(s,fna);
    fmtname.push_back(s);
}


extern "C" 
int readRD(int args, char**argv)
{

//  argv:
// 1: $format 
// 2: $wmoid 
// 3: indir}$filename 
// 4: $outdir 
// 5: $conrad_dir 
// 6  $plot_ppi 
// 7  %Y%m%d%H%M_%WMOID.bfr

cout << "readRD: DOSAO!!!";
    MakeRadarDataTypes();
    vs_uc.AddRadarDatType(dt_uc_dbz);
    vs_uc.AddRadarDatType(dt_uc_vel);

// --- List of known formats.
add("NONE");
#include "formatname.h"

    int iret;
    int i, format=-1;
    int plot=0;
    list<char *>::iterator it;
    
    for (i=0; i<args; i++)
    printf("%s\n",argv[i]);


        enum format_t
        {
            NONE
#include "formattype.h"
        };     

       
        format=NONE;
        char infmt[20]="IRISRAW";
        int ifmt=0;
        strcpy(infmt,argv[1]);

cout << "FORMAT: "<< argv[1] <<endl;

        for ( it=fmtname.begin() ; it != fmtname.end(); it++ )
        {
            if (!strcmp(*it,infmt))
            {
                format=ifmt;
cout << "format type: "<< ifmt<<endl;
                break;
            }
            ifmt++;
        }
                
        switch ( format )
        {

#include "formatcase.h"

        default:
                 cout<<endl<< " *** Unknown data format: ";
                 cout<<infmt<<"! ***"<<endl;

                 cout<< endl<<"     *** Known formats are:"<<endl;
                 list<char *>::iterator it;
                 for ( it=fmtname.begin() ; it != fmtname.end(); it++ )
                 cout<< "         - "<<*it <<  endl;
                 cout<<  endl;
                 return(20);
        }

    vs_int.AddRadarDatType(dt_int_dbz);
    vs_int.AddRadarDatType(dt_int_vel);
    vs_int = vs_uc;

    for (int i=0; i< vs_int.NumberOfSweeps(); i++)
    {
//    vs_int[i][DBZ].PrintVals(360,240,0);
    }

    outConrad.AddRadarDatType(dt_int_dbz);
    outConrad.AddRadarDatType(dt_int_vel);
    outConrad = vs_int;
    
    for (int i=0; i< outConrad.volscn().NumberOfSweeps(); i++)
    {
 //   (outConrad.volscn() )[i][DBZ].PrintVals(512,512,0);

    }

    outConrad.Write();


//=================================================================


        if (args>4)
        sscanf(argv[4],"%d",&plot);
        

        if ( plot )
        {
            MakePlot();

        }

    return(0);
}

/*****************************************************************************/
void MakeRadarDataTypes()
{

    daty           = DBZ;
    slope          = 0.5;
    offset_uc      = 64;
    mincode_uc     = 0;
    maxcode_uc     = 254;
    no_data_val_uc = 255;
    dt_uc_dbz.Code_params_1( daty, slope, offset_uc, mincode_uc, maxcode_uc, no_data_val_uc);

    daty           = VEL;
    min_v = -16.0;
    max_v =  16.0;
    mincode_uc     = 1;
    maxcode_uc     = 255;
    no_data_val_uc = 0;
    dt_uc_vel.Code_params_2(daty, min_v, max_v, mincode_uc, maxcode_uc, no_data_val_uc);

    //---------------------------------------//
    daty           = DBZ;
    slope          = 0.5;
    offset_f      = 64;
    mincode_f     = 0;
    maxcode_f     = 254;
    no_data_val_f = 255;
    dt_f_dbz.Code_params_1( daty, slope, offset_uc, mincode_f, maxcode_f, no_data_val_f);

    daty           = VEL;
    min_v = -59.5;
    max_v =  60.0;
    mincode_f     = 1.0;
    maxcode_f     = 240.0;
    no_data_val_f = 0.0;
    dt_f_vel.Code_params_2(daty, min_v, max_v, mincode_f, maxcode_f, no_data_val_f);

    //---------------------------------------//
    daty           = DBZ;
    slope          = 0.5;
    offset_int      = 64;
    mincode_int     = 1;
    maxcode_int     = 254;
    no_data_val_int = 0;
    dt_int_dbz.Code_params_1( daty, slope, offset_int, mincode_int, maxcode_int, no_data_val_int);

    daty           = VEL;
    min_v = -59.5;
    max_v =  60.0;
    mincode_int     = 1;
    maxcode_int     = 240;
    no_data_val_int = 0;
    dt_int_vel.Code_params_2(daty, min_v, max_v, mincode_int, maxcode_int, no_data_val_int);


}
/*****************************************************************************/
void MakeGeometry()
{

    PPIgeometry.swt(PPI);
    PPIgeometry.Q( AZIMUTH, 0.0, 360.0, 1.0, 360);
    PPIgeometry.Q( ELEVATION,1);
    PPIgeometry.Q( R, 1.0,10.0, 1.0, 10);

    hPPIgeometry.swt( HProj_PPI );
    hPPIgeometry.Q( X, 0, 20, 0, 20 );
    hPPIgeometry.Q( Y, 0, 20, 0, 20 );
    hPPIgeometry.Q( ELEVATION, (PPIgeometry.Qmin(ELEVATION) ) );
}

void MakePlot()
{
    clssGnuPlot<float>        outPlot(512,512);

    vs_f.AddRadarDatType(dt_f_dbz);
    vs_f.AddRadarDatType(dt_f_vel);
    vs_f = vs_uc;

    outPlot.AddRadarDatType(dt_f_dbz);
    outPlot.AddRadarDatType(dt_f_vel);
    //outPlot = vs_f;
    outPlot = outConrad.volscn();
    
    for (int i=0; i< outPlot.volscn().NumberOfSweeps(); i++)
    {
//    (outPlot.volscn() )[i].Opis();

cout << "++++++++++++++++++++++++++++++++++++++++++++++++"<<endl;
//    ((outPlot.volscn() )[i])[DBZ].PrintVals(20,10,10);
    outPlot[i][DBZ].Write("","ISPIS");
    outPlot[i][VEL].Write("","ISPIS");
cout << "+++++!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"<<endl;
    }

}

