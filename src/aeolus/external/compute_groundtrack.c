 /******************************************************************************
 *
 * Project     : EXPCFI
 * Copyright   : ESA
 *
 * Module      : groundtrack_example.c
 *
 * Functions   : 
 *
 * Purpose     : Example program for the ground-track calulation
 *
 * Disclaimer    This code is part of a test suit allowing to generate tracks of the Aeolus 
 *               line of sight intersection with the ground, based on orbit prediction data.
 *               
 *               ESA will not be responsible for errors in results produced with this tool,
 *               e.g. when running it on platforms other than those specified for the Aeolus
 *               L2bP code or when using it with input data other than those delivered with
 *               the tool. Any problems or malfunctions shall be reported to ESA.
 *               
 *               Modifications to the source code shall be clearly indicated in the  
 *               change history. 
 *
 * History:      +--------------------------------------------------------------------------------+
 *               | Version |  Date  |       Name        | Change                                  |
 *               |--------------------------------------------------------------------------------|
 *               |    1.0  |02/03/09|        ESA        | First version                           |
 *               |    1.1  |30/09/09|        ESA        | Interpolation included
Reading order of nadir and 35 deg swath files corrected

 *               |    1.2  |14/04/10|        ESA        | Array [x,y] -> Array[x][y]
 *               |                                      | Decl. inconsistency of interpol func corrected             
 *               +--------------------------------------------------------------------------------+
 *               |    1.3  |12/05/10|        ESA        | Correct handling of exit status
 *               |    1,4  |27/07/10|        ESA        | Bug in interpolate when crossing 0 deg fixed
 *                                                      | sec_anx correctly computed
 *               |    1.5  |01/11/10|        ESA        | Modified header text (disclaimer added) |
 *               
 *               |    1.6  |16/01/14|        ECMWF      | Fixed bug when number of orbit points is > 
 *                                                        number in LUT.  Created new sec_anx_interp
 *                                                        array, rather than overwriting sec_anx
 *                                                        Also fixed bug in calculated time since 2000.
 *                                                        M. Rennie                               | 
 ******************************************************************************/

#include <math.h>
#include <tgmath.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX_STRING 256
#define MAXNORBIT 199
#define GROUND_TRACK 1
#define TORBIT 0.0642202
#define NINTLUT 1200
#define EXIT_SUCCESS 0
#define EXIT_FAILURE 1

double tutc[MAXNORBIT], pos[MAXNORBIT][3], vel[MAXNORBIT][3];
long orbit[MAXNORBIT], norbits;

double to_2pi (double ang);

double to_360 (double ang);

double utc_sec2000(char buf[]);
int groundtrack(char fname[]);
int readorbprefile(char fname[]);
int find_orbits(double t1,double t2, int *i1, int *i2, int *ilow, int *ihigh);
int write_config_file(int entry, int nint);

/* Main program */
/* ------------ */

int main (int argc, char *argv[])
{
int i, i1, i2, ierr, ientry, nint, ilow, ihigh;
char config_filename[24], output_file[80], input_file[80];
double t1, t2;
double tmjd, tsec, long1, lat1, long2, lat2;
long iorb;
FILE *fp_out, *fp_in;

if (argc != 6) {
  printf("Usage : compute_groundtrack <ORBPRE file> <start time> <stop time> <nint> <prefix>\n");
  exit(EXIT_FAILURE);
} else {
  ierr=0;
  ientry=1;
  ierr=readorbprefile(argv[1]);
  sscanf(argv[2],"%lf",&t1);
  sscanf(argv[3],"%lf",&t2);
  sscanf(argv[4],"%d",&nint);
  if (nint<20 || nint>10000) {
    printf("Number of points must be 20-10000\n");
    exit(EXIT_FAILURE);
  }
  ierr=find_orbits(t1,t2,&i1,&i2,&ilow,&ihigh);
  if (ierr == 1) exit(EXIT_FAILURE);
  if (ilow == 1) t1=tutc[0];
  if (ihigh == 1) t2=tutc[norbits-1]+TORBIT;

/* Open output file */

   sprintf(output_file,"%s_%13.9lf_%13.9lf.txt",argv[5],t1,t2);
   if ((fp_out = fopen(output_file,"w")) == NULL)
   {
	 printf("\nCannot open output file %s for writing\n",output_file);
	 exit(EXIT_FAILURE);
   }

  for (i=i1; i<i2+1; i++) {
    sprintf(config_filename,"config_file_%05d.tmp",orbit[i]);
    ierr=write_config_file(i,nint); 
    if (ierr == 1) exit(EXIT_FAILURE);

    ierr=groundtrack(config_filename);
    if (ierr == 1) exit(EXIT_FAILURE);

    sprintf(input_file,"swath_long_lat_%05d.tmp",orbit[i]);
    if ((fp_in = fopen(input_file,"r")) == NULL)
    {
	 printf("\nCannot open input file %s for reading\n",input_file);
	 exit(EXIT_FAILURE);
    }
	while (!feof(fp_in)) {
       	  fscanf (fp_in,"%lf %ld %lf %lf %lf %lf %lf\n",
          &tmjd,&iorb,&tsec,&long1,&lat1,&long2,&lat2);
          if(t1 <= tmjd && tmjd <= t2)
       	    fprintf (fp_out,"%lf %ld %lf %lf %lf %lf %lf\n",
            tmjd,iorb,tsec,long1,lat1,long2,lat2);
        }
        fclose(fp_in);
}
  fclose(fp_out);
  exit(EXIT_SUCCESS);
}
}

#ifdef GROUND_TRACK
int groundtrack(char conffile[])
{

    
   long j, num_swath_points, num_swath_points1;
	
   char input_file[MAX_STRING],output_file[MAX_STRING];
   char input_filename_nadir[MAX_STRING],input_filename_35deg[MAX_STRING], output_filename[MAX_STRING];
	   
   FILE *fp_in,*fp_in2, *fp_in3, *fp_out;
   
   double *sec_anx, *sec_anx_interp, *longitude_35deg, *latitude_35deg, *longitude_nadir, *latitude_nadir;
   double *groundtrack_lon_35deg, *groundtrack_lat_35deg, *utc_time, *groundtrack_lon_nadir, *groundtrack_lat_nadir;
   double sec, lon, lat;
   double t, x, y, z, vx, vy, vz;
   double t_anx, x_anx, y_anx, z_anx;
   double anx_lon;
   long orbit;
   
   /* Variables for auxiliary calculations */
   double pi = 3.14159265358979323846;
   double rad,deg;
   double interpolate(double val[], long entry, long nint);

   pi = 2.0*asin(1.0);
   rad = pi / 180.0;
   deg = 1.0 / rad;
   

  /* ------------------------------------------------------------------------ */
  /* Data read from the configuration file									  */
  /* ------------------------------------------------------------------------ */

   strcpy(input_file,conffile);
  
   if ((fp_in = fopen(input_file,"r")) == NULL)
   {
	 printf("\nCannot open configuration file %s for reading\n",conffile);
	 return(1);
   }
	
   fscanf(fp_in,"%ld\n",&orbit); 
   fscanf(fp_in,"%lf\n",&t); 
   fscanf(fp_in,"%lf\n",&x); 
   fscanf(fp_in,"%lf\n",&y); 
   fscanf(fp_in,"%lf\n",&z);
   fscanf(fp_in,"%lf\n",&vx); 
   fscanf(fp_in,"%lf\n",&vy); 
   fscanf(fp_in,"%lf\n",&vz);
   fscanf(fp_in,"%ld\n",&num_swath_points);
   fscanf(fp_in,"%s\n",input_filename_nadir);
   fscanf(fp_in,"%s\n",input_filename_35deg);
   fscanf(fp_in,"%s\n",output_filename);
   num_swath_points1=NINTLUT;

   
  /* ------------------------------------------------------------------------ */
  /* Allocate memory														 */
  /* ------------------------------------------------------------------------ */
	   
	 sec_anx  = (double *)  malloc ( num_swath_points1 * sizeof(double) );
   sec_anx_interp = (double *)  malloc ( num_swath_points * sizeof(double) );
	 longitude_35deg  = (double *)  malloc ( num_swath_points1 * sizeof(double) );
	 latitude_35deg  = (double *)  malloc ( num_swath_points1 * sizeof(double) );
	 groundtrack_lon_35deg  = (double *)  malloc ( num_swath_points * sizeof(double) );
	 groundtrack_lat_35deg  = (double *)  malloc ( num_swath_points * sizeof(double) ); 
	 longitude_nadir  = (double *)  malloc ( num_swath_points1 * sizeof(double) );
	 latitude_nadir  = (double *)  malloc ( num_swath_points1 * sizeof(double) );
	 groundtrack_lon_nadir  = (double *)  malloc ( num_swath_points * sizeof(double) );
	 groundtrack_lat_nadir  = (double *)  malloc ( num_swath_points * sizeof(double) ); 
	 utc_time = (double *)  malloc ( num_swath_points * sizeof(double) ); 

  /* ------------------------------------------------------------------------ */
  /* Read input swath files													  */
  /* ------------------------------------------------------------------------ */

	if ((fp_in2 = fopen(input_filename_35deg,"r")) == NULL)
	   {
		  printf ("Can't open file %s for reading\n",input_filename_35deg);
		  return(1);
	   }
	   
	j=0;
	while (!feof(fp_in2))
	{
		fscanf (fp_in2,"%lf %lf %lf\n",&sec, &lon, &lat);
		sec_anx[j] = sec;
		longitude_35deg[j] = lon;
		latitude_35deg[j] = lat;
		j++;
	}
	
	if ((fp_in3 = fopen(input_filename_nadir,"r")) == NULL)
	   {
		  printf ("Can't open input file %s for reading\n",input_filename_nadir);
		  return(1);
	   }
	   
	j=0;
	while (!feof(fp_in3))
	{
		fscanf (fp_in3,"%lf %lf %lf\n",&sec, &lon, &lat);
		sec_anx[j] = sec;
		longitude_nadir[j] = lon;
		latitude_nadir[j] = lat;
		j++;
	}   
	   
	   
  /* ------------------------------------------------------------------------ */
  /* Compute ANX longitude of requested orbit								  */
  /* ------------------------------------------------------------------------ */

   t_anx = t - z/vz/86400.0;
   x_anx = x + vx*(t_anx-t)*86400.0;
   y_anx = y + vy*(t_anx-t)*86400.0;
   z_anx = z + vz*(t_anx-t)*86400.0;
   
   anx_lon = to_360(deg*atan2(y_anx,x_anx));
			

 /* ------------------------------------------------------------------------ */
  /* Open output file for writing								             */
  /* ------------------------------------------------------------------------ */
			
   if ((fp_out = fopen(output_filename,"w")) == NULL)
   {
	  printf ("Can't open output file for writing\n");
	  return(1);
   }
	   
   for (j=0;j<num_swath_points;j++)
   {
		groundtrack_lon_nadir[j] =  to_360(anx_lon + interpolate(longitude_nadir,j,num_swath_points));
		groundtrack_lat_nadir[j] = interpolate(latitude_nadir,j,num_swath_points);
		groundtrack_lon_35deg[j] =  to_360(anx_lon + interpolate(longitude_35deg,j,num_swath_points));
		groundtrack_lat_35deg[j] = interpolate(latitude_35deg,j,num_swath_points);
    /*
    printf("sec_anx[j]=%14.9lf sec_anx[j+1]=%14.9lf\n",sec_anx[j],sec_anx[j+1]);
    */
    sec_anx_interp[j] = interpolate(sec_anx,j,num_swath_points);
		utc_time[j] = t_anx + sec_anx_interp[j]/86400.0;
		fprintf(fp_out,"%14.9lf %ld %lf %lf %lf %lf %lf\n",utc_time[j], orbit, sec_anx_interp[j], groundtrack_lon_nadir[j], groundtrack_lat_nadir[j], groundtrack_lon_35deg[j], groundtrack_lat_35deg[j]);
   }
	
	
	fclose(fp_in); 
	fclose(fp_in2); 
	fclose(fp_in3); 
    fclose(fp_out);

	free(longitude_35deg);
	free(latitude_35deg);
	free(groundtrack_lon_35deg);
	free(groundtrack_lat_35deg); 
	free(sec_anx);
    free(sec_anx_interp);
	free(longitude_nadir);
	free(latitude_nadir);
	free(groundtrack_lon_nadir);
	free(groundtrack_lat_nadir); 
	free(utc_time); 
   
  return(0);
}

double to_360 ( double ang)
{
	
	
/* Variables for auxiliary calculations */
   double pi = 3.14159265358979323846;
   double rad,deg,radang;

   pi = 2.0*asin(1.0);
   rad = pi / 180.0;
   deg = 1.0 / rad;
   
   radang=ang*rad;
   return deg*to_2pi(radang);

}


double to_2pi (double ang) {

double my_ang;
double pi = 3.14159265358979323846;

   if (ang < 0.0)
     {
     my_ang = ang+(1L-(long)((ang)/(2*pi)))*2*pi;
     }
   else if (ang > 2*pi)
     {
     my_ang = ang-((long)((ang)/(2*pi)))*2*pi;
     }
   else
     {
     my_ang = ang;
     }

   if (my_ang == 2*pi) my_ang = 0.0;

   return(my_ang);

}
#endif
int readorbprefile(char fname[]) 
{
/*
Description: Reads the ORBPRE fil and stores data in external arraye
Input      : fname - File name
Return     : Error code
*/
extern double tutc[MAXNORBIT], pos[MAXNORBIT][3], vel[MAXNORBIT][3];
extern long orbit[MAXNORBIT], norbits;
long  ldum;
FILE *fp_in, *fopen();
double ddum;
int i, j;
char buf[26];

   if ((fp_in = fopen(fname,"r")) == NULL)
   {
	 printf("\nCannot open file %s for reading\n",fname);
	 return(1);
   }

   fscanf(fp_in,"%ld\n",&norbits); 
   printf("%ld orbits found\n",norbits);

   for (i=0; i<norbits; i++) {
     fscanf(fp_in,"%ld\n",&ldum); 
     orbit[i]=ldum;
     /* printf("%d %ld\n",i,ldum); */
   }

   for (i=0; i<norbits; i++) {
     fscanf(fp_in,"%s\n",buf); 
     tutc[i]=utc_sec2000(buf);
     /* printf("%d %s %lf\n",i,buf,tutc[i]); */
   }

   for (j=0; j<3; j++) {
     for (i=0; i<norbits; i++) {
       fscanf(fp_in,"%lf\n",&ddum); 
       pos[i][j]=ddum;
     }
   }

   for (j=0; j<3; j++) {
     for (i=0; i<norbits; i++) {
       fscanf(fp_in,"%lf\n",&ddum); 
       vel[i][j]=ddum;
     }
   }


   fclose(fp_in);
   return(1);
}

int find_orbits(double t1, double t2, int *i1, int *i2, int *ilow, int *ihigh)
{
/*
Description: Checks the start and stop times and find the first and last orbit
Input      : t1 - Start time UTC
             t2 - Stop time
Output     : i1 - Start orbit
             i2 - Stop orbit
             ilow - 1 if t1 < first time in ORBPRE file, 0 otherwise
             ihigh - 1 if t2 < last time in ORBPRE file, 0 otherwise
Return     : ierr - 0 no error
                    1 error
*/
int i=0;
double t;
*i1=0;
*i2=0;
*ilow=0;
*ihigh=0;

if (t1 >= t2) {
  printf("Error: Start time %lf must be < than stop time %lf\n",t1,t2);
  return 1;
}

if (t1 > tutc[norbits-1]+TORBIT) {
  printf("Error: Start time %lf > ANX time for last orbit+1\n",t1);
  return 1;
}

if (t2 < tutc[0]) {
  printf("Error: Stop time %lf < ANX time for 1st orbit\n",t2);
  return 1;
}


while (tutc[i] < t1 && i < norbits-1) {
  *i1=i;
  i++;
}
if (i > 0) 
  *i1--;
else {
  printf("Warning: Start time %lf out of range - GT truncated\n",t1);
  *ilow=1;
}

*i2=*i1+1;
while (tutc[i] < t2 && i < norbits-1) {
  i++;
  *i2=i;
}

if (tutc[*i2]+TORBIT < t2) {
  printf("Warning: Stop time %lf out of range - GT truncated\n",t2);
  *ihigh=1;
  return 0;
}

return 0;
}

double utc_sec2000(buf)
/*
Description : Finds the UTC since 1/1/2000 froma charcter string
Input       : buf - character string
Return      : UTC
*/
char  buf[];
{
unsigned short int imday[12] = {31,28,31,30,31,30,31,31,30,31,30,31};
/*ar *utc0="2016-03-07T04:21:28.332000"; */
/*          012345678901234567890123456 */
int year, month, months, day, days, hours, minutes, seconds;
int i, nleap, idum;
unsigned long isec2000;
double dsec2000;
char buf9[10];

year=(buf[2]-48)*10+buf[3]-48;
month=(buf[5]-48)*10+buf[6]-48;
day=(buf[8]-48)*10+buf[9]-48;
hours=(buf[11]-48)*10+buf[12]-48;
minutes=(buf[14]-48)*10+buf[15]-48;
seconds=(buf[17]-48)*10+buf[18]-48;

/* Leap days since 2000 excluding possible leap day in year */
nleap = (year-1)/4 +1;

/* Handle  possible leap day in year */
if (year % 4 == 0) imday[1]=29;

months = 0;
days=day;
while (months < month-1) {
  /* M. Rennie bug fix, month to months in index */
  days += imday[months];    
  months++;
}

isec2000=86400*(365*year+nleap)+(days-1)*86400 + hours*3600 + minutes*60 + seconds;
/* strcpy(buf9,&buf[17]); */
for (i=0; i<6; i++)
  buf9[i]=buf[20+i];
buf9[6]='\0';
/*  printf("%s%d%d%d\n",buf9,year,nleap,days); */
 sscanf(buf9,"%d",&idum);  
dsec2000 = (double) isec2000;
dsec2000 /= 86400.0l;

return dsec2000;
}

int write_config_file(entryno,nint)
int entryno, nint;
/*
Description: Writes the configuration file as input to the low-level GT program
Input      : entryno - Entry number in ORBPRE arrays
             nint - Number of GT points per orbit
Return     : Error code
*/
{
extern double tutc[MAXNORBIT], pos[MAXNORBIT][3], vel[MAXNORBIT][3];
extern long orbit[MAXNORBIT];
char output_filename[24];
FILE *fp_out, *fopen();
int i;

   sprintf(output_filename,"config_file_%05d.tmp",orbit[entryno]);

   if ((fp_out = fopen(output_filename,"w")) == NULL)
   {
          printf ("Can't open output file %s for writing\n",output_filename);
          return(1);
   }
   fprintf(fp_out,"%ld\n",orbit[entryno]);
   fprintf(fp_out,"%lf\n",tutc[entryno]);
   for (i=0; i<3; i++)
     fprintf(fp_out,"%lf\n",pos[entryno][i]);
   for (i=0; i<3; i++)
     fprintf(fp_out,"%lf\n",vel[entryno][i]);
   fprintf(fp_out,"%d\n",nint);
   fprintf(fp_out,"swath_data_nadir.txt\n");
   fprintf(fp_out,"swath_data_35deg.txt\n");
   fprintf(fp_out,"swath_long_lat_%05ld.tmp\n",orbit[entryno]);

fclose(fp_out);
return(0);
}

double interpolate(val, entry, nint)
double val[];
long entry, nint;
/*
Description: Interpolates within the nadir and 35 Deg input files
Input      : val - Array ith the value to interpolate for
             entry - Entry [0..nint]
             nint - Number of GT points per orbit
Return     : Error code
*/
{
long j1, j2;
double j1d, vald, slope;

j1 = (entry*NINTLUT)/nint;
j1d = ((double)  (entry*NINTLUT))/((double) nint);
j2=j1+1;
if (j2 < NINTLUT) 
   slope=val[j2]-val[j1];
else
   slope=val[j1]-val[j1-1];
   if (slope < -350.0) slope +=360.0;
   if (slope > 350.0) slope -=360.0;
  vald=val[j1]+slope*(j1d - ((double) j1));
/*
printf("j=%d j1=%d j1d=%lf slope=%lf vald=%lf\n",entry,j1,j1d,slope,vald);
*/
return vald;
}
