#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "bufrlib.h"
#include "aemettemplatel2.h"

static int aemet_callback3 (varfl val, int ind);
static int aemet_callback2 (varfl val, int ind);
static int aemet_callback1 (varfl val, int ind);

static aemet_t radar_data;

void aemetoperal2_ (const char *filename,   /* BUFR file to decode */
                    float metarr[],         /* metadata */ 
                    float dbzcnts[], float vrcnts[], float wcnts[], /* dbz,vr and w counts */ 
                    int *retcode)

{
  bufr_t bufr_msg ;
  sect_1_t s1;
  char *tabdir;
  char *verbose;
  int ok, desch, ndescs, subsets, i, j, ff, xx, yy, nr, nc, nt;
  int nbitmaps=0; 
  dd *dds = NULL, descr;

 /* initialize counts and radar_data structure */

  radar_data.dbzdata=NULL;
  radar_data.vrdata=NULL;
  radar_data.wdata=NULL;

  radar_data.wmoblock=0;
  radar_data.wmostat=0;
  radar_data.year=0;
  radar_data.month=0;
  radar_data.day=0;
  radar_data.hour=0;
  radar_data.min=0;
  radar_data.sec=0;
  radar_data.radar_lat=0.;
  radar_data.radar_lon=0.;
  radar_data.radar_height=0.;
  radar_data.constantdB=0.;
  radar_data.beamwidth=0.;
  radar_data.antennah=0.;
  radar_data.mean_feq=0.;
  radar_data.prf=0.;
  radar_data.psw=0.;
  radar_data.dBZo=0.;
  radar_data.n_pulses=0;
  radar_data.twowatte=0.;
  radar_data.r_binsize=0.;
  radar_data.az_resolution=0.;
  radar_data.r_binoffset=0.;
  radar_data.az_offset=0.;
  radar_data.ncols=0;
  radar_data.nrows=0;
  radar_data.antenna_elev=0.;
  radar_data.antenna_spin=0;
  radar_data.dbz_offset=0.;
  radar_data.dbz_incr=0.;
  radar_data.vr_offset=0.;
  radar_data.vr_incr=0.;
  radar_data.w_offset=0.;
  radar_data.w_incr=0.;
  
/*  printf("filename %s\n",filename); */ 
  
  memset (&bufr_msg, 0, sizeof (bufr_t));
  
  if ( ! bufr_read_file (&bufr_msg, filename) ) { *retcode=-1; return; } 
  if ( ! bufr_decode_sections01 (&s1, &bufr_msg) ) { *retcode=-1; return; }

  if ( (verbose=getenv("OPERA_BUFR_DEC_VERBOSE")) == NULL ) { 
  printf("aemetoperal2: set OPERA_BUFR_DEC_VERBOSE /= 0 for extended printout\n");
  verbose = (char *) "0"; }

  if ( strcmp(verbose,"1") == 0 ) {
  printf("\n");
  printf("bufr_edition %d\n",_bufr_edition);
  printf("\n");
  printf("BUFR master table %d\n",s1.mtab);
  printf("Originating/generating center %d\n",s1.gencent);
  printf("Originating/generating subcenter %d\n",s1.subcent);
  printf("Update sequence number %d\n",s1.updsequ);
  printf("optional section %d\n",s1.opsec);
  printf("Data Category type (BUFR Table A) %d\n",s1.dcat);
  printf("Data Category sub-type %d\n",s1.dcatst);
  printf("International Data Category sub-type %d\n",s1.idcatst);
  printf("Version number of master tables used %d\n",s1.vmtab);
  printf("Version number of local tables used %d\n",s1.vltab);
  printf("Year of century %d\n",s1.year);
  printf("Month %d\n",s1.mon);
  printf("Day %d\n",s1.day);
  printf("Hour %d\n",s1.hour);
  printf("Minute %d\n",s1.min);
  printf("Second (used as of BUFR edition 4) %d\n",s1.sec);
  printf("\n"); } 

  if ( (tabdir=getenv("OPERA_BUFR_TABDIR")) == NULL ) { 
  printf("mycpl2: OPERA_BUFR_TABDIR not set\n");
  tabdir = (char *) "./";
  }

  if ( strcmp(verbose,"1") == 0 ) { printf("OPERA BUFR tables directory is %s\n",tabdir); }

  if ( read_tables (tabdir, s1.vmtab, s1.vltab, s1.subcent, s1.gencent) < 0 ) { *retcode=-1; return; }

  /* open bitstreams for section 3 (description section) */

  desch = bufr_open_descsec_r(&bufr_msg, &subsets);
  ok = (desch >= 0);

  /* ... and 4 (data section) */

  if (ok) ok = (bufr_open_datasect_r(&bufr_msg) >= 0);

  /* calculate number of data descriptors  */

  ndescs = bufr_get_ndescs (&bufr_msg);

  /* allocate memory and read data descriptors from bitstream */

  if (ok) ok = bufr_in_descsec (&dds, ndescs, desch);

  if ( ok < 1  ) { *retcode=-1; return; }
 
  if ( strcmp(verbose,"2") == 0 ) {
  printf("\n");
  printf("Number of Subsets %d\n",subsets);
  printf("\n"); }

  /* Test on descriptors and eventually print them out */
  
  for ( i=0; i<ndescs; i++) {

  if ( strcmp(verbose,"2") == 0 )
  printf("\n Descriptor %2.2d F(type) %1.1d X(class) %2.2d Y(entry in class) %3.3d\n",i,(dds+i)->f,(dds+i)->x,(dds+i)->y);

  memcpy (&descr, dds + i, sizeof (dd));

  if (descr.f == 0) { 
     if ((j = get_index (ELDESC, &descr)) < 0) { 
     printf ("Unknown data descriptor found: F=%d, X=%d, Y=%d !\n",descr.f, descr.x, descr.y);*retcode=-1;return;}

     ff = (dds+i)->f;
     xx = (dds+i)->x;
     yy = (dds+i)->y;

     if ( strcmp(verbose,"2") == 0 ) show_desc(ff,xx,yy);     

  } else if (descr.f == 3) { 
     if ((j = get_index (SEQDESC, &descr)) < 0) { 
     printf ("Unknown data descriptor found: F=%d, X=%d, Y=%d !\n",descr.f, descr.x, descr.y);*retcode=-1;return;}

     ff = (dds+i)->f;
     xx = (dds+i)->x;
     yy = (dds+i)->y;

     if (bufr_check_fxy (dds+i, 3,21,193)) nbitmaps++; 

     if ( strcmp(verbose,"2") == 0 ) show_desc(ff,xx,yy); 
  
  } else if (descr.f == 1 && strcmp(verbose,"1") == 0  ) { 
     printf("Replication descriptor\n");

  } else if (descr.f == 2 && strcmp(verbose,"1") == 0  ) {
     printf("Data modification descriptor\n"); 
  }  

  /* End of loop on descriptors */
  } 

  if ( strcmp(verbose,"2") == 0 ) printf("nbitmaps %d \n",nbitmaps);

  /* we expect only one subset */

  if ( subsets > 1 ) { printf("Unexpected number of subsets %d\n",subsets); *retcode=-1; return; } 
 
 /* output data to the global data structure radar_data */
 
   if ( nbitmaps == 3 ) {
   while (ok && subsets-- )
       ok = bufr_parse_out (dds, 0, ndescs - 1, aemet_callback3, 1);
   } else if ( nbitmaps == 2 ) {
   while (ok && subsets-- )
       ok = bufr_parse_out (dds, 0, ndescs - 1, aemet_callback2, 1);
   } else if ( nbitmaps == 1 ) {
   while (ok && subsets-- )
       ok = bufr_parse_out (dds, 0, ndescs - 1, aemet_callback1, 1);
   } else {
     printf("Wrong number of bitmaps! %d\n",nbitmaps); 
     *retcode=-1;
     return;
   }
 
  /* transfer to FORTRAN arrays and check on expected values */

  metarr[0]= (float) radar_data.wmoblock;
  metarr[1]= (float) radar_data.wmostat;
  metarr[2]= (float) radar_data.year;
  metarr[3]= (float) radar_data.month;
  metarr[4]= (float) radar_data.day;
  metarr[5]= (float) radar_data.hour;
  metarr[6]= (float) radar_data.min;
  metarr[7]= (float) radar_data.sec; 
  metarr[8]= (float) radar_data.radar_lat;
  metarr[9]= (float) radar_data.radar_lon; 
  metarr[10]= (float) radar_data.radar_height;
  metarr[11]=(float) radar_data.constantdB;
  metarr[12]=(float) radar_data.beamwidth;
  metarr[13]=(float) radar_data.antennah;
  metarr[14]=(float) radar_data.mean_feq;
  metarr[15]=(float) radar_data.prf;
  metarr[16]=(float) radar_data.psw;
  metarr[17]=(float) radar_data.dBZo;
  metarr[18]=(float) radar_data.n_pulses;
  metarr[19]=(float) radar_data.twowatte;
  metarr[20]=(float) radar_data.r_binsize;
  metarr[21]=(float) radar_data.az_resolution;
  metarr[22]=(float) radar_data.r_binoffset;
  metarr[23]=(float) radar_data.az_offset;
  metarr[24]=(float) radar_data.ncols;
  metarr[25]=(float) radar_data.nrows;
  metarr[26]=(float) radar_data.antenna_elev;
  metarr[27]=(float) radar_data.antenna_spin;
  metarr[28]=(float) radar_data.dbz_offset;
  metarr[29]=(float) radar_data.dbz_incr;
  metarr[30]=(float) radar_data.vr_offset;
  metarr[31]=(float) radar_data.vr_incr;
  metarr[32]=(float) radar_data.w_offset;
  metarr[33]=(float) radar_data.w_incr; 

  if ( strcmp(verbose,"2") == 0 ) {
  printf("\n");
  printf("radar_data.wmoblock %d\n",radar_data.wmoblock);
  printf("radar_data.wmostat  %d\n",radar_data.wmostat);
  printf("radar_data.year %d\n",radar_data.year);
  printf("radar_data.month %d\n",radar_data.month);
  printf("radar_data.day %d\n",radar_data.day);
  printf("radar_data.hour %d\n",radar_data.hour);
  printf("radar_data.min %d\n",radar_data.min);
  printf("radar_data.sec %d\n",radar_data.sec); 
  printf("radar_data.radar_lat %f\n",radar_data.radar_lat);
  printf("radar_data.radar_lon %f\n",radar_data.radar_lon);
  printf("radar_data.radar_height %f\n",radar_data.radar_height);
  printf("radar_data.constantdB %f\n",radar_data.constantdB);
  printf("radar_data.beamwidth %f\n",radar_data.beamwidth);
  printf("radar_data.antennah %f\n",radar_data.antennah);
  printf("radar_data.mean_feq %f\n",radar_data.mean_feq);
  printf("radar_data.prf %f\n",radar_data.prf);
  printf("radar_data.psw %f\n",radar_data.psw);
  printf("radar_data.dBZo %f\n",radar_data.dBZo);
  printf("radar_data.n_pulses %d\n",radar_data.n_pulses);
  printf("radar_data.twowatte %f\n",radar_data.twowatte);
  printf("radar_data.r_binsize %f\n",radar_data.r_binsize);
  printf("radar_data.az_resolution %f\n",radar_data.az_resolution);
  printf("radar_data.r_binoffset %f\n",radar_data.r_binoffset);
  printf("radar_data.az_offset %f\n",radar_data.az_offset);
  printf("radar_data.nrows %d\n",radar_data.nrows);
  printf("radar_data.ncols %d\n",radar_data.ncols);
  printf("radar_data.antenna_elev %f\n",radar_data.antenna_elev);
  printf("radar_data.antenna_spin %d\n",radar_data.antenna_spin);
  printf("radar_data.dbz_offset %f\n",radar_data.dbz_offset);
  printf("radar_data.dbz_incr %f\n",radar_data.dbz_incr);
  printf("radar_data.vr_offset %f\n",radar_data.vr_offset);
  printf("radar_data.vr_incr %f\n",radar_data.vr_incr);
  printf("radar_data.w_offset %f\n",radar_data.w_offset);
  printf("radar_data.w_incr %f\n",radar_data.w_incr);
  printf("\n"); }

  if ( radar_data.nrows != 450 ) { printf("Unexpected nrows = %d\n",radar_data.nrows);*retcode=-1; return; }
  if ( radar_data.ncols != 240 && radar_data.ncols != 120 ) { printf("Unexpected ncols = %d\n",radar_data.ncols);*retcode=-1; return; }

  nc=radar_data.ncols; 
  nr=radar_data.nrows;
  nt=nc*nr;

  if ( radar_data.dbz_incr > 0. ) {
  for ( i=0; i<nt; i++) { *(dbzcnts+i)=(float) *(radar_data.dbzdata+i); }
  } else {
  for ( i=0; i<nt; i++) { *(dbzcnts+i)=255. ; }
  }

  if ( radar_data.vr_incr > 0. ) {
  for ( i=0; i<nt; i++) { *(vrcnts+i)=(float) *(radar_data.vrdata+i); } 
  } else {
  for ( i=0; i<nt; i++) { *(vrcnts+i)=255. ; }
  }

  if ( radar_data.w_incr > 0. ) {
  for ( i=0; i<nt; i++) { *(wcnts+i)=(float) *(radar_data.wdata+i); } 
  } else {
  for ( i=0; i<nt; i++) { *(wcnts+i)=255. ; } 
  }

  /* close bitstreams and free descriptor array */

  if (dds != (dd*) NULL) free (dds);

  bufr_close_descsec_r (desch);
  bufr_close_datasect_r ();
  bufr_free_data (&bufr_msg);
  free_descs();

  *retcode=0;  

  return;
}
/*===========================================================================*/

/** AEMET callback procedure for storing the values in AEMET radar_data structure
    and for run-length decoding the radar image
*/

static int aemet_callback3 (varfl val, int ind) {

    aemet_t* b = &radar_data;   /* global data structure */
    bufrval_t* v;               /* array of data values */
    varfl* vv;
    int i = 0, nv, nr, nc, depth=0;
    dd* d;
    static nbitmapcb3=0;

    /* do nothing if data modifictaon descriptor or replication descriptor */

    if (ind == _desc_special) return 1;

    /* sequence descriptor */

    if (des[ind]->id == SEQDESC) {

        /* get descriptor */

        d = &(des[ind]->seq->d);

        /* open array for values */

        v = bufr_open_val_array ();
        if (v == (bufrval_t*) NULL) return 0;

        /* WMO block and station number */

        if  (bufr_check_fxy (d, 3,1,1)) {   

            /* decode sequence to global array */

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);

            /* get our data from the array */

            b->wmoblock = (int) v->vals[i++];
            b->wmostat = (int) v->vals[i];
        }
        /* date info */

        else if (bufr_check_fxy (d, 3,1,11)) { 

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;
            b->year = (int) vv[i++];       /* Date */
            b->month = (int) vv[i++];
            b->day = (int) vv[i];
        }
        /* time info */

        else if (bufr_check_fxy (d, 3,1,13)) {

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;

            b->hour = (int) vv[i++];       /* Time */
            b->min = (int) vv[i++];
            b->sec = (int) vv[i];
         }
         /* position and height info */

         else if (bufr_check_fxy (d, 3,1,22)) {

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;

            b->radar_lat = vv[i++];      
            b->radar_lon = vv[i++];
            b->radar_height = vv[i];     
        }
        /* bitmaps */

        else if (bufr_check_fxy (d, 3,21,193)) {

            /* a safety check */
            depth = check_bitmap_desc(d);

            if ( depth < 0 || depth == 8 ) {
            printf ("cb3 Error: depth=%d for the bitmap number=%d\n",depth,nbitmapcb3);
            return 0;
            }  

            /* read bitmap and run length decode */

            if (!bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                                 bufr_val_to_global, 0)) {
                bufr_close_val_array ();
                return 0;
            }

            switch (nbitmapcb3%3) {
            case 0:
/*  printf ("cb3 Z nbitmap = %d %d\n",nbitmapcb3,nbitmapcb3%3); */
            if (!rldec_to_mem (v->vals, &(b->dbzdata), &nv, &nr, &nc)) { 
                bufr_close_val_array ();
                printf ("cb3 Error during dbzdata runlength-decompression.\n");
                return 0;
            }
            break;
            case 1:
/*  printf ("cb3 Vr nbitmap = %d %d\n",nbitmapcb3,nbitmapcb3%3); */ 
            if (!rldec_to_mem (v->vals, &(b->vrdata), &nv, &nr, &nc)) {    
                bufr_close_val_array ();
                printf ("cb3 Error during vrdata runlength-decompression.\n");
                return 0;
            }
            break;
            case 2:
/* printf ("cb3 W nbitmap = %d %d\n",nbitmapcb3,nbitmapcb3%3); */ 
            if (!rldec_to_mem (v->vals, &(b->wdata), &nv, &nr, &nc)) { 
                bufr_close_val_array ();
                printf ("cb3 Error during wdata runlength-decompression.\n");
                return 0;
            }                 
                               }
            nbitmapcb3++;
        }
        /* not identified sequence descriptor */ 
        else {
            printf("cb3 Unknown sequence descriptor %d %d %d", d->f, d->x, d->y);
        }
        /* close the global value array */

        bufr_close_val_array ();

    }
    /* element descriptor */

    else if (des[ind]->id == ELDESC) {

        d = &(des[ind]->el->d);

        if (bufr_check_fxy (d, 0,2,100))
            /* radar constant dB */
            b->constantdB = val;

        else if (bufr_check_fxy (d, 0,2,106))
            /* 3-dB beamwidth */
            b->beamwidth = val;
        
        else if (bufr_check_fxy (d, 0,2,102))
            /* antenna height above ground */
            b->antennah = val;

        else if (bufr_check_fxy (d, 0,2,121))
            /* mean frequency */
            b->mean_feq = val;

        else if (bufr_check_fxy (d, 0,2,125))
            /* pulse repetion frequency */
            b->prf = val;

        else if (bufr_check_fxy (d, 0,2,138))
            /* pulse width */
            b->psw = val;

        else if (bufr_check_fxy (d, 0,2,137))
            /* dBZo */
            b->dBZo = val;

        else if (bufr_check_fxy (d, 0,25,3))
            /* number of integrated pulses */
            b->n_pulses = (int) val;

        else if (bufr_check_fxy (d, 0,25,31))
            b->twowatte = val;

        else if (bufr_check_fxy (d, 0,21,201))
            /* range bin size */
            b->r_binsize = val;

        else if (bufr_check_fxy (d, 0,21,202))
            /*  azimutal resolution */
            b->az_resolution = val;

        else if (bufr_check_fxy (d, 0,21,203))
            /* range bin offset */
            b->r_binoffset = val;

        else if (bufr_check_fxy (d, 0,21,204))
            /* azimutal offset */
            b->az_offset = val;

        else if (bufr_check_fxy (d, 0,30,194))
            /* Number of bins along the radial */
            b->ncols = (int) val;

        else if (bufr_check_fxy (d, 0,30,195))
            /* Number of azimuths */
            b->nrows = (int) val;

        else if (bufr_check_fxy (d, 0,2,135))
            /* antenna elevation */
            b->antenna_elev = val;

        else if (bufr_check_fxy (d, 0,2,193))
            b->antenna_spin = (int) val;

        else if (bufr_check_fxy (d, 0,21,198))
            /* dBZ Value offset */
            b->dbz_offset = val;

        else if (bufr_check_fxy (d, 0,21,199))
            /* dBZ Value increment */
            b->dbz_incr = val;

        else if (bufr_check_fxy (d, 0,21,205)) 
            /* V Value offset */
            b->vr_offset = val;

        else if (bufr_check_fxy (d, 0,21,206)) 
            /* V Value increment */
            b->vr_incr = val;

        else if (bufr_check_fxy (d, 0,21,207)) 
            /* V Value offset */
            b->w_offset = val;

        else if (bufr_check_fxy (d, 0,21,208)) 
            /* V Value increment */
            b->w_incr = val;

        else {
            printf("cb3 Unknown element descriptor %d %d %d ,nbitmap %d\n", d->f, d->x, d->y, nbitmapcb3);
            return 0;
        }
    }
    return 1;

}       

static int aemet_callback2 (varfl val, int ind) {

    aemet_t* b = &radar_data;   /* global data structure */
    bufrval_t* v;               /* array of data values */
    varfl* vv;
    int i = 0, nv, nr, nc, depth=0;
    dd* d;
    static nbitmapcb2=0;

    /* do nothing if data modifictaon descriptor or replication descriptor */

    if (ind == _desc_special) return 1;

    /* sequence descriptor */

    if (des[ind]->id == SEQDESC) {

        /* get descriptor */

        d = &(des[ind]->seq->d);

        /* open array for values */

        v = bufr_open_val_array ();
        if (v == (bufrval_t*) NULL) return 0;

        /* WMO block and station number */

        if  (bufr_check_fxy (d, 3,1,1)) {   

            /* decode sequence to global array */

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);

            /* get our data from the array */

            b->wmoblock = (int) v->vals[i++];
            b->wmostat = (int) v->vals[i];
        }
        /* date info */

        else if (bufr_check_fxy (d, 3,1,11)) { 

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;
            b->year = (int) vv[i++];       /* Date */
            b->month = (int) vv[i++];
            b->day = (int) vv[i];
        }
        /* time info */

        else if (bufr_check_fxy (d, 3,1,13)) {

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;

            b->hour = (int) vv[i++];       /* Time */
            b->min = (int) vv[i++];
            b->sec = (int) vv[i];
         }
         /* position and height info */

         else if (bufr_check_fxy (d, 3,1,22)) {

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;

            b->radar_lat = vv[i++];      
            b->radar_lon = vv[i++];
            b->radar_height = vv[i];     
        }
        /* bitmaps */

        else if (bufr_check_fxy (d, 3,21,193)) {

            /* a safety check */
            depth = check_bitmap_desc(d);

            if ( depth < 0 || depth == 8 ) {
            printf ("cb2 Error: depth=%d for the bitmap number=%d\n",depth,nbitmapcb2);
            return 0;
            }  

            /* read bitmap and run length decode */

            if (!bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                                 bufr_val_to_global, 0)) {
                bufr_close_val_array ();
                return 0;
            }

            switch (nbitmapcb2%2) {
            case 0:
            printf ("cb2 Z nbitmap = %d %d\n",nbitmapcb2,nbitmapcb2%2);
            if (!rldec_to_mem (v->vals, &(b->dbzdata), &nv, &nr, &nc)) { 
                bufr_close_val_array ();
                printf ("cb2 Error during dbzdata runlength-decompression.\n");
                return 0;
            }
            break;
            case 1:
            printf ("cb2 Vr nbitmap = %d %d\n",nbitmapcb2,nbitmapcb2%2);
            if (!rldec_to_mem (v->vals, &(b->vrdata), &nv, &nr, &nc)) {    
                bufr_close_val_array ();
                printf ("cb2 Error during vrdata runlength-decompression.\n");
                return 0;
            }
                               }
            nbitmapcb2++;
        }
        /* not identified sequence descriptor */ 
        else {
            printf("cb2 Unknown sequence descriptor %d %d %d", d->f, d->x, d->y);
        }
        /* close the global value array */

        bufr_close_val_array ();

    }
    /* element descriptor */

    else if (des[ind]->id == ELDESC) {

        d = &(des[ind]->el->d);

        if (bufr_check_fxy (d, 0,2,100))
            /* radar constant dB */
            b->constantdB = val;

        else if (bufr_check_fxy (d, 0,2,106))
            /* 3-dB beamwidth */
            b->beamwidth = val;
        
        else if (bufr_check_fxy (d, 0,2,102))
            /* antenna height above ground */
            b->antennah = val;

        else if (bufr_check_fxy (d, 0,2,121))
            /* mean frequency */
            b->mean_feq = val;

        else if (bufr_check_fxy (d, 0,2,125))
            /* pulse repetion frequency */
            b->prf = val;

        else if (bufr_check_fxy (d, 0,2,138))
            /* pulse width */
            b->psw = val;

        else if (bufr_check_fxy (d, 0,2,137))
            /* dBZo */
            b->dBZo = val;

        else if (bufr_check_fxy (d, 0,25,3))
            /* number of integrated pulses */
            b->n_pulses = (int) val;

        else if (bufr_check_fxy (d, 0,25,31))
            b->twowatte = val;

        else if (bufr_check_fxy (d, 0,21,201))
            /* range bin size */
            b->r_binsize = val;

        else if (bufr_check_fxy (d, 0,21,202))
            /*  azimutal resolution */
            b->az_resolution = val;

        else if (bufr_check_fxy (d, 0,21,203))
            /* range bin offset */
            b->r_binoffset = val;

        else if (bufr_check_fxy (d, 0,21,204))
            /* azimutal offset */
            b->az_offset = val;

        else if (bufr_check_fxy (d, 0,30,194))
            /* Number of bins along the radial */
            b->ncols = (int) val;

        else if (bufr_check_fxy (d, 0,30,195))
            /* Number of azimuths */
            b->nrows = (int) val;

        else if (bufr_check_fxy (d, 0,2,135))
            /* antenna elevation */
            b->antenna_elev = val;

        else if (bufr_check_fxy (d, 0,2,193))
            b->antenna_spin = (int) val;

        else if (bufr_check_fxy (d, 0,21,198))
            /* dBZ Value offset */
            b->dbz_offset = val;

        else if (bufr_check_fxy (d, 0,21,199))
            /* dBZ Value increment */
            b->dbz_incr = val;

        else if (bufr_check_fxy (d, 0,21,205)) 
            /* V Value offset */
            b->vr_offset = val;

        else if (bufr_check_fxy (d, 0,21,206)) 
            /* V Value increment */
            b->vr_incr = val;

        else {
            printf("cb2 Unknown element descriptor %d %d %d ,nbitmap %d\n", d->f, d->x, d->y, nbitmapcb2);
            return 0;
        }
    }
    return 1;

}       

static int aemet_callback1 (varfl val, int ind) {

    aemet_t* b = &radar_data;   /* global data structure */
    bufrval_t* v;               /* array of data values */
    varfl* vv;
    int i = 0, nv, nr, nc, depth=0;
    dd* d;

    /* do nothing if data modifictaon descriptor or replication descriptor */

    if (ind == _desc_special) return 1;

    /* sequence descriptor */

    if (des[ind]->id == SEQDESC) {

        /* get descriptor */

        d = &(des[ind]->seq->d);

        /* open array for values */

        v = bufr_open_val_array ();
        if (v == (bufrval_t*) NULL) return 0;

        /* WMO block and station number */

        if  (bufr_check_fxy (d, 3,1,1)) {   

            /* decode sequence to global array */

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);

            /* get our data from the array */

            b->wmoblock = (int) v->vals[i++];
            b->wmostat = (int) v->vals[i];
        }
        /* date info */

        else if (bufr_check_fxy (d, 3,1,11)) { 

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;
            b->year = (int) vv[i++];       /* Date */
            b->month = (int) vv[i++];
            b->day = (int) vv[i];
        }
        /* time info */

        else if (bufr_check_fxy (d, 3,1,13)) {

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;

            b->hour = (int) vv[i++];       /* Time */
            b->min = (int) vv[i++];
            b->sec = (int) vv[i];
         }
         /* position and height info */

         else if (bufr_check_fxy (d, 3,1,22)) {

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;

            b->radar_lat = vv[i++];      
            b->radar_lon = vv[i++];
            b->radar_height = vv[i];     
        }
        /* bitmaps */

        else if (bufr_check_fxy (d, 3,21,193)) {

            /* a safety check */
            depth = check_bitmap_desc(d);

            if ( depth < 0 || depth == 8 ) {
            printf ("Error: depth=%d for the bitmap number=%d\n",depth);
            return 0;
            }  

            /* read bitmap and run length decode */

            if (!bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                                 bufr_val_to_global, 0)) {
                bufr_close_val_array ();
                return 0;
            }

            if (!rldec_to_mem (v->vals, &(b->dbzdata), &nv, &nr, &nc)) { 
                bufr_close_val_array ();
                printf ("Error during dbzdata runlength-decompression.\n");
                return 0;
            }

        }
        /* not identified sequence descriptor */ 
        else {
            printf("Unknown sequence descriptor %d %d %d", d->f, d->x, d->y);
        }
        /* close the global value array */

        bufr_close_val_array ();

    }
    /* element descriptor */

    else if (des[ind]->id == ELDESC) {

        d = &(des[ind]->el->d);

        if (bufr_check_fxy (d, 0,2,100))
            /* radar constant dB */
            b->constantdB = val;

        else if (bufr_check_fxy (d, 0,2,106))
            /* 3-dB beamwidth */
            b->beamwidth = val;
        
        else if (bufr_check_fxy (d, 0,2,102))
            /* antenna height above ground */
            b->antennah = val;

        else if (bufr_check_fxy (d, 0,2,121))
            /* mean frequency */
            b->mean_feq = val;

        else if (bufr_check_fxy (d, 0,2,125))
            /* pulse repetion frequency */
            b->prf = val;

        else if (bufr_check_fxy (d, 0,2,138))
            /* pulse width */
            b->psw = val;

        else if (bufr_check_fxy (d, 0,2,137))
            /* dBZo */
            b->dBZo = val;

        else if (bufr_check_fxy (d, 0,25,3))
            /* number of integrated pulses */
            b->n_pulses = (int) val;

        else if (bufr_check_fxy (d, 0,25,31))
            b->twowatte = val;

        else if (bufr_check_fxy (d, 0,21,201))
            /* range bin size */
            b->r_binsize = val;

        else if (bufr_check_fxy (d, 0,21,202))
            /*  azimutal resolution */
            b->az_resolution = val;

        else if (bufr_check_fxy (d, 0,21,203))
            /* range bin offset */
            b->r_binoffset = val;

        else if (bufr_check_fxy (d, 0,21,204))
            /* azimutal offset */
            b->az_offset = val;

        else if (bufr_check_fxy (d, 0,30,194))
            /* Number of bins along the radial */
            b->ncols = (int) val;

        else if (bufr_check_fxy (d, 0,30,195))
            /* Number of azimuths */
            b->nrows = (int) val;

        else if (bufr_check_fxy (d, 0,2,135))
            /* antenna elevation */
            b->antenna_elev = val;

        else if (bufr_check_fxy (d, 0,2,193))
            b->antenna_spin = (int) val;

        else if (bufr_check_fxy (d, 0,21,198))
            /* dBZ Value offset */
            b->dbz_offset = val;

        else if (bufr_check_fxy (d, 0,21,199))
            /* dBZ Value increment */
            b->dbz_incr = val;

        else {
            printf("Unknown element descriptor %d %d %d\n", d->f, d->x, d->y);
            return 0;
        }
    }
    return 1;

}       
/* end of file */
