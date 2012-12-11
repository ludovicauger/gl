#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "../../operabufr/bufrlib.h"
#include "alloc.h"
#include "aemettemplate.h"

static int aemet_callback (varfl val, int ind);

static aemet_t radar_data;

void aemetopera_ (const char *filename,   /* BUFR file to decode */
                  float metarr[],         /* metadata */ 
                  float dbzcnts[], float vrcnts[], float wcnts[], /* dbz,vr and w counts */ 
                  int *retcode)

{
  bufr_t bufr_msg ;
  int filename_len;
  DECL_FTN_CHAR(filename);
  sect_1_t s1;
  char *tabdir;
  char *verbose;
  int ok, desch, ndescs, subsets, i, j, ff, xx, yy, nr, nc, nt;
  dd *dds = NULL, descr;

  filename_len=strlen(filename);
  ALLOC_FTN_CHAR(filename);
 
  memset (&bufr_msg, 0, sizeof (bufr_t));

  if ( ! bufr_read_file (&bufr_msg, p_filename) ) { *retcode=-1; return; }

  if ( ! bufr_decode_sections01 (&s1, &bufr_msg) ) { *retcode=-1; return; }

  if ( (verbose=getenv("OPERA_BUFR_DEC_VERBOSE")) == NULL ) { 
  printf("mycP: set OPERA_BUFR_DEC_VERBOSE=1 for extended printout\n");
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
  printf("mycP: OPERA_BUFR_TABDIR not set\n");
  tabdir = (char *) "./";
  }

  printf("OPERA BUFR tables directory is %s\n",tabdir);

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
 
  if ( strcmp(verbose,"1") == 0 ) {
  printf("\n");
  printf("Number of Subsets %d\n",subsets);
  printf("\n"); }

  /* Test on descriptors and eventually print them out */
  
  for ( i=0; i<ndescs; i++) {

  if ( strcmp(verbose,"1") == 0 )
  printf("\n Descriptor %2.2d F(type) %1.1d X(class) %2.2d Y(entry in class) %3.3d\n",i,(dds+i)->f,(dds+i)->x,(dds+i)->y);

  memcpy (&descr, dds + i, sizeof (dd));

  if (descr.f == 0) { 
     if ((j = get_index (ELDESC, &descr)) < 0) { 
     printf ("Unknown data descriptor found: F=%d, X=%d, Y=%d !\n",descr.f, descr.x, descr.y);*retcode=-1;return;}

     ff = (dds+i)->f;
     xx = (dds+i)->x;
     yy = (dds+i)->y;

     if ( strcmp(verbose,"1") == 0 ) show_desc(ff,xx,yy);     

  } else if (descr.f == 3) { 
     if ((j = get_index (SEQDESC, &descr)) < 0) { 
     printf ("Unknown data descriptor found: F=%d, X=%d, Y=%d !\n",descr.f, descr.x, descr.y);*retcode=-1;return;}

     ff = (dds+i)->f;
     xx = (dds+i)->x;
     yy = (dds+i)->y;

     if ( strcmp(verbose,"1") == 0 ) show_desc(ff,xx,yy); 
  
  } else if (descr.f == 1 && strcmp(verbose,"1") == 0  ) { 
     printf("Replication descriptor\n");

  } else if (descr.f == 2 && strcmp(verbose,"1") == 0  ) {
     printf("Data modification descriptor\n"); 
  }  

  /* End of loop on descriptors */
  } 

  /* we expect only one subset */

  if ( subsets > 1 ) { printf("Unexpected number of subsets %d\n",subsets); *retcode=-1; return; } 
 
  /* output data to the global data structure radar_data */
    
    while (ok && subsets--)
        ok = bufr_parse_out (dds, 0, ndescs - 1, aemet_callback, 1);

  /* transfer to FORTRAN arrays and check on expected values */

  metarr[0]= (float) radar_data.wmoblock;
  metarr[1]= (float) radar_data.wmostat;
  metarr[2]= (float) radar_data.year;
  metarr[3]= (float) radar_data.month;
  metarr[4]= (float) radar_data.day;
  metarr[5]= (float) radar_data.hour;
  metarr[6]= (float) radar_data.min;
  metarr[7]= (float) radar_data.radar_lat;
  metarr[8]= (float) radar_data.radar_lon; 
  metarr[9]= (float) radar_data.radar_height;
  metarr[10]=(float) radar_data.equipment_type;
  metarr[11]=(float) radar_data.mean_feq;
  metarr[12]=(float) radar_data.prf;
  metarr[13]=(float) radar_data.n_pulses;
  metarr[14]=(float) radar_data.r_binsize;
  metarr[15]=(float) radar_data.az_resolution;
  metarr[16]=(float) radar_data.r_binoffset;
  metarr[17]=(float) radar_data.az_offset;
  metarr[18]=(float) radar_data.nrows;
  metarr[19]=(float) radar_data.ncols;
  metarr[20]=(float) radar_data.antenna_elev;
  metarr[21]=(float) radar_data.dbz_offset;
  metarr[22]=(float) radar_data.dbz_incr;
  metarr[23]=(float) radar_data.vr_offset;
  metarr[24]=(float) radar_data.vr_incr;
  metarr[25]=(float) radar_data.w_offset;
  metarr[26]=(float) radar_data.w_incr;

  if ( radar_data.nrows != 450 ) { printf("Unexpected nrows = %d\n",radar_data.nrows);*retcode=-1; return; }
  if ( radar_data.ncols != 240 ) { printf("Unexpected ncols = %d\n",radar_data.ncols);*retcode=-1; return; }

  /* only short-range doppler */

  if ( radar_data.prf   != 1200) { printf("Unexpected PRF =%f\n",radar_data.prf);*retcode=-1; return; }
  if ( radar_data.n_pulses != 64){ printf("Unexpected Npulses = %d\n",radar_data.n_pulses);*retcode=-1; return; }
  if ( radar_data.r_binsize != 500){printf("Unexpected r_binsize = %f\n",radar_data.r_binsize);*retcode=-1; return; }
   
  nc=radar_data.ncols; 
  nr=radar_data.nrows;
  nt=nc*nr;

  for ( i=0; i<nt; i++) { *(dbzcnts+i)=(float) *(radar_data.dbzdata+i); }
  for ( i=0; i<nt; i++) { *(vrcnts+i)=(float) *(radar_data.vrdata+i); }
  for ( i=0; i<nt; i++) { *(wcnts+i)=(float) *(radar_data.wdata+i); }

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

static int aemet_callback (varfl val, int ind) {

    aemet_t* b = &radar_data;   /* global data structure */
    bufrval_t* v;               /* array of data values */
    varfl* vv;
    int i = 0, nv, nr, nc, depth=0;
    dd* d;
    static nbitmap=0;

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

        else if (bufr_check_fxy (d, 3,1,12)) {

            bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                            bufr_val_to_global, 0);
            vv = v->vals;
            i = 0;

            b->hour = (int) vv[i++];       /* Time */
            b->min = (int) vv[i];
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
            printf ("Error: depth=%d for the bitmap number=%d\n",depth,nbitmap);
            return 0;
            }  

            /* read bitmap and run length decode */

            if (!bufr_parse_out (des[ind]->seq->del, 0, des[ind]->seq->nel - 1,
                                 bufr_val_to_global, 0)) {
                bufr_close_val_array ();
                return 0;
            }

            switch (nbitmap++) {

            case 0:
            if (!rldec_to_mem (v->vals, &(b->dbzdata), &nv, &nr, &nc)) { 
                bufr_close_val_array ();
                printf ("Error during dbzdata runlength-decompression.\n");
                return 0;
            }
            case 1:
            if (!rldec_to_mem (v->vals, &(b->vrdata), &nv, &nr, &nc)) {    
                bufr_close_val_array ();
                printf ("Error during vrdata runlength-decompression.\n");
                return 0;
            }
            case 2:
            if (!rldec_to_mem (v->vals, &(b->wdata), &nv, &nr, &nc)) { 
                bufr_close_val_array ();
                printf ("Error during wdata runlength-decompression.\n");
                return 0;
            }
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

        if (bufr_check_fxy (d, 0,2,3))
            /* type of measuring equipment used */
            b->equipment_type = (int) val;

        else if (bufr_check_fxy (d, 0,2,121))
            /* mean frequency */
            b->mean_feq = val;

        else if (bufr_check_fxy (d, 0,2,125))
            /* pulse repetion frequency */
            b->prf = val;

        else if (bufr_check_fxy (d, 0,25,3))
            /* number of integrated pulses */
            b->n_pulses = (int) val;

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

        else if (bufr_check_fxy (d, 0,30,21))
            /* number of pixels per row */
            b->ncols = (int) val;

        else if (bufr_check_fxy (d, 0,30,22))
            /* number of pixels per column */
            b->nrows = (int) val;

        else if (bufr_check_fxy (d, 0,2,135))
            /* antenna elevation */
            b->antenna_elev = val;

        else if (bufr_check_fxy (d, 0,21,198))
            /* dBZ Value offset */
            b->dbz_offset = val;

        else if (bufr_check_fxy (d, 0,21,199))
            /* dBZ Value increment */
            b->dbz_incr = val;

/* workaround for wrongly encoded data as of april 2011 */

        else if (bufr_check_fxy (d, 0,21,205) && nbitmap == 1 )
            /* V Value offset */
            b->vr_offset = val;

        else if (bufr_check_fxy (d, 0,21,206) && nbitmap == 1 )
            /* V Value increment */
            b->vr_incr = val;

        else if (bufr_check_fxy (d, 0,21,205) && nbitmap == 2 )
            /* V Value offset */
            b->w_offset = val;

        else if (bufr_check_fxy (d, 0,21,206) && nbitmap == 2 )
            /* V Value increment */
            b->w_incr = val;

        else {
            printf("Unknown element descriptor %d %d %d", d->f, d->x, d->y);
            return 0;
        }
    }
    return 1;
}

/* end of file */
