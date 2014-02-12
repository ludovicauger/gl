/* AEMET template structure as of 28/04/2011 */

typedef struct _aemet_s {
    int wmoblock;           
    int wmostat;            
    int year;
    int month;
    int day;
    int hour;
    int min;
    varfl radar_lat;         
    varfl radar_lon;     
    varfl radar_height;
    int equipment_type; /* element desc 002003 */
    varfl mean_feq;     
    varfl prf;          /* pulse repetition frequency */
    int   n_pulses;
    varfl r_binsize;
    varfl az_resolution;
    varfl r_binoffset;
    varfl az_offset;
    int   nrows;
    int   ncols; 
    varfl antenna_elev;
    varfl dbz_offset;
    varfl dbz_incr;
    unsigned short* dbzdata; /* dbz image data */
    varfl vr_offset;
    varfl vr_incr;
    unsigned short* vrdata;  /* radial wind image data */
    varfl w_offset;
    varfl w_incr;
    unsigned short* wdata;   /* width image data */ 
} aemet_t;
