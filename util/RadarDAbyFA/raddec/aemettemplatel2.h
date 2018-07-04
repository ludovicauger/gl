/* AEMET template structure as of 03/02/2012 */

typedef struct _aemet_s {
    int wmoblock;           
    int wmostat;            
    int year;
    int month;
    int day;
    int hour;
    int min;
    int sec;
    varfl radar_lat;    /* degrees */     
    varfl radar_lon;    /* degrees */ 
    varfl radar_height; /* radar height above m.s.l (m) */
    varfl constantdB;   /* Radar Constant in dB (mm6/m3 Km2 mW)*/
    varfl beamwidth;    /* 3dB - beamwidth */
    varfl antennah;     /* antenna height above tower base (m) */ 
    varfl mean_feq;     /* mean freq in Hertz */ 
    varfl prf;          /* pulse repetition frequency */
    varfl psw;          /* pulse width in seconds */
    varfl dBZo;         /* minimum detectable signal at 1 Km (dBZ) */
    int   n_pulses;     /* number of integrated pulses */ 
    varfl twowatte;       /* 2 way attenuation dBZ/Km */
    varfl r_binsize;    /* range bin size (m) */
    varfl az_resolution; /* azimuth resolution, degrees */
    varfl r_binoffset;   /* range offset (m) */
    varfl az_offset;     /* clockwise azimuth pointing North */
    int   nrows; 
    int   ncols; 
    varfl antenna_elev;  /* antenna elevation (degrees) */
    int   antenna_spin;  /* spinning sense 1=clockwise, 2=counter clockwise */
    varfl dbz_offset;    /* Ref offset, dBZ */ 
    varfl dbz_incr;      /* Ref slope, dBZ/count */
    unsigned short* dbzdata; /* 1-byte dbz image data */
    varfl vr_offset;     /* dow offset (m/s) + away, - towards (NAPT) */ 
    varfl vr_incr;       /* dow slope  (m/s)/count */
    unsigned short* vrdata;  /* 1-byte radial wind image data */
    varfl w_offset;          /* turbulence offset (m/s) */ 
    varfl w_incr;            /* turbulence slope (m/s)/count */
    unsigned short* wdata;   /* 1-byte width image data */ 
} aemet_t;
