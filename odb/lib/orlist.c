
/* orlist.c */

#include "odb.h"
#include "odbcrc.h"
#include "pcma_extern.h"

PUBLIC boolean
odb_inlist_(const double target, const int n, ...)
{
  boolean found = 0;
  int j;
  double d;
  va_list ap;
  va_start(ap, n);
  for (j=0; j<n; j++) {
    d = va_arg(ap, double);
    if (Func_uintequal(d, target)) {
      found = 1;
      break;
    }
  }
  va_end(ap);
  return found;
}

PUBLIC boolean
odb_notinlist_(const double target, const int n, ...)
{
  boolean notfound = 1;
  int j;
  double d;
  va_list ap;
  va_start(ap, n);
  for (j=0; j<n; j++) {
    d = va_arg(ap, double);
    if (Func_uintequal(d, target)) {
      notfound = 0;
      break;
    }
  }
  va_end(ap);
  return notfound;
}

PUBLIC double
ODB_maxval(const int n, ...)
{
  double dmax = 0;
  va_list ap;
  va_start(ap, n);
  if (n > 0) { 
    int j;
    dmax = va_arg(ap, double);
    for (j=1; j<n; j++) {
      double d = va_arg(ap, double);
      if (dmax < d) dmax = d;
    }
  }
  va_end(ap);
  return dmax;
}

PUBLIC double
ODB_minval(const int n, ...)
{
  double dmin = 0;
  va_list ap;
  va_start(ap, n);
  if (n > 0) { 
    int j;
    dmin = va_arg(ap, double);
    for (j=1; j<n; j++) {
      double d = va_arg(ap, double);
      if (dmin > d) dmin = d;
    }
  }
  va_end(ap);
  return dmin;
}


PRIVATE int latlon_rad = -2; /* Not initialized */
PRIVATE double pi = 0;       /* Not initialized */

PUBLIC void
codb_init_latlon_rad_()
{ /* Not thread safe, but done only once */
  if (latlon_rad == -2) {
    /* The same as is ../compiler/odb98.c */
    char *p = getenv("ODB_LATLON_RAD");
    if (p) {
      latlon_rad = atoi(p);
      if (latlon_rad != -1 &&
	  latlon_rad !=  0 && 
	  latlon_rad !=  1) latlon_rad = -1; /* i.e. as if undefined */
    }
    else
      latlon_rad = -1; /* i.e. as if undefined */
    /* define pi ~ 3.14 i.e. 180 degrees */
    pi = 4 * atan(1);
  }
}

PUBLIC double
ODB_lldegrees(double d)
{
  /* Convert argument 'd' to degrees, unless 
     the environment variable $ODB_LATLON_RAD was set 0
     indicating that no conversion is needed, since 'd' 
     was already supplied in degrees */
  if (latlon_rad != 0) d = R2D(d);
  if (d > 180) d -= 360;
  return d;
}

PUBLIC double
ODB_llradians(double d)
{
  /* Convert argument 'd' to radians, unless 
     the environment variable $ODB_LATLON_RAD was set 1
     indicating that no conversion is needed, since 'd'
     was already supplied in radians */
  if (latlon_rad != 1) d = D2R(d);
  if (d > pi) d -= 2*pi;
  return d;
}

PUBLIC double
ODB_timestamp(double indate, double intime)
{ /* Merge "YYYYMMDD" and "HHMMSS" into "YYYYMMDDHHMMSS" */
  double outstamp = RMDI; /* Initialized to missing data indicator ; indicates error */
  if (indate >= 0 && indate <= INT_MAX &&
      intime >= 0 && intime <= 240000) {
    long long int lldate = (long long int)indate;
    long long int lltime = (long long int)intime;
    long long int tstamp = lldate * 1000000ll + lltime;
    outstamp = tstamp;
    outstamp = trunc(outstamp);
  }
  return outstamp;
}

PRIVATE
int boxid(double x, double deltax, double xmin, double xmax,
	  int wrap_around_ok)
{
  int id = NMDI;
  if (deltax < 0) deltax = -deltax;
  if (deltax != 0 && xmin < xmax) {
    double xspan = xmax - xmin;
    int n = (int)(xspan/deltax);
    id = (int)((x - xmin)/deltax);
    if (id < 0 || id >= n) {
      if (wrap_around_ok) {
	if (id < 0) id = n-1;
	else if (id >= n) id = 0;
      }
      else {
	if (id < 0) id = 0;
	else if (id >= n) id = n-1;
      }
    }
  }
  return id;
}

PRIVATE
double box(double x, double deltax, double xmin, double xmax,
	   int wrap_around_ok)
{
  double value = RMDI;
  if (deltax < 0) deltax = -deltax;
  if (deltax != 0 && xmin < xmax) {
    int id = boxid(x,deltax,xmin,xmax,wrap_around_ok);
    value = xmin + id * deltax + 0.5 * deltax;
  }
  return value;
}

PUBLIC
double ODB_boxid_lat(double lat, double deltalat)
{
  const double latmax = 90;
  return boxid(lat,deltalat,-latmax,+latmax,0);
}

PUBLIC
double ODB_boxlat(double lat, double deltalat)
{
  const double latmax = 90;
  return box(lat,deltalat,-latmax,+latmax,0);
}

PUBLIC
double ODB_boxid_lon(double lon, double deltalon)
{
  const double lonmax = 180;
  return boxid(lon,deltalon,-lonmax,+lonmax,1);
}

PUBLIC
double ODB_boxlon(double lon, double deltalon)
{
  const double lonmax = 180;
  return box(lon,deltalon,-lonmax,+lonmax,1);
}

PUBLIC 
double ODB_boxid_latlon(double lat, double lon, double deltalat, double deltalon)
{
  const double latmax = 90;
  int nlat = ODB_boxid_lat(latmax,deltalat);
  int idlat = ODB_boxid_lat(lat,deltalat);
  int idlon = ODB_boxid_lon(lon,deltalon);
  int id = idlon * nlat + idlat;
  return id;
}

PUBLIC
double ODB_binlo(double x, double deltax)
{
  double rc = RMDI;
  if (deltax != 0) {
    if (deltax < 0) deltax = -deltax;
    if (x >= 0) {
      rc = ((int)(x/deltax)) * deltax;
    }
    else {
      rc = ((int)(x/deltax)) * deltax - deltax;
    }
  }
  return rc;
}

PUBLIC
double ODB_binhi(double x, double deltax)
{
  double rc = RMDI;
  if (deltax != 0) {
    if (deltax < 0) deltax = -deltax;
    if (x >= 0) {
      rc = ((int)(x/deltax)) * deltax + deltax;
    }
    else {
      rc = ((int)(x/deltax)) * deltax;
    }
  }
  return rc;
}

typedef struct _thin_info_t {
  int cnt;
  int last_taken;
  double key;
  double first_value;
  double second_value;
  unsigned int datakey;
  struct _thin_info_t *next;
} ThinInfo_t;


static ThinInfo_t **thinfo = NULL;
static int inumt = 0;

PUBLIC void
codb_thin_init_()
{
  if (!thinfo) {
    inumt = get_max_threads_();
    CALLOC(thinfo, inumt);
  }
}

PUBLIC void
codb_thin_reset_(const int *It)
{
  if (!thinfo) codb_thin_init_(); /* Not thread-safe, but normally not called */
  if (It) {
    int it = *It;
    if (it >= 1 && it <= inumt) {
      ThinInfo_t *p = thinfo[--it];
      while (p) {
	p->cnt = 0;
	p = p->next;
      }
    }
  }
}

PRIVATE ThinInfo_t *
find_thinfo(const double key, int it)
{
  ThinInfo_t *p, *plast;
  if (!thinfo) codb_thin_init_(); /* Not thread-safe, but normally not called */
  p = plast = thinfo[--it];
  while (p) {
    plast = p;
    if (p->cnt > 0 && p->key == key) break;
    if (p->cnt == 0) break;
    p = p->next;
  }
  if (!p) {
    CALLOC(p, 1);
    if (!thinfo[it]) thinfo[it] = p;
    if (plast) plast->next = p; /* chain */
  }
  return p;
}

PUBLIC boolean
ODB_thin(const double key, const int n, const int every_nth, ...)
{
  boolean take_this = (n >= 0 && every_nth >= 1) ? 1 : 0;
  if (n >= 0 && every_nth > 1) {
    int it = get_thread_id_();
    ThinInfo_t *th = find_thinfo(key, it);
    unsigned int datakey = n;
    double first_value = 0;
    double second_value = 0;

    if (n > 0) {
      int j, keylen = 0;
      va_list ap;
      va_start(ap, every_nth);
      if (n == 1) {
	first_value = va_arg(ap, double);
      }
      else if (n == 2) {
	first_value = va_arg(ap, double);
	second_value = va_arg(ap, double);
      }
      else { /* n > 2 */
	for (j=0; j<n; j++) {
	  double d = va_arg(ap, double);
	  if (j==0) first_value = d;
	  else if (j==1) second_value = d;
	  datakey = ODB_cksum32((const char *)&d, sizeof(d), datakey);
	  keylen += sizeof(d);
	}
	datakey = ODB_pp_cksum32(keylen, datakey);
      }
      va_end(ap);
    }

    if (th->cnt == 0) { /* Start "recording" */
      (th->cnt)++;
      th->last_taken = 1;
      th->key = key;
      th->first_value = first_value;
      th->second_value = second_value;
      th->datakey = datakey;
      take_this = 1;
    }
    else if (th->last_taken && 
	     datakey == th->datakey && 
	     first_value == th->first_value &&
	     second_value == th->second_value) {
      /* Take only values that are consecutively the same ; do not increment counter */
      take_this = 1;
    }
    else {
      (th->cnt)++;
      if ((th->cnt)%every_nth == 1) {
	th->last_taken = 1;
	th->first_value = first_value;
	th->second_value = second_value;
	th->datakey = datakey;
	take_this = 1;
      }
      else {
	th->last_taken = 0; /* Breaks "consecutiveness" */
	take_this = 0;
      }
    }
  }
  return take_this;
}
