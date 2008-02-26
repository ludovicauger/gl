#include "odb.h"
#include "info.h"
#include "result.h"
#include "evaluate.h"
#include "cdrhook.h"

/* GIS = Geographic Information System */

PRIVATE Boolean InSidePolygon(float lat, float lon, int n,
			      const float edgelat[], const float edgelon[])
{
  Boolean found = false;
  DRHOOK_START(InSidePolygon);
  {
    int cnt = 0;
    int j, ne = n-1;
    for (j=0; j<ne; j++) {
      const float *p1lat = &edgelat[j];
      const float *p2lat = p1lat + 1; /* &edgelat[j+1]; */
      /* Trivially outside the lat-boundaries ? */
      if (*p1lat <  lat && *p2lat <  lat) continue;
      if (*p1lat >= lat && *p2lat >= lat) continue;
      { 
	/* Find a possible intersection point S = (sx,sy) */
	/*
	  sy - p1lat = [(p2lat-p1lat)/(p2lon-p1lon)] * (sx-p1lon)
	  sy = lat
	  sx = p1lon + [(lat-p1lat) * (p2lon-p1lon)]/(p2lat-p1lat)
	*/
	const float eps = 1e-6;
	const float *p1lon = &edgelon[j];
	const float *p2lon = p1lon + 1; /* &edgelon[j+1]; */
	float latdiff = (*p2lat - *p1lat);
	int sign = (latdiff >= 0) ? 1 : -1;
	float div = (ABS(latdiff) < eps) ? sign*eps : latdiff;
	float sx = *p1lon + ((lat - *p1lat) * (*p2lon - *p1lon))/div;
	if (sx >= lon) ++cnt;
      }
    } /* for (j=0; j<ne; j++) */
    found = (cnt%2 == 1) ? true : false;
  }
  DRHOOK_END(n);
  return found;
}

typedef struct {
  float minlat;
  float maxlat;
  float minlon;
  float maxlon;
} Box_t;

typedef struct _Edge_Cache_t {
  int poolno; /* Pool number the region belongs to */
  int id; /* Region id */
  int partno; /* Part number */
  Box_t box; /* Bounding box */
  int n; /* Number of vertices (closed region => last and first (lat,lon) are the same) */
  float *lat;
  float *lon;
} Edge_Cache_t;

typedef struct _Region_Cache_t {
  char *name; /* Country or region name */
  Box_t box; /* Bounding box */
  int nparts; /* Consists of this many subregions */
  Edge_Cache_t *part;  /* Part/edge information */
  struct _Region_Cache_t *next; /* Next (main) region in chain */
} Region_Cache_t;

static Region_Cache_t *region_start = NULL;
static Region_Cache_t *region_last = NULL;

static char *odb_gisroot = NULL;
static char *odb_gisworld = NULL;
static char *odb_gisplace = NULL;

/* Reference location (by default ECMWF, Reading, UK ~ 51.4N, 1W) */
static double odb_gislat = 51.4;
static double odb_gislon = -1;

PRIVATE o_lock_t INSIDE_mylock = 0; /* A specific OMP-lock; initialized only once in
				       odb/lib/codb.c, routine codb_init_omp_locks_() */

PUBLIC void init_inside()
{
  char *env;
  INIT_LOCKID_WITH_NAME(&INSIDE_mylock,"inside.c:INSIDE_mylock");
  coml_set_lockid_(&INSIDE_mylock);
  if (!odb_gisroot) {
    env = getenv("ODB_GISROOT");
    if (env) odb_gisroot = STRDUP(env);
  }
  if (!odb_gisworld) {
    env = getenv("ODB_GISWORLD");
    if (env) odb_gisworld = STRDUP(env);
  }
  if (!odb_gisplace) {
    env = getenv("ODB_GISPLACE");
    if (env) odb_gisplace = STRDUP(env);
  }
  {
    env = getenv("ODB_GISLAT");
    if (env) odb_gislat = atof(env);
  }
  {
    env = getenv("ODB_GISLON");
    if (env) odb_gislon = atof(env);
  }
  coml_unset_lockid_(&INSIDE_mylock);
}

PRIVATE int
cmpNvertices(const void *A, const void *B)
{
  const Edge_Cache_t *a = A;
  const Edge_Cache_t *b = B;
  return (a->n < b->n) ? -1 : ((a->n > b->n) ? 1 : 0);
}

PRIVATE Region_Cache_t *
LoadPolygons(const char *region_name)
{
  Region_Cache_t *reg = NULL;
  if (odb_gisworld && region_name) {
    /* At present we cannot just call ODBc_open() etc. since IOASSIGN
       is static and refers to already opened database;
       But in the future this indeed is a prospect!
       For now, we 'ave use the "boring" odbsql-approach & unix-pipes */

    int nparts = 0;
    int ntotal = 0;

    typedef struct _texas_chainsaw_t {
      int poolno, id, partno, n;
      Box_t box;
      struct _texas_chainsaw_t *next;
    } texas_chainsaw_t;
    texas_chainsaw_t *cs = NULL;
    texas_chainsaw_t *pcs;

    DRHOOK_START(LoadPolygons);

    {
      uresult_t u;

      static const char fmt[] = /* A short query */
	"SELECT $#,id,partno,hdr.len "
	"FROM region,part "
	"WHERE name[1:$namelen] LIKE \"%s\" "
	"ORDERBY 1,2,3";

      char *query = NULL;
      int len = STRLEN(fmt) + STRLEN(region_name) + 1;
      ALLOCX(query, len);
      snprintf(query, len, fmt, region_name);

      u.alias = ODB_SubQuery(3, (double)-1, odb_gisworld, query);
      FREEX(query);
      if (u.res) {
	result_t *r = u.res;
	if (r->ncols_out == 4 && r->nrows_out > 0) {
	  Boolean row_wise = r->row_wise;
	  int j;
	  nparts = r->nrows_out; /* Just one result-set, since ORDERBY was used */
	  for (j=0; j<nparts; j++) {
	    texas_chainsaw_t *pcsnew;
	    CALLOC(pcsnew, 1);
	    pcsnew->poolno = row_wise ? r->d[j][0] : r->d[0][j];
	    pcsnew->id     = row_wise ? r->d[j][1] : r->d[1][j];
	    pcsnew->partno = row_wise ? r->d[j][2] : r->d[2][j];
	    pcsnew->n      = row_wise ? r->d[j][3] : r->d[3][j];
	    pcsnew->next = NULL;
	    ntotal += pcsnew->n;
	    if (!cs) {
	      pcs = cs = pcsnew;
	    }
	    else {
	      pcs->next = pcsnew;
	      pcs = pcsnew;
	    }
	  } /* for (j=0; j<nparts; j++) */
	} /* if (r->ncols_out == 4 && r->nrows_out > 0) */
	u.res = ODBc_unget_data(u.res);
      } /* if (u.res) */
    }

    if (nparts > 0) {
      uresult_t u;

      static const char fmt[] = /* Can produce thousands of lines of output */
	"SELECT lat,lon "
	"FROM region,part,hdr "
	"WHERE name[1:$namelen] LIKE \"%s\"";

      char *query = NULL;
      int len = STRLEN(fmt) + STRLEN(region_name) + 1;
      ALLOCX(query, len);
      snprintf(query, len, fmt, region_name);

      u.alias = ODB_SubQuery(3, (double)-1, odb_gisworld, query);
      FREEX(query);
      if (u.res) {
	result_t *r = u.res;
	if (r->ncols_out == 2) {
	  int nrows = 0;
	  while (r) {
	    nrows += r->nrows_out;
	    r = r->next;
	  } /* while (r) */
	  if (nrows == ntotal) {
	    int jj, jp;
	    CALLOC(reg, 1);
	    reg->name = STRDUP(region_name);
	    reg->nparts = nparts;
	    CALLOC(reg->part, nparts);
	    pcs = cs;
	    r = u.res; jj = 0;
	    for (jp=0; jp<nparts; jp++) {
	      Boolean row_wise = r->row_wise;
	      int j, n = pcs->n;
	      Edge_Cache_t *e = &reg->part[jp];
	      e->poolno = pcs->poolno;
	      e->id     = pcs->id;
	      e->partno = pcs->partno;
	      e->n      = n;
	      ALLOC(e->lat, n);
	      ALLOC(e->lon, n);
	      for (j=0; j<n; j++) {
		float xlat = row_wise ? r->d[jj][0] : r->d[0][jj];
		float xlon = row_wise ? r->d[jj][1] : r->d[1][jj];
		e->lat[j] = xlat;
		e->lon[j] = xlon;
		++jj;
	      } /* for (j=0; j<n; j++) */
	      pcs = pcs->next;
	      if (jj >= r->nrows_out) { r = r->next; jj = 0; } /* Go for the next chunk */
	    } /* for (jp=0; jp<nparts; jp++) */
	  }
	} /* if (r->ncols_out == 2) */
	u.res = ODBc_unget_data(u.res);
      } /* if (u.res) */
    }

    if (cs) {
      /* Release tmp space reserved by Texas chain-saw ... */
      pcs = cs;
      while (pcs) {
	texas_chainsaw_t *pcs_next = pcs->next;
	FREE(pcs);
	pcs = pcs_next;
      }
    } /* if (cs) */

    DRHOOK_END(0);
  } /* if (odb_gisworld && region_name) */
  return reg;
}


PUBLIC int
ODB_Inside(const char *region_name, double lat, double lon)
{
  int rc = 0;
  if (odb_gisworld && region_name) {
    Region_Cache_t *reg = NULL;
    Boolean add2chain = false;
    DRHOOK_START(ODB_Inside);
    
    coml_set_lockid_(&INSIDE_mylock);
    {
      DRHOOK_START(ODB_Inside:ODB_Common_StrEqual);
      reg = region_start;
      while (reg) {
	if (ODB_Common_StrEqual(reg->name,
				region_name,
				0, NULL,
				true)) {
	  break; /* matched !! */
	}
	reg = reg->next;
      }
      DRHOOK_END(0);
    }
    coml_unset_lockid_(&INSIDE_mylock);
    
    if (!reg) {
      reg = LoadPolygons(region_name);
      if (reg) add2chain = true;
    }
    
    if (!reg) {
      /* Still not found --> create an empty region to disable further invocations of odbsql */
      CALLOC(reg, 1);
      reg->name = STRDUP(region_name);
      add2chain = true;
    }

    if (add2chain && reg) {
      /* Calculate bounding boxes, sort parts w.r.t. no. of vertices etc. */
      int nparts = reg->nparts;
      if (nparts > 0) {
	int jp;
	Edge_Cache_t *e = reg->part;
	reg->box.minlat =  9999;
	reg->box.maxlat = -9999;
	reg->box.minlon =  9999;
	reg->box.maxlon = -9999;
	for (jp=0; jp<nparts; jp++) {
	  int j, n = e->n;
	  e->partno = jp+1; /* renumbered */
	  e->box.minlat =  9999;
	  e->box.maxlat = -9999;
	  e->box.minlon =  9999;
	  e->box.maxlon = -9999;
	  for (j=0; j<n; j++) {
	    float xlat = e->lat[j];
	    float xlon = e->lon[j];
	    e->box.minlat = MIN(e->box.minlat, xlat);
	    e->box.maxlat = MAX(e->box.maxlat, xlat);
	    e->box.minlon = MIN(e->box.minlon, xlon);
	    e->box.maxlon = MAX(e->box.maxlon, xlon);
	  }
	  reg->box.minlat = MIN(reg->box.minlat, e->box.minlat);
	  reg->box.maxlat = MAX(reg->box.maxlat, e->box.maxlat);
	  reg->box.minlon = MIN(reg->box.minlon, e->box.minlon);
	  reg->box.maxlon = MAX(reg->box.maxlon, e->box.maxlon);
	  ++e;
	}
	qsort(reg->part, nparts, sizeof(Edge_Cache_t), cmpNvertices);
      } /* if (nparts > 0) */
      reg->next = NULL;

      coml_set_lockid_(&INSIDE_mylock);
      if (!region_start) {
	region_last = region_start = reg;
      }
      else {
	region_last->next = reg;
	region_last = reg;
      }
      coml_unset_lockid_(&INSIDE_mylock);
    }

    if (reg) {
      /* Find if (lat,lon) is inside the region */
      int nparts = reg->nparts;
      float flat = (float)ODB_lldegrees(lat);
      float flon = (float)ODB_lldegrees(lon);
      if (nparts > 0 &&
	  flat >= reg->box.minlat && flat <= reg->box.maxlat &&
	  flon >= reg->box.minlon && flon <= reg->box.maxlon) {
	int jp;
	Edge_Cache_t *e = reg->part;
	/* Note: Parts have been sorted with smallest number of polylines first */
	for (jp=0; jp<nparts; jp++) {
	  int n = e->n;
	  if (n > 0 &&
	      flat >= e->box.minlat && flat <= e->box.maxlat &&
	      flon >= e->box.minlon && flon <= e->box.maxlon) {
	    Boolean inside = InSidePolygon(flat, flon, n, e->lat, e->lon);
	    if (inside) {
	      rc = 1;
	      break;
	    }
	  }
	  ++e;
	}
      }
    }
    DRHOOK_END(0);
  }
  return rc;
}


PUBLIC double
ODBinside(double region_name, double lat, double lon)
{
  double rc = 0;
  if (odb_gisworld) {
    /* Note: region_name is interpreted as an address to a character string (saddr) */
    char *str = NULL;
    S2D_Union u;
    u.dval = region_name;
    str = u.saddr;
    rc = (double)ODB_Inside(str, lat, lon);
  }
  return rc;
}


typedef struct _Place_t {
  char *name;
  double dis; /* distance to a reference (lat,lon)-location */
  double lat;
  double lon;
  double alt;
  double pop;
} Place_t;

static int nplaces = 0;
static Place_t *places = NULL;

PRIVATE Place_t *
FindPlace(const char *place_name, int *n)
{
  int nfound = 0;
  Place_t *pl = NULL;
  if (odb_gisplace && place_name) {
    int j;
    for (j=0; j<nplaces; j++) {
      Place_t *p = &places[j];
      if (ODB_Common_StrEqual(p->name,
			      place_name,
			      0, NULL,
			      true)) {
	pl = p; /* found */
	nfound = 1;
	break;
      }
    } /* for (j=0; j<nplaces; j++) */

    if (!pl) {
      /* Not found --> run a query */
      uresult_t u;

      static const char fmt[] =
	"SELECT distance(lat,lon,%.3f,%.3f) as dis,lat,lon,alt,pop "
	"FROM hdr "
	"WHERE name[1:$namelen] LIKE \"%s\" "
	"ORDERBY 1";

      char *query = NULL;
      int len = STRLEN(fmt) + STRLEN(place_name) + 100;
      ALLOCX(query, len);
      snprintf(query, len, fmt, odb_gislat, odb_gislon, place_name);

      u.alias = ODB_SubQuery(3, (double)-1, odb_gisplace, query);
      FREEX(query);
      if (u.res) {
	result_t *r = u.res;
	if (r->ncols_out == 5) {
	  int nrows = r->nrows_out; /* Just one result-set, since ORDERBY was used */
	  if (nrows > 0) {
	    Boolean row_wise = r->row_wise;
	    int last = nplaces;
	    int i, offset = last;
	    nplaces += nrows;
	    REALLOC(places, nplaces);
	    for (i=0; i<nrows; i++) {
	      double dis = row_wise ? r->d[i][0] : r->d[0][i];
	      double lat = row_wise ? r->d[i][1] : r->d[1][i];
	      double lon = row_wise ? r->d[i][2] : r->d[2][i];
	      double alt = row_wise ? r->d[i][3] : r->d[3][i];
	      double pop = row_wise ? r->d[i][4] : r->d[4][i];
	      places[offset+i].name = STRDUP(place_name);
	      places[offset+i].dis = dis;
	      places[offset+i].lat = lat;
	      places[offset+i].lon = lon;
	      places[offset+i].alt = alt;
	      places[offset+i].pop = pop;
	      if (++nfound == 1) pl = &places[last];
	    }
	  } /* if (nrows > 0) */
	}
	u.res = ODBc_unget_data(u.res);
      }
      if (!pl) {
	/* SQL did not find this place => do not search again */
	int last = nplaces++;
	REALLOC(places, nplaces);
	places[last].name = STRDUP(place_name);
	places[last].dis = mdi;
	places[last].lat = mdi;
	places[last].lon = mdi;
	places[last].alt = mdi;
	places[last].pop = mdi;
	pl = &places[last];
	nfound = 1;
      }
    }
  } /* if (odb_gisplace && place_name) */
  if (n) *n = nfound;
  return pl;
}


PUBLIC double
ODB_Near(const char *place_name, double lat, double lon)
{
  double distance = mdi;
  coml_set_lockid_(&INSIDE_mylock);
  { /* Must be locked at this level due to potentially changing "pl" of FindPlace() */
    int nfound = 0;
    Place_t *pl = FindPlace(place_name, &nfound);
    if (nfound > 0 && pl && pl->lat != mdi && pl->lon != mdi) {
      lat = ODB_lldegrees(lat);
      lon = ODB_lldegrees(lon);
      distance = Func_distance(pl->lat, pl->lon, lat, lon); /* A macro from odb.h */
    }
  }
  coml_unset_lockid_(&INSIDE_mylock);
  return distance;
}


PUBLIC double
ODBnear(double place_name, double lat, double lon)
{
  double rc = mdi;
  if (odb_gisplace) { /* $ODB_GISROOT/PLACE -database */
    /* Note: place_name is interpreted as an address to a character string (saddr) */
    char *str = NULL;
    S2D_Union u;
    u.dval = place_name;
    str = u.saddr;
    rc = ODB_Near(str, lat, lon);
  }
  return rc;
}

#define ODB_LATITUDE   1
#define ODB_LONGITUDE  2
#define ODB_ALTITUDE   3
#define ODB_POPULATION 4

PRIVATE double CommonStrFunc1(int key,
			      const char *place_name,
			      double dplace_name)
{
  double value = mdi;
  if (odb_gisplace && key > 0) { /* F.ex. $ODB_GISROOT/PLACE -database */
    coml_set_lockid_(&INSIDE_mylock);
    { /* Must be locked at this level due to potentially changing "pl" of FindPlace() */
      int nfound = 0;
      Place_t *pl = FindPlace(place_name, &nfound);
      if (nfound > 0 && pl) {
	char *str = place_name ? (char *)place_name : NULL;
	if (!str) {
	  /* Note: dplace_name is interpreted as an address to a character string (saddr) */
	  S2D_Union u;
	  u.dval = dplace_name;
	  str = u.saddr;
	}
	switch (key) {
	case ODB_LATITUDE   : value = pl->lat; break;
	case ODB_LONGITUDE  : value = pl->lon; break;
	case ODB_ALTITUDE   : value = pl->alt; break;
	case ODB_POPULATION : value = pl->pop; break;
	}
      } /* if (nfound > 0 && pl) */
    }
    coml_unset_lockid_(&INSIDE_mylock);
  }
  return value;
}

PUBLIC double ODB_Lat(const char *place_name)
{ return CommonStrFunc1(ODB_LATITUDE, place_name, 0); }

PUBLIC double ODBlat(double place_name)
{ return CommonStrFunc1(ODB_LATITUDE, NULL, place_name); }

PUBLIC double ODB_Lon(const char *place_name)
{ return CommonStrFunc1(ODB_LONGITUDE, place_name, 0); }

PUBLIC double ODBlon(double place_name)
{ return CommonStrFunc1(ODB_LONGITUDE, NULL, place_name); }

PUBLIC double ODB_Alt(const char *place_name)
{ return CommonStrFunc1(ODB_ALTITUDE, place_name, 0); }

PUBLIC double ODBalt(double place_name)
{ return CommonStrFunc1(ODB_ALTITUDE, NULL, place_name); }

PUBLIC double ODB_Pop(const char *place_name)
{ return CommonStrFunc1(ODB_POPULATION, place_name, 0); }

PUBLIC double ODBpop(double place_name)
{ return CommonStrFunc1(ODB_POPULATION, NULL, place_name); }

/* SUB-query processing */

PUBLIC double
ODBsubquery(const int nargs, const double args[])
{
  double rc = 0; /* uresult_t's alias */
  if (nargs >= 3 && args) {
    uresult_t u;
    int poolno = (int)args[0];
    S2D_Union u2, u3;
    char *db = NULL, *query = NULL;
    int n = nargs - 3; /* No. of additional (double) SET-parameters */
    int dblen = 0;
    u.res = NULL;
    if (poolno <= 0) poolno = -1;
    u2.dval = args[1]; db = u2.saddr;
    u3.dval = args[2]; query = u3.saddr;
    dblen = STRLEN(db);
    if (dblen >= 0) {
      /* For the moment using *ONLY* odbsql ... */
      static const char fmt[] = 
	"|$ODB_BINPATH/odbsql -q '%s%s'%s%s -NBT -e /dev/null -p%d -f binary";
      char *cmd = NULL;
      int len = STRLEN(fmt) + STRLEN(query) + dblen + 50;
      char *set = NULL;
      if (n > 0) { /* SET-params */
	const char setfmt[] = "SET $%d = %.14g;";
	char *aset = NULL;
	int asetlen = STRLEN(setfmt) + 100;
	int j, lenset = n * asetlen;
	ALLOC(set, lenset);
	*set = '\0';
	ALLOCX(aset, asetlen);
	for (j=0; j<n; j++) {
	  snprintf(aset, asetlen, setfmt, j+1, args[3+j]);
	  strcat(set, aset);
	}
	FREEX(aset);
      }
      ALLOCX(cmd, len);
      snprintf(cmd, len, fmt, 
	       set ? set : "",
	       query,
	       (dblen > 0) ? " -i" : "",
	       (dblen > 0) ? db : "",
	       poolno);
      u.res = ODBc_get_data_from_binary_file(cmd);
      FREEX(cmd);
      FREE(set);
    }
#if 0
    else {
      /* Use faster method, since the current database (BUT IS BROKEN ...) */
      /* Need to make IOASSIGN more dynamic first */
      int handle = ODBc_get_handle(NULL);
      info_t *info = ODBc_sql_prepare(handle, query);
      if (info) {
	result_t *res = NULL;
	if (poolno > 0) {
	  int nrows = ODBc_sql_exec(handle, info, poolno, NULL, NULL);
	  res = (nrows > 0) ? ODBc_get_data(handle, NULL, info, poolno, 1, nrows, false) : NULL;
	}
	else {
	  /* Also this is not quite right !! What if global_oper ? 
	     See odbsql.c for correct way in dealing with this */
	  int jp, npools = info->npools;
	  for (jp=1; jp<=npools; jp++) {
	    int iret = ODBc_sql_exec(handle, info, jp, NULL, NULL);
	    if (iret > 0) {
	      res = ODBc_get_data(handle, res, info, jp, 1, iret, false);
	    }
	  } /* for (jp=1; jp<=npools; jp++) */
	}
	u.res = res;
	(void) ODBc_sql_cancel(info);
      }
    }
#endif
    rc = u.res ? u.alias : 0;
  }
  return rc;
}


PUBLIC double
ODB_SubQuery(const int n, /* double poolno, const char *db, const char *query, */ ...)
{
  double rc = 0;
  if (n >= 3) {
    int j;
    double *args = NULL;
    double poolno;
    char *db, *query;
    S2D_Union u2, u3;
    va_list ap;
    va_start(ap, n);

    ALLOCX(args, n);

    poolno = va_arg(ap, double);
    args[0] = poolno;

    db = va_arg(ap, char *);
    u2.saddr = db;
    args[1] = u2.dval;

    query = va_arg(ap, char *);
    u3.saddr = query;
    args[2] = u3.dval;

    for (j=3; j<n; j++) {
      args[j] = va_arg(ap, double);
    }
    rc = ODBsubquery(n, args);
    FREEX(args);
    va_end(ap);
  }
  return rc; /* uresult_t's alias */
}


PUBLIC double
ODB_InQuery(double expr, double subquery, double runonce)
{
  double rc = 0;
  uresult_t u;
  u.alias = subquery;
  if (u.res) {
    result_t *r = u.res;
    int ncols = r->nrows_out;

    if (ncols > 0) {
      int nrows = 0;
      while (r) {
	nrows += r->nrows_out;
	r = r->next;
      } /* while (r) */

      if (nrows > 0) {
	r = u.res;
	while (r) {
	  Boolean row_wise = r->row_wise;
	  int jr, jc;
	  if (row_wise) {
	    for (jr=0; jr<nrows; jr++) {
	      const double *value = &r->d[jr][0];
	      for (jc=0; jc<ncols; jc++) {
		if (value[jc] == expr) { rc = 1; goto finish; }
	      } /* for (jc=0; jc<ncols; jc++) */
	    } /* for (jr=0; jr<nrows; jr++) */
	  }
	  else {
	    for (jc=0; jc<ncols; jc++) {
	      const double *value = &r->d[jc][0];
	      for (jr=0; jr<nrows; jr++) {
		if (value[jr] == expr) { rc = 1; goto finish; }
	      } /* for (jr=0; jr<nrows; jr++) */
	    } /* for (jc=0; jc<ncols; jc++) */
	  }
	  r = r->next;
	} /* while (r) */
      } /* if (nrows > 0) */
    } /* if (ncols > 0) */
  } /* if (u.res) */
 finish:

  /* When the subquery-parameter wasn't a RunOnceQuery(), 
     then perform cleanup every time */
  if (u.res && runonce != 1) u.res = ODBc_unget_data(u.res);

  return rc;
}
