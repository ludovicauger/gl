
/* twindow.c */


#ifdef STANDALONE_TEST
#include <stdio.h>
#include <stdlib.h>
#define boolean int
#define PUBLIC
#define PRIVATE static
#define ABS(x) ( (x) >= 0 ? (x) : -(x) )
#else
#include "odb.h"
#endif

PRIVATE int allow_sec_error = 0; /* When non-zero, allows seconds to be > 59 ==> fixed to 59 */
PRIVATE int allow_min_error = 0; /* When non-zero, allows minutes to be > 59 ==> fixed to 59 */
PRIVATE int allow_hour_error= 0; /* When non-zero, allows hours to be > 23 ==> fixed to 23 */

/* secdiff() from Y2K-compliant ECLIB */

#if defined(_ABI64) || defined(__uxpch__) || defined(VPP5000) || defined(__64BIT__) || defined(NECSX)
        typedef int _int32_t;
#else
        typedef long int _int32_t;
#endif


extern void
secdiff(const _int32_t *const year1,
	const _int32_t *const month1,
	const _int32_t *const day1,
	const _int32_t *const hour1,
	const _int32_t *const min1,
	const _int32_t *const sec1,
	const _int32_t *const year2,
	const _int32_t *const month2,
	const _int32_t *const day2,
	const _int32_t *const hour2,
	const _int32_t *const min2,
	const _int32_t *const sec2,
	_int32_t *const seconds,
	_int32_t *const ret);

PRIVATE _int32_t RC_tdiff = 0;

PUBLIC void
codb_allow_time_error_(int *p_allow_errors) /* when set to HHMMSS , then allow errors
					       in seconds, if SS > 0
					       in minutes, if MM > 0
					       in hours, if HH > 0
					       So :
					       if set to 1 --> tolerate errors only in seconds
					       if set to 100 --> tolerate errors only in minutes
					       if set to 10000 --> tolerate errors only in hours
					       or if set to 10101 --> tolerate errors in HH,MM & SS
					     */
{
  if (p_allow_errors) {
    int x = ABS(*p_allow_errors);
    int hh = x/10000;
    int mm = (x%10000)/100;
    int ss = x%100;
    allow_sec_error = (ss > 0);
    allow_min_error = (mm > 0);
    allow_hour_error = (hh > 0);
  }
}

PUBLIC int
ODB_tdiff(int target_date,  /* Date to be checked */   
	  int target_time,  /* Time to be checked */
	  int anal_date,    /* Analysis date in format YYYYMMDD */
	  int anal_time     /* Analysis time in format   HHMMSS */
	  )
     /* Calculates difference in seconds */
{
  _int32_t diff = 0;

  _int32_t yyyy_target = target_date/10000;
  _int32_t month_target = (target_date%10000)/100;
  _int32_t day_target = target_date%100;
  _int32_t hour_target = target_time/10000;
  _int32_t min_target = (target_time%10000)/100;
  _int32_t sec_target = target_time%100;
  
  _int32_t yyyy_anal = anal_date/10000;
  _int32_t month_anal = (anal_date%10000)/100;
  _int32_t day_anal = anal_date%100;
  _int32_t hour_anal = anal_time/10000;
  _int32_t min_anal = (anal_time%10000)/100;
  _int32_t sec_anal = anal_time%100;

  if (allow_hour_error) {
    if (hour_target > 23) hour_target = 23; 
    if (hour_anal > 23) hour_anal = 23;
  }

  if (allow_min_error) {
    if (min_target > 59) min_target = 59; 
    if (min_anal > 59) min_anal = 59;
  }

  if (allow_sec_error) {
    if (sec_target > 59) sec_target = 59;
    if (sec_anal > 59) sec_anal = 59;
  }

  secdiff(&yyyy_target, &month_target, &day_target, &hour_target, &min_target, &sec_target,
	  &yyyy_anal, &month_anal, &day_anal, &hour_anal, &min_anal, &sec_anal,
	  &diff,
	  &RC_tdiff);

  return (int)diff;
}


PUBLIC boolean
ODB_twindow(int target_date,  /* Date to be checked */   
	    int target_time,  /* Time to be checked */
	    int anal_date,    /* Analysis date in format YYYYMMDD */
	    int anal_time,    /* Analysis time in format   HHMMSS */
	    int left_margin,  /* Left bdry; offset from analysis tstamp in +/-HHMMSS, HH can be > 23 */
	    int right_margin  /* Right bdry;  offset from analysis tstamp in +/-HHMMSS, HH can be > 23 */
	    )
{
  /* twindow: Resolution in seconds */

  boolean inside = 0;
  int rc = 0;
  int leftsec = 0, rightsec = 0;
  int diff = 0;
  int sign, hour, min, sec;
  
  sign = (left_margin < 0) ? -1 : 1;
  left_margin = ABS(left_margin);
  hour = left_margin/10000;
  min = (left_margin%10000)/100;
  sec = left_margin%100;
  left_margin *= sign;

#if 0
  if (hour > 23) {
    if (allow_hour_error) hour = 23;
    else rc++;
  }
#endif

  if (min > 59) {
    if (allow_min_error) min = 59;
    else rc++;
  }

  if (sec > 59) {
    if (allow_sec_error) sec = 59;
    else rc++;
  }

  if (rc == 0) {
    leftsec = hour * 3600 + min * 60 + sec;
    leftsec *= sign;
  }

  sign = (right_margin < 0) ? -1 : 1;
  right_margin = ABS(right_margin);
  hour = right_margin/10000;
  min = (right_margin%10000)/100;
  sec = right_margin%100;
  right_margin *= sign;

#if 0
  if (hour > 23) {
    if (allow_hour_error) hour = 23;
    else rc++;
  }
#endif

  if (min > 59) {
    if (allow_min_error) min = 59;
    else rc++;
  }

  if (sec > 59) {
    if (allow_sec_error) sec = 59;
    else rc++;
  }

  if (rc == 0) {
    rightsec = hour * 3600 + min * 60 + sec;
    rightsec *= sign;
  }

  if (rc == 0) {
    diff = ODB_tdiff(target_date, target_time, anal_date, anal_time);
    rc = RC_tdiff;
  }
  else {
    fprintf(stderr,"ODB_twindow: Invalid left and/or right margins\n");
    fprintf(stderr,"             Use +/-HHMMSS format (HH >= 0, MM <= 59, SS <= 59)\n");
    fprintf(stderr,"              Left margin = %d\n", left_margin);
    fprintf(stderr,"             Right margin = %d\n", right_margin);
  }

  if (rc != 0) {
#ifdef STANDALONE_TEST
    fprintf(stderr,"*** Error ***\n");
    exit(1);
#else
    /* char p[] = "ODB_twindow"; */
    fprintf(stderr,"ODB_twindow: Invalid date, time and/or margin(s)\n");
    fprintf(stderr,"               Target (date,time) = (%8.8d, %6.6d)\n",
	    target_date, target_time);
    fprintf(stderr,"             Analysis (date,time) = (%8.8d, %6.6d)\n",
	    anal_date, anal_time);
    fprintf(stderr,"             Margins (left,right) = (%d, %d)\n",
	    left_margin, right_margin);
    /* codb_abort_func_(p, strlen(p)); */
    inside = 0;
#endif
  }
  else {
    inside = (( rc == 0 ) && ( diff >= leftsec && diff <= rightsec ));
  }

#ifdef STANDALONE_TEST
  printf("target: %8.8d %6.6d\n", target_date, target_time);
  printf("  anal: %8.8d %6.6d\n",   anal_date,   anal_time);
  printf("  diff: %d seconds with rc = %d\n", diff, rc);
  printf("  left: %6d (%d sec)\n",  left_margin, leftsec);
  printf(" right: %6d (%d sec)\n", right_margin, rightsec);
  printf("inside: %d\n",inside);
#endif

  return inside;
}

/* Fortran callable */

PUBLIC void
codb_twindow_(const int *target_date,
	      const int *target_time,
	      const int *anal_date,
	      const int *anal_time,
	      const int *left_margin,
	      const int *right_margin,
	      int *retcode)
{
  *retcode = ODB_twindow(*target_date,
			 *target_time,
			 *anal_date,
			 *anal_time,
			 *left_margin,
			 *right_margin);
}


PUBLIC void
codb_tdiff_(const int *target_date,
	    const int *target_time,
	    const int *anal_date,
	    const int *anal_time,
	    int *diff)
{
  *diff = ODB_tdiff(*target_date,
		    *target_time,
		    *anal_date,
		    *anal_time);
}

#ifdef STANDALONE_TEST
main(int argc, char *argv[])
{
  if (--argc != 6) {
    fprintf(stderr,"Usage: %s tgdate tgtime andate antime leftmargin rightmargin\n",argv[0]);
    exit(1);
  }
  else {
    int target_date  = atoi(argv[1]);  /* Date to be checked */   
    int target_time  = atoi(argv[2]);  /* Time to be checked */
    int anal_date    = atoi(argv[3]);  /* Analysis date in format YYYYMMDD */
    int anal_time    = atoi(argv[4]);  /* Analysis time in format   HHMMSS */
    int left_margin  = atoi(argv[5]);  /* Left bdry in format HHMMSS*/
    int right_margin = atoi(argv[6]);  /* Right bdry in format HHMMSS*/

    ODB_twindow(target_date,
		target_time,
		anal_date,
		anal_time,
		left_margin,
		right_margin);
  }
}
#endif
