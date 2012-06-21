#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#define USAGE "getobs -y YEAR -m MONTH -o target_prefix -s obstypes -help\n"
#define FLAGS "y:m:o:hs:"

main(int argc, char *argv[])
{
  int errflg = 0;
  int print_help = 0;
  int year = 0;
  int month = 0;
  int last_day;
  char *target_prefix = "getobs";
  char *obstypes = NULL;
  int c;

  while ((c = getopt(argc, argv, FLAGS)) != -1) {
    switch (c) {
    case 'y':
      year = atoi(optarg);
      break;
    case 'm':
      month = atoi(optarg);
      break;
    case 'o':
      target_prefix = strdup(optarg);
      break;
    case 's':
      obstypes = strdup(optarg);
      break;
/*
    case '':
      break;
*/
    case '?':
    case 'h':
      print_help++;
      break;
    default:
      errflg++;
      break;
    }
  }

  if (year < 1900 || year > 2100) {
    fprintf(stderr,"*** Error: Unsupported year '%d'\n",year);
    errflg++;
  }

  if (month < 1 || month > 12) {
    fprintf(stderr,"*** Error: Unsupported month '%d'\n",month);
    errflg++;
  }

  if (errflg) print_help++;

  if (print_help) {
    fprintf(stderr, USAGE);
  }

  if (errflg) {
    exit(1);
  }

  if (month == 4 || month == 6 || month == 9 || month == 11) {
    last_day = 30;
  }
  else if (month == 2) {
    int is_leap_year =
      (year%4 == 0) && (year%100 != 0 || year%400 == 0);
    last_day = is_leap_year ? 29 : 28;
  }
  else {
    last_day = 31;
  }

  if (!obstypes) obstypes = strdup("all");

  printf("retrieve,\n");
  printf("  time=0000,\n");
  printf("  range=1439,\n");
  printf("  type=ob,\n");
  printf("  date=%d-%2.2d-%2.2d/to/%d-%2.2d-%2.2d,\n",
	 year,month,1,year,month,last_day);
  printf("  stream=oper,\n");
  printf("  class=od,\n");
  printf("  obstype=%s,\n",obstypes);
  printf("  expver=1,\n");
  printf("  obsgroup=con,\n");
  printf("  use=infrequent,\n");
  printf("  target='%s_%2.2d'\n",target_prefix,month);
}
