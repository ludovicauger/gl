/* copyfile.c */

/* copies file into a file-stream pointed by fpout */

#include "defs.h"

int 
ODB_copyfile(FILE *fpout, const char *file,
	     const char *start_mark, const char *end_mark,
	     Boolean backslash_dblquote)
{
  int rc = 0;
  if (fpout && file) {
    FILE *fp = FOPEN(file, "r");
    if (fp) {
      int c;
      int newline = 1;
      int start_mark_printed = 0;
      int end_mark_printed = 0;

      while ((c = fgetc(fp)) != EOF) {
	rc++;
	if (newline && start_mark) {
	  fprintf(fpout,"%s", start_mark);
	  start_mark_printed = 1;
	  newline = 0;
	  end_mark_printed = 0;
	}
	newline = (c == '\n');
	if (newline && end_mark) {
	  fprintf(fpout,"%s", end_mark);
	  end_mark_printed = 1;
	}
	if (c == '"' &&  backslash_dblquote) fprintf(fpout,"\\");
	fprintf(fpout,"%c", c);
      } /* while ((c = fgetc(fp)) != EOF) */

      if (start_mark_printed && !end_mark_printed && end_mark) {
	/* In case file does not end with newline */
	fprintf(fpout,"%s", end_mark);
      }
      FCLOSE(fp);
    }
    else {
      perror(file);
      rc = -1;
    }
  }
  return rc;
}
