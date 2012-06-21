#include <stdio.h>
#include <sys/types.h>
#include <sys/file.h>
#include <stdlib.h>
#include <unistd.h>
#include <limits.h>
#include <errno.h>

#ifndef MAXPATHLEN
#define MAXPATHLEN  PATH_MAX
#endif

/**************************************************************************

    Lock file, execute script and unlock file

    Used to execute a script with unique access
 
    Environment variables SCRIPT_NAME and LOCKFL_NAME
    must be defined, if they are not it will exit.

    Author:   C. Gimeno   January 1994
              modified N. Wedi Fujitsu 1996

# error codes: 

# 1 : get_env error
# 2 : file opening error
# 3 : locking file error 
# 4 : executing script error

**************************************************************************/


/* int lockf (int, int); */
static int get_env(char*, char *);

int main(int argc,char *argv[])
{

     extern char *optarg;
     extern int optind;
     int c; 
     int errflg = 0;
     FILE *fl;
     char *script = NULL;
     char *lockfl = NULL;
     int ret=0;
     int fd;

while ((c = getopt(argc, argv, "c:l:")) != EOF)
  switch (c) {
  case 'c':
    script = optarg;
    break;
  case 'l':
    lockfl = optarg;
    break;
  case '?':
    errflg++;
  }
if (errflg) {
  (void)fprintf(stderr,
                "usage: funlock -c<exec_command> -l<lock-file>\n");
  exit (2);
}
for ( ; optind < argc; optind++) {
/*  (void)printf("%s %d\n", argv[optind],optind);  */
}

if ( argc > 3 ) {

/* For exclusive locking files must be open in mode r+ or w !  */

     fl = fopen(lockfl,"r+");
     if ( !fl )
     {
         printf("Error opening file %s",lockfl); 
         perror(lockfl);
         return(2);
     }


/*   Lock file                                                      */

     ret = lockf(fileno(fl),F_TLOCK,0);
     if ( ret != 0 )
     {
         printf("Error locking file %s ret = %d",lockfl,ret); 
         perror("ERROR");
         return(3);
     }

/*   Execute script                                                 */

     ret = system(script);
     if ( ret != 0 )
     { 
       printf("Error executing script %s ret = %d\n",  
                     script,ret);   
       return(4);
     }


/*   Unlock file                                                    */

     ret=lockf(fileno(fl),F_ULOCK,0);
     if ( ret != 0 )
     {
         printf("Error unlocking file %s\n ret = %d",
                     lockfl,ret);  
         return(3);
     }

/*   Close files                                                    */

     if ( fclose(fl) != 0 )
     {
         perror(lockfl);
         return(2);
     }
     return(0);

}
else {
  (void)fprintf(stderr,
                "usage: funlock -c<exec_command> -l<lock-file>\n");
  exit (2);
}

}

static int get_env(char*s,char *p)

{
     char *env;
     env  = getenv(s);
     if (env) 
     {
        strcpy(p,env);
        return 0;
     }
     else 
     {
        return -1;
     }
}
