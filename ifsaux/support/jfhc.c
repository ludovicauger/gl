#ifdef RS6K
#include <stdlib.h>
#include <stdio.h>
#include <sys/processor.h>
#include <unistd.h>
#include <sys/thread.h>
#include <sys/processor.h>
#include <string.h>

void aff_(int* icpu, int* ncpu)
{
   *icpu=mycpu();
   *ncpu=sysconf(_SC_NPROCESSORS_ONLN);
}


tid_t jbind_(proc)
  int *proc;
{
  tid_t t;
  t=thread_self();
/*
  printf("proc=%d\n",*proc);
  printf("thread=%d\n",t);
*/
  bindprocessor(BINDTHREAD,t,*proc);
}

int is_smt_on_()
{
  FILE *out;
  char v2[80];
  int i, jj;
  out=popen("mpstat -s | grep cpu | grep -v System | sed s/cpu//g","r");
  jj=-99;
  fscanf(out,"%d",&jj);
  return jj;
}


void smt_(int *ncpu, int *icpu)
{
  FILE *out;
  char v2[80];
  int i;
/*
  printf("popen\n");
  out=popen("mpstat -s","r");
  fscanf(out,"%s",&v2);
  printf("%s %d\n",v2,strlen(v2));
  if(strlen(v2) > 0 ) {
    printf("popenagain\n");
*/
    out=popen("mpstat -s | grep cpu | grep -v System | sed s/cpu//g","r");
    for (i=0; i<*ncpu; i++) {
      fscanf(out,"%d",&icpu[i]); /* No change if no SMT */
/*
      printf("%i\n",icpu[i]);
*/
    }
/*
  }
*/
}
#endif
