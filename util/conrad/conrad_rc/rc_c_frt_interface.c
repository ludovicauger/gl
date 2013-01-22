
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

int args=0, acount=0;
char**argv;

extern  int readRD(int args, char**argv);

int get_f_arg_(  char *s, int ns)
{
    char *cpt=strtok(s," ");
    argv[acount]=(char*)calloc(strlen(cpt)+1,sizeof(char));
    strcpy(argv[acount++],s);
    return(acount);
}

void getargs_no_(int *na)
{
    args=*na+1;
    argv=(char**)calloc(args,sizeof(char*));
}

void print_args_()
{
    int i;
    printf("\nargs=%d\n\n",args);
    for (i=0; i < args; i++ )
    printf("%d  %s\n",i,argv[i]);
}

void read_radar_data_(int *iret)
{
    printf("**** read_radar_data_()!!!! *****\n");
    *iret = readRD(args,argv);

}
