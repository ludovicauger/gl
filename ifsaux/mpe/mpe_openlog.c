#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#ifdef TRACE
#include  "./include/mpetrace.h"
#endif


int _MPL_my_job;
int _MPL_my_pe;


PUBLIC void mpe_openlog ()

    BEGIN

    int i;
    char log_output[64];
    double sendword;
    double recvword;
    int from;
    int tag;
    int size;
    int j;
    double starttime;
    double nowtime;
    double endtime;
    double sendtime;
    int magic_key;

    sprintf(log_output,"MPE_%5.5d.%3.3d.out%c",_MPL_my_job,_MPL_my_pe,0);
    _MPE_log_file = open (log_output,O_TRUNC | O_CREAT | O_RDWR,0777);
    if(_MPE_log_file < NULL)
       BEGIN
       fprintf(stderr,"Unable to open MPE log file. Tracing disabled");
       _MPE_trace = FALSE;
       END
/* Synchronise clocks  */
    if(_MPE_nbr > 1 )
       BEGIN
       if(_MPE_me == 1)
          BEGIN
          gettod_(&_MPE_starttime);
          for(i=1;i<_MPE_nbr;i++)
             BEGIN
             for(j=0;j<10;j++)
               BEGIN
               (void)VPP_SendDone(VPP_Send(i,j,(ADDRP)&sendword,8));
               (void)VPP_RecvDone(VPP_Recv(i,j,(ADDRP)&recvword,8),
                           &from,&tag,(size_t *)&size);
               END
             gettod_(&nowtime);
             nowtime=nowtime-_MPE_starttime;
             (void)VPP_SendDone(VPP_Send(i,10000+i,(ADDRP)&nowtime,8));
             END
         END
      else
         BEGIN
         gettod_(&_MPE_starttime);
         for(j=0;j<10;j++)
           BEGIN
           (void)VPP_RecvDone(VPP_Recv(0,j,(ADDRP)&recvword,8),
                           &from,&tag,(size_t *)&size);
           (void)VPP_SendDone(VPP_Send(0,j,(ADDRP)&sendword,8));
           END
         gettod_(&starttime);
         (void)VPP_RecvDone(VPP_Recv(0,10000+_MPE_me-1,(ADDRP)&nowtime,8),
                           &from,&tag,(size_t *)&size);
         _MPE_starttime=starttime-nowtime;

         END
      END

    else    /* Just a single PE */

       gettod_(&_MPE_starttime);

    _MPE_log_index=0;
    _MPE_log_size=0;
    _MPE_log_datas = (_MPE_Event_t *) malloc(sizeof(_MPE_Event_t)*LOG_SIZE);
    magic_key = MPE_MAGIC;
    write(_MPE_log_file,&magic_key,WORD_SIZE);
    write(_MPE_log_file,&_MPE_log_size,sizeof(_MPE_log_size));
    write(_MPE_log_file,&_MPE_starttime,sizeof(_MPE_starttime));

    return;
    END
