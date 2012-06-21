#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#include "./include/mpetrace.h"

PUBLIC void mpe_closelog ()

    BEGIN

    write(_MPE_log_file,_MPE_log_datas,sizeof(_MPE_Event_t)*_MPE_log_index);

    lseek(_MPE_log_file,4,SEEK_SET);
    write(_MPE_log_file,&_MPE_log_size,sizeof(_MPE_log_size));
    close(_MPE_log_file);
    free(_MPE_log_datas);
    return;
    END
