#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#include "./include/mpetrace.h"

PUBLIC void mpe_writelog (
                          int type,
                          double starttime,
                          int dest,
                          int tag,
                          int size)

    BEGIN
    double endtime;

    gettod_(&endtime);

    _MPE_log_datas[_MPE_log_index].evt_starttime = starttime;
    _MPE_log_datas[_MPE_log_index].evt_endtime = endtime;
    _MPE_log_datas[_MPE_log_index].evt_type = type;
    _MPE_log_datas[_MPE_log_index].evt_dest = dest;
    _MPE_log_datas[_MPE_log_index].evt_tag = tag;
    _MPE_log_datas[_MPE_log_index].evt_size = size;

    _MPE_log_size++;
    _MPE_log_index++;

    if(_MPE_log_index >= LOG_SIZE)
       BEGIN
       write(_MPE_log_file,_MPE_log_datas,sizeof(_MPE_Event_t)*LOG_SIZE);
       _MPE_log_index = 0;
       END

    return;
    END
