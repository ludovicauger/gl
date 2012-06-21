    int _MPE_log_file;
    double _MPE_starttime;
    typedef struct {
 
    double evt_starttime;
    double evt_endtime;
    int evt_type;
    int evt_dest;
    int evt_tag;
    int evt_size;
 
    } _MPE_Event_t;
    _MPE_Event_t *_MPE_log_datas;
    int _MPE_log_size;
    int _MPE_log_index;

#define LOG_SIZE       8192
#define MPE_MAGIC      0xFEDCBA02
#define MPESEND        1
#define MPERECV        2
#define MPEBARRIER     3
#define MPEBCASTSTART  4
#define MPEBCASTSEND   5
#define MPEBCASTRECV   6
#define MPEBCASTEND    7
#define MPEPROBE       8
#define MPENBSEND      9
#define STATECHANGE    1000
