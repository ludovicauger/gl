MODULE yomstdin

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE parconst


IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

!--   The following are in NAMELIST /namstdin/

INTEGER(KIND=JPIM) ::    NULOUT         ! stderr
INTEGER(KIND=JPIM) ::    NIN5           ! stdin
INTEGER(KIND=JPIM) ::    NOUT6          ! stdout
INTEGER(KIND=JPIM) ::    RUN_TYPE       ! 0 = BUFR-sort, 1 = Sort#1 , 2 = Sort#2, 3 = Matchup

logical    VERIFY_RUN      ! .FALSE. [def.] if verify run of RUN_TYPE 1 or 2
logical    DUPLICATE_CHECK ! .FALSE.[def.] checks for duplicate obs. seqnos
logical    TIMERANGE_CHECK ! .TRUE. [def.] check if obs. are in valid time range
logical    CLUSTER_CHECK   ! .FALSE. [def.] to enforce a cluster of obs. into the same processor
logical    TIMECLUSTER_CHECK ! .FALSE. [def.] to enforce stationary obs. into the same
!                processor on every timeslot
!                processor on every timeslot
logical    OUT_OF_CORE_ECMA  ! .FALSE.[def.] if ECMA will be held in-core (in Matchup runs)
logical    SHUFFLE_CMA       ! .TRUE. [def.] if CMA-data will be shuffled
logical    SHUFFLE_BUFR      ! .TRUE. [def.] if BUFR-data will be shuffled
logical    SORT_DATA         ! .TRUE. [def.] if sorting is to be performed
logical    MATCHUP_DATA      ! .TRUE. [def.] if matchup is to be performed
logical    FINTRAJ_ECMA      ! .FALSE. [def.] if ECMA (rather than CCMA) was used in the final traj.
!--   "The factory defaults" by Sami Saarinen 3/8/1998
!     Solves some serious "traps" in APREGE/CANARI/OBSORT section
!     As a consequence:
!     1) These two values are not updated in init_common('STDIN') anymore
!     2) Must be altered only via setparam_obsort (or via OBSORT NAMELIST)
!     3) Can be altered BEFORE calling setup_obsort
logical :: INCREMENTAL_RUN = .TRUE. ! .TRUE. [def.] if incremental run (for IFS/OBSPROC SUCMA)
!              (has to be updated upon DDR-read)
!              (has to be updated upon DDR-read)
logical :: CANARI_RUN = .FALSE.     ! .FALSE. [def.] if (French) canari run (for IFS/OBSPROC SUCMA)
!               (has to be updated upon DDR-read)
!               (has to be updated upon DDR-read)
!--   End of "factory defaults" -changes

logical    USE_NEWCMAIO      ! .TRUE.  [def.] if using re-written CMA etc. I/O libraries
logical    USE_NEWBUFRIO     ! .FALSE. [def.] if using re-written BUFR etc. I/O libraries (N/A yet)
logical    SYNC_WRITE        ! .FALSE. [def.] if CMA/BUFR per proc written synchronously
logical    SYNC_READ         ! .FALSE. [def.] if CMA/BUFR per proc read synchronously

logical    obsmap_write      ! .FALSE. [def.] if writing OBS-table to the file 'OBSMAP'
logical    obsmap_read       ! .FALSE. [def.] if reading OBS-table from the file 'OBSMAP'

logical    WRITE_ZERO_BUFR   ! .TRUE. [def.] if writing zero length BUFR-files in BUFRSORT

INTEGER(KIND=JPIM) ::    MAX_IOBUFLEN       ! Max I/O buffer length for out-of-core runs
INTEGER(KIND=JPIM) ::    NUM_INPUT_FILES    ! # of input file sets (CMA+BUFR or CMA)
INTEGER(KIND=JPIM) ::    NUM_OUTPUT_FILES   ! # of output file sets (CMA+BUFR or CMA)
INTEGER(KIND=JPIM) ::    NUM_TIME_SLOTS     ! # of time slots
INTEGER(KIND=JPIM) ::    TIME_INIT_YYYYMMDD ! Initial YYYYMMDD
INTEGER(KIND=JPIM) ::    TIME_INIT_HHMMSS   ! Initial HHMMSS
INTEGER(KIND=JPIM) ::    TIME_DELTA_4DVAR   ! Time delta
logical    WRITE_IFS          ! .FALSE. [def.] if IFS-file ('obs_boxes') is to be written
logical    WRITE_MAP          ! .FALSE. [def.] if obs distr. coast map written
INTEGER(KIND=JPIM) ::    CLUSTER_TOL        ! Tolerance for cluster checking
INTEGER(KIND=JPIM) ::    PRINT_NFIRST_OBS   ! Print N first obs. [0 is def.] to STDOUT;
!      -1 means print them all
!      -1 means print them all
INTEGER(KIND=JPIM) ::    BACKWARD_TIME      ! Backward margin (toward init time from ANTIME; usually negative)
INTEGER(KIND=JPIM) ::    FORWARD_TIME       ! Forward margin (toward end time from ANTIME; usually positive)

!--   The following are **NOT** in NAMELIST /namstdin/

INTEGER(KIND=JPIM) ::    CMA_DDRLEN(MAXFILES,2)    ! Total DDR-len per file (1=input, 2=output)
INTEGER(KIND=JPIM) ::    CMA_DATALEN(0:MAXFILES,2) ! DATA/CMA-array len per file
INTEGER(KIND=JPIM) ::    CMA_NOBS(0:MAXFILES,2)    ! # of obs. reports in CMA-file
INTEGER(KIND=JPIM) ::    CMA_TOTAL_LEN(2)          ! Total length of CMA-array (1=input, 2=output)
INTEGER(KIND=JPIM) ::    CMA_TOTAL_NOBS(2)         ! Total number of CMA-obs. (1=input, 2=output)
INTEGER(KIND=JPIM) ::    CMA_GLOBAL_LEN            ! Global length of CMA-array
INTEGER(KIND=JPIM) ::    CMA_GLOBAL_NOBS           ! Global number of CMA-obs.

INTEGER(KIND=JPIM) ::    BUFR_DATALEN(0:MAXFILES,2)  ! BUFR-file length in sizeof_int INTEGER words + 1
INTEGER(KIND=JPIM) ::    BUFR_NOBS(0:MAXFILES,2)     ! # of BUFR-messages per file
INTEGER(KIND=JPIM) ::    BUFR_TOTAL_LEN(2)         ! Total length of BUFR-array (1=input, 2=output)
INTEGER(KIND=JPIM) ::    BUFR_TOTAL_NOBS(2)        ! Total number of BUFR-obs. (1=input, 2=output)
INTEGER(KIND=JPIM) ::    BUFR_GLOBAL_LEN           ! Global length of BUFR-array
INTEGER(KIND=JPIM) ::    BUFR_GLOBAL_NOBS          ! Global number of CMA-obs.

INTEGER(KIND=JPIM) ::    TSCALE                    ! Time slot scaling: the next highest power of ten
INTEGER(KIND=JPIM) ::    maxreplen                 ! Maximum individual report length (local)
INTEGER(KIND=JPIM) ::    update_count              ! # of obs. after SHUFFLE from "obs_matchup()"
INTEGER(KIND=JPIM) ::    min_year                  ! Smallest year in format YYYY; f.ex. 1995
INTEGER(KIND=JPIM) ::    nobs_from_bufr            ! # of CMA-obs. calculated after BUFR-shuffle

logical  SYNC_TIMESLOTS ! Syncronize time slots across procs (TRUE, except V(irtual)MATCHUP)

!--   In NAMELIST /namstdin/, but CHARACTER-strings

character(len=MAXFILENAME_LEN)    LOG_FILE              ! Name of the logfile ('logfile.%p', '/dev/null' or '-')
character(len=MAXFILENAME_LEN)    NMLFILE               ! Namelist file name ('NAMLIS')
character(len=MAXFILENAME_LEN)    CMA_INPUT(MAXFILES)   ! Input CMA-file(s)
character(len=MAXFILENAME_LEN)    BUFR_INPUT(MAXFILES)  ! Input BUFR-file(s)
character(len=MAXFILENAME_LEN)    CMA_OUTPUT(MAXFILES)  ! Output CMA-file(s)
character(len=MAXFILENAME_LEN)    BUFR_OUTPUT(MAXFILES) ! Output BUFR-file(s)
character(len=MAXFILENAME_LEN)    IFS_FILE              ! Name of the communication file between sorting & IFS (output)
character(len=MAXFILENAME_LEN)    MAP_FILE              ! Name of the coast map Postscript (output)
character(len=MAXFILENAME_LEN)    PS_MACROS(2)          ! Name of the coast line INPUT-files (PS-macros)

character(len=MAXFILENAME_LEN)    OBSMAP_INPUT          ! Input file for OBS-table
character(len=MAXFILENAME_LEN)    OBSMAP_OUTPUT         ! Output file for OBS-table dump

END MODULE yomstdin
