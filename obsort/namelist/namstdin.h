      namelist /NAM_STDIN/
     $     NULOUT, NIN5, NOUT6, ! stderr, stdin, stdout
     $     RUN_TYPE,            ! 0 = BUFR-sort, 1 = Sort#1 , 2 = Sort#2, 3 = Matchup
     $     VERIFY_RUN,          ! .FALSE. [def.] if verify run of RUN_TYPE 1 or 2

     $     DUPLICATE_CHECK,     ! .FALSE.[def.] checks for duplicate obs. seqnos
     $     TIMERANGE_CHECK,     ! .TRUE. [def.] check if obs. are in valid time range
     $     CLUSTER_CHECK,       ! .FALSE. [def.] to enforce a cluster
                                !                of obs. into the same processor
     $     TIMECLUSTER_CHECK,   ! .FALSE. [def.] to enforce stationary obs. into the same
                                !                processor on every timeslot
     $     INCREMENTAL_RUN,     ! .TRUE. [def.] if incremental run (for IFS/OBSPROC SUCMA)
                                ! Has to be updated upon DDR-read
     $     CANARI_RUN,          ! .FALSE. [def.] if (French) canari run (for IFS/OBSPROC SUCMA)
                                ! Has to be updated upon DDR-read

     $     SHUFFLE_CMA,         ! .TRUE. [def.] if CMA-data will be shuffled
     $     SHUFFLE_BUFR,        ! .TRUE. [def.] if BUFR-data will be shuffled

     $     NPROCA,              ! # of procs in latitudinal direction
     $     NPROCB,              ! # of procs in longitudinal direction

     $     MAX_MSGLEN,          ! Max comm. message len in bytes
     $     MAX_MSGLAG,          ! Message lag in shuffle phase (transpose)
     $     NTREE,               ! N-tree communication for global opers >= 1
     $     LBARRIER,            ! .TRUE. if synchronized SHUFFLEs
     $     LMERGE,              ! .TRUE. if efficient merge H/W available for global opers

     $     OUT_OF_CORE_ECMA,    ! .FALSE.[def.] if ECMA to be held in-core (in Matchup runs)
     $     MAX_IOBUFLEN,        ! Max I/O buffer length for out-of-core runs

     $     LOG_FILE,            ! Name of the logfile ('logfile.%p', '/dev/null' or '-')
     $     NMLFILE,             ! Namelist file name ('NAMLIS')

     $     NUM_INPUT_FILES,     ! # of input file sets (CMA+BUFR or CMA)
     $     CMA_INPUT,           ! Input CMA-file(s)
     $     BUFR_INPUT,          ! Input BUFR-file(s)

     $     NUM_OUTPUT_FILES,    ! # of output file sets (CMA+BUFR or CMA)
     $     CMA_OUTPUT,          ! Output CMA-file(s)
     $     BUFR_OUTPUT,         ! Output BUFR-file(s)

     $     NUM_TIME_SLOTS,      ! # of time slots
     $     TIME_INIT_YYYYMMDD,  ! Initial YYYYMMDD
     $     TIME_INIT_HHMMSS,    ! Initial HHMMSS
     $     TIME_DELTA_4DVAR,    ! Time delta 

     $     CLUSTER_TOL,         ! Tolerance for cluster checking

     $     PRINT_NFIRST_OBS,    ! Print N first obs. [0 is def.] to STDOUT; 
                                ! -1 means print them all ALL
     $     BACKWARD_TIME,       ! Backward margin (toward init time from ANTIME; usually negative)
     $     FORWARD_TIME         ! Forward margin (toward end time from ANTIME; usually positive)

