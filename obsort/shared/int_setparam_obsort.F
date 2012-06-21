      SUBROUTINE int_setparam_obsort(
     $     log_io, symbol_name, int_value, error_code)

      USE PARCONST , ONLY : MIN_MSGLEN
      USE YOMSTDIN , ONLY : MAX_IOBUFLEN,NUM_TIME_SLOTS,
     &            TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,TIME_DELTA_4DVAR,
     &            PRINT_NFIRST_OBS,BACKWARD_TIME,FORWARD_TIME,MIN_YEAR,
     &            CLUSTER_TOL
      USE YOMPARALLEL, ONLY : NPROC    ,MAX_MSGLEN,MAX_MSGLAG,NTREE
      USE YOMSEQNO , ONLY : NUM_CMP_SEQNO_LIST,CMP_SEQNO_LIST

      implicit none

      integer,       intent(in)  :: log_io
      character*(*), intent(in)  :: symbol_name
      integer,       intent(in)  :: int_value
      integer,       intent(out) :: error_code
! === END OF INTERFACE BLOCK ===

      integer i

      error_code = 0
      i = int_value

      select case (symbol_name)
      case ('MAX_IOBUFLEN', 'max_iobuflen')
         MAX_IOBUFLEN = i
      case ('MIN_YEAR', 'min_year')
         min_year = i
      case ('TIME_INIT_YYYYMMDD', 'time_init_yyyymmdd')
         i = max(0,i)
         TIME_INIT_YYYYMMDD = i
      case ('TIME_INIT_HHMMSS', 'time_init_hhmmss')
         i = max(0,i)
         TIME_INIT_HHMMSS = i
      case ('TIME_DELTA_4DVAR', 'time_delta_4dvar')
         i = max(-1,i)
         TIME_DELTA_4DVAR = i
      case ('NUM_TIME_SLOTS', 'num_time_slots')
         i = max(1,i)
         NUM_TIME_SLOTS = i
      case ('PRINT_NFIRST_OBS', 'print_nfirst_obs')
         i = max(-1,i)
         PRINT_NFIRST_OBS = i
      case ('MAX_MSGLEN', 'max_msglen')
         i = max(MIN_MSGLEN, i)
         MAX_MSGLEN = i
      case ('MAX_MSGLAG', 'max_msglag')
         i = max(0,i)
         MAX_MSGLAG = i
      case ('NTREE', 'ntree')
         i = max(1,min(i,nproc-1))
         NTREE = i
      case ('NUM_CMP_SEQNO_LIST', 'num_cmp_seqno_list')
         i = max(0,i)
         if (ALLOCATED(CMP_SEQNO_LIST)) then
            i = min(i,size(CMP_SEQNO_LIST,dim=1))
         else
            i = 0
         endif
         NUM_CMP_SEQNO_LIST = i
      case ('CLUSTER_TOL', 'cluster_tol' )
         i = max(0,i)
         CLUSTER_TOL = i
      case ('BACKWARD_TIME', 'backward_time')
         BACKWARD_TIME = i
      case ('FORWARD_TIME', 'forward_time')
         FORWARD_TIME = i
      case default
         write(log_io,*)
     $        'INT_SETPARAM_OBSORT: Unrecognized variable "'//
     $        symbol_name//'"'
         error_code = -1
         return
      end select

      write(log_io,*)
     $     'INT_SETPARAM_OBSORT: Variable '//
     $     symbol_name//' set to ',i

      END SUBROUTINE int_setparam_obsort


