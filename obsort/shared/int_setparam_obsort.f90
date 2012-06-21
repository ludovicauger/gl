      SUBROUTINE int_setparam_obsort(
     $     log_io, symbol_name, int_value, error_code)

      USE PARCONST , ONLY : MIN_MSGLEN, MAXTIME_SLOTS
      USE YOMSTDIN , ONLY : MAX_IOBUFLEN,NUM_TIME_SLOTS,
     &            TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,TIME_DELTA_4DVAR,
     &            PRINT_NFIRST_OBS,BACKWARD_TIME,FORWARD_TIME,MIN_YEAR,
     &            CLUSTER_TOL
      USE YOMPARALLEL, ONLY : NPROC    ,MAX_MSGLEN,MAX_MSGLAG,NTREE
      USE YOMSEQNO , ONLY : NUM_CMP_SEQNO_LIST,CMP_SEQNO_LIST
      USE strhandler, only : toupper
      USE yomvirt  , only : vnprocA, vnprocB

      implicit none

      integer,       intent(in)  :: log_io
      character(len=*), intent(in)  :: symbol_name
      integer,       intent(in)  :: int_value
      integer,       intent(out) :: error_code
! === END OF INTERFACE BLOCK ===
      character(len=len(symbol_name)) LL_symbol_name
      integer i

      error_code = 0
      i = int_value

      LL_symbol_name = symbol_name
      call TOUPPER(LL_symbol_name)

      select case (LL_symbol_name)
      case ('MAX_IOBUFLEN')
         MAX_IOBUFLEN = i
      case ('MIN_YEAR')
         min_year = i
      case ('TIME_INIT_YYYYMMDD')
         i = max(0,i)
         TIME_INIT_YYYYMMDD = i
      case ('TIME_INIT_HHMMSS')
         i = max(0,i)
         TIME_INIT_HHMMSS = i
      case ('TIME_DELTA_4DVAR')
         i = max(-1,i)
         TIME_DELTA_4DVAR = i
      case ('NUM_TIME_SLOTS')
         i = min(max(1,i), MAXTIME_SLOTS)
         NUM_TIME_SLOTS = i
      case ('PRINT_NFIRST_OBS')
         i = max(-1,i)
         PRINT_NFIRST_OBS = i
      case ('MAX_MSGLEN')
         i = max(MIN_MSGLEN, i)
         MAX_MSGLEN = i
      case ('MAX_MSGLAG')
         i = max(0,i)
         MAX_MSGLAG = i
      case ('NTREE')
         i = max(1,min(i,nproc-1))
         NTREE = i
      case ('NUM_CMP_SEQNO_LIST')
         i = max(0,i)
         if (ALLOCATED(CMP_SEQNO_LIST)) then
            i = min(i,size(CMP_SEQNO_LIST,dim=1))
         else
            i = 0
         endif
         NUM_CMP_SEQNO_LIST = i
      case ('CLUSTER_TOL')
         i = max(0,i)
         CLUSTER_TOL = i
      case ('BACKWARD_TIME')
         BACKWARD_TIME = i
      case ('FORWARD_TIME')
         FORWARD_TIME = i
      case ('VNPROCA')
         VNPROCA = max(1,i)
      case ('VNPROCB')
         VNPROCB = max(1,i)
      case default
         write(log_io,*)
     $        'INT_SETPARAM_OBSORT: Unrecognized variable "'//
     $        LL_symbol_name//'"'
         error_code = -1
         return
      end select

      write(log_io,*)
     $     'INT_SETPARAM_OBSORT: Variable '//
     $     LL_symbol_name//' set to ',i

      END SUBROUTINE int_setparam_obsort


