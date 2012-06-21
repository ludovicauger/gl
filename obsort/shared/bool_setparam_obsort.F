      SUBROUTINE bool_setparam_obsort(
     $     log_io, symbol_name, boolean_value, error_code)


      USE YOMSTDIN , ONLY : VERIFY_RUN,DUPLICATE_CHECK,TIMERANGE_CHECK,
     &            CLUSTER_CHECK,TIMECLUSTER_CHECK,OUT_OF_CORE_ECMA,
     &            SHUFFLE_CMA,SHUFFLE_BUFR,SORT_DATA,MATCHUP_DATA,
     &            INCREMENTAL_RUN,CANARI_RUN,WRITE_IFS,WRITE_MAP,
     &            USE_NEWCMAIO, USE_NEWBUFRIO, SYNC_WRITE, SYNC_READ,
     &            OBSMAP_WRITE, OBSMAP_READ,
     &            SYNC_TIMESLOTS, WRITE_ZERO_BUFR,
     &            FINTRAJ_ECMA
      USE YOMPARALLEL, ONLY : LBARRIER ,LMERGE
      USE YOMSEQNO , ONLY : L_CMP_SEQNO_LIST
      USE strhandler, only : toupper

      implicit none

      integer,       intent(in)  :: log_io
      character(len=*), intent(in)  :: symbol_name
      logical,       intent(in)  :: boolean_value
      integer,       intent(out) :: error_code
! === END OF INTERFACE BLOCK ===
      character(len=len(symbol_name)) LL_symbol_name

      error_code = 0

      LL_symbol_name = symbol_name
      call TOUPPER(LL_symbol_name)

      select case (LL_symbol_name)
      case ('VERIFY_RUN')
         VERIFY_RUN = boolean_value
      case ('OUT_OF_CORE_ECMA')
         OUT_OF_CORE_ECMA = boolean_value
      case ('DUPLICATE_CHECK')
         DUPLICATE_CHECK = boolean_value
      case ('CLUSTER_CHECK')
         CLUSTER_CHECK = boolean_value
      case ('TIMERANGE_CHECK')
         TIMERANGE_CHECK = boolean_value
      case ('TIMECLUSTER_CHECK')
         TIMECLUSTER_CHECK = boolean_value
      case ('WRITE_IFS')
         WRITE_IFS = boolean_value
      case ('WRITE_MAP')
         WRITE_MAP = boolean_value
      case ('OBSMAP_WRITE')
         OBSMAP_WRITE = boolean_value
      case ('OBSMAP_READ')
         OBSMAP_READ = boolean_value
      case ('LBARRIER')
         LBARRIER = boolean_value
      case ('LMERGE')
         LMERGE = boolean_value
      case ('SORT_DATA')
         SORT_DATA = boolean_value
      case ('MATCHUP_DATA')
         MATCHUP_DATA = boolean_value
      case ('SHUFFLE_CMA')
         SHUFFLE_CMA = boolean_value
      case ('SHUFFLE_BUFR')
         SHUFFLE_BUFR = boolean_value
      case ('L_CMP_SEQNO_LIST')
         L_CMP_SEQNO_LIST = boolean_value
      case ('INCREMENTAL_RUN')
         INCREMENTAL_RUN = boolean_value
      case ('CANARI_RUN')
         CANARI_RUN = boolean_value
      case ('USE_NEWCMAIO') 
         USE_NEWCMAIO = boolean_value
      case ('USE_NEWBUFRIO') 
         USE_NEWBUFRIO = boolean_value
      case ('SYNC_WRITE')
         SYNC_WRITE = boolean_value
      case ('SYNC_READ')
         SYNC_READ = boolean_value
      case ('SYNC_TIMESLOTS')
         SYNC_TIMESLOTS = boolean_value
      case ('WRITE_ZERO_BUFR')
         WRITE_ZERO_BUFR = boolean_value
      case ('FINTRAJ_ECMA')
         FINTRAJ_ECMA = boolean_value
      case default
         write(log_io,*)
     $        'BOOL_SETPARAM_OBSORT: Unrecognized variable "'//
     $        LL_symbol_name//'"'
         error_code = -1
         return
      end select

      write(log_io,*)
     $     'BOOL_SETPARAM_OBSORT: Variable '//
     $     LL_symbol_name//' set to ',boolean_value

      END SUBROUTINE bool_setparam_obsort


