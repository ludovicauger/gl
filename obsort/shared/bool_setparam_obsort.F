      SUBROUTINE bool_setparam_obsort(
     $     log_io, symbol_name, boolean_value, error_code)


      USE YOMSTDIN , ONLY : VERIFY_RUN,DUPLICATE_CHECK,TIMERANGE_CHECK,
     &            CLUSTER_CHECK,TIMECLUSTER_CHECK,OUT_OF_CORE_ECMA,
     &            SHUFFLE_CMA,SHUFFLE_BUFR,SORT_DATA,MATCHUP_DATA,
     &            INCREMENTAL_RUN,CANARI_RUN,WRITE_IFS,WRITE_MAP
      USE YOMPARALLEL, ONLY : LBARRIER ,LMERGE
      USE YOMSEQNO , ONLY : L_CMP_SEQNO_LIST

      implicit none

      integer,       intent(in)  :: log_io
      character*(*), intent(in)  :: symbol_name
      logical,       intent(in)  :: boolean_value
      integer,       intent(out) :: error_code
! === END OF INTERFACE BLOCK ===

      error_code = 0

      select case (symbol_name)
      case ('VERIFY_RUN', 'verify_run')
         VERIFY_RUN = boolean_value
      case ('OUT_OF_CORE_ECMA', 'out_of_core_ecma')
         OUT_OF_CORE_ECMA = boolean_value
      case ('DUPLICATE_CHECK', 'duplicate_check')
         DUPLICATE_CHECK = boolean_value
      case ('CLUSTER_CHECK', 'cluster_check')
         CLUSTER_CHECK = boolean_value
      case ('TIMERANGE_CHECK', 'timerange_check')
         TIMERANGE_CHECK = boolean_value
      case ('TIMECLUSTER_CHECK', 'timecluster_check')
         TIMECLUSTER_CHECK = boolean_value
      case ('WRITE_IFS', 'write_ifs')
         WRITE_IFS = boolean_value
      case ('WRITE_MAP', 'write_map')
         WRITE_MAP = boolean_value
      case ('LBARRIER', 'lbarrier')
         LBARRIER = boolean_value
      case ('LMERGE', 'lmerge')
         LMERGE = boolean_value
      case ('SORT_DATA', 'sort_data')
         SORT_DATA = boolean_value
      case ('MATCHUP_DATA', 'matchup_data')
         MATCHUP_DATA = boolean_value
      case ('SHUFFLE_CMA', 'shuffle_cma')
         SHUFFLE_CMA = boolean_value
      case ('SHUFFLE_BUFR', 'shuffle_bufr')
         SHUFFLE_BUFR = boolean_value
      case ('L_CMP_SEQNO_LIST', 'l_cmp_seqno_list')
         L_CMP_SEQNO_LIST = boolean_value
      case ('INCREMENTAL_RUN', 'incremental_run')
         INCREMENTAL_RUN = boolean_value
      case ('CANARI_RUN', 'canari_run')
         CANARI_RUN = boolean_value
      case default
         write(log_io,*)
     $        'BOOL_SETPARAM_OBSORT: Unrecognized variable "'//
     $        symbol_name//'"'
         error_code = -1
         return
      end select

      write(log_io,*)
     $     'BOOL_SETPARAM_OBSORT: Variable '//
     $     symbol_name//' set to ',boolean_value

      END SUBROUTINE bool_setparam_obsort


