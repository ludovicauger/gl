      SUBROUTINE wtfunc_obsort(
     $     klog_io, cd_namelist_file, kerror_code)

      USE PARCONST , ONLY : MAXWT
      USE YOMPARALLEL, ONLY : NPROCA   ,NPROCB   ,MAX_MSGLEN,MAX_MSGLAG,
     &            NTREE    ,LBARRIER ,LMERGE
      USE YOMSTDIN , ONLY : NULOUT   ,NIN5     ,NOUT6    ,RUN_TYPE ,
     &            VERIFY_RUN,DUPLICATE_CHECK,TIMERANGE_CHECK,
     &            CLUSTER_CHECK,TIMECLUSTER_CHECK,OUT_OF_CORE_ECMA,
     &            SHUFFLE_CMA,SHUFFLE_BUFR,INCREMENTAL_RUN,CANARI_RUN,
     &            MAX_IOBUFLEN,NUM_INPUT_FILES,NUM_OUTPUT_FILES,
     &            NUM_TIME_SLOTS,TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,
     &            TIME_DELTA_4DVAR,PRINT_NFIRST_OBS,BACKWARD_TIME,
     &            FORWARD_TIME,LOG_FILE ,NMLFILE  ,CMA_INPUT,BUFR_INPUT,
     &            CMA_OUTPUT,BUFR_OUTPUT, CLUSTER_TOL
      USE YOMWT    , ONLY : CWTLABEL ,NWTMETHOD,NWTPARAM ,NWT      ,
     &            WTSCALING,WTLIST   ,NWTELEMS

      implicit none

      integer, intent(in)        :: klog_io
      character*(*), intent(in)  :: cd_namelist_file
      integer, intent(out)       :: kerror_code
! === END OF INTERFACE BLOCK ===

#include "namstdin.h"

      INTERFACE
#include "read_namelist.h"
#include "check_namelist.h"
#include "wtfunc.h"
#include "get_freeunit.h"
#include "init_common.h"
      END INTERFACE

      integer log_io, nml_in, error_code
      logical LL_file_exist

      log_io = klog_io
      error_code = 0

      write(log_io,*)
     $     'WTFUNC_OBSORT: Setting up weight function for sorting ...'

      if (cd_namelist_file /= ' ') then
         nml_in = -1

         inquire(file=cd_namelist_file, exist=LL_file_exist)

         if (LL_file_exist) then
            NMLFILE = cd_namelist_file
            CALL get_freeunit(log_io, nml_in)

            if (nml_in < 0) then
               error_code = -1
               NMLFILE = trim(cd_namelist_file)//
     $              ' <no free unit available>'
            endif

            CALL read_namelist(log_io, nml_in, '/NAM_WT/')

            CALL check_namelist(log_io, error_code)
         else
            write(log_io,*)
     $           'SETUP_WTFUNC_OBSORT: Namelist file "'//
     $           trim(cd_namelist_file)//'" not found'
            NMLFILE = trim(cd_namelist_file)//' <was not found>'

c--   Changed 25-Jun-1997 by Sami Saarinen
c**   Old:
c            CWTLABEL  = 'Default weighting function'
c            NWTMETHOD = 0
c            NWTPARAM  = 0
c            NWT       = 0
c            NWTELEMS  = NWT * NWTPARAM
c            WTSCALING = 1.0D0
c            WTLIST(:) = 0
c            NWT1      = 0
c            NWT2      = 0
c**   New:
            CALL init_common(log_io, 'WT')
c--   End of change

            error_code = 0
         endif

         if (error_code /= 0) then
            write(log_io,*)
     $           'WTFUNC_OBSORT: There were '//
     $           ' problems with the namelist'
            goto 9999
         endif
      endif

      NWTELEMS = max(0,min(NWT * NWTPARAM,MAXWT))
         
      CALL wtfunc(log_io,
     $     CWTLABEL, NWTMETHOD, 
     $     NWTPARAM, NWT,
     $     WTLIST, NWTELEMS,
     $     WTSCALING,
     $     error_code)

 9999 continue

      kerror_code = error_code

      END SUBROUTINE wtfunc_obsort


