      SUBROUTINE wtfunc_obsort(
     $     klog_io, cd_namelist_file, kerror_code)

      USE PARCONST , ONLY : MAXWT
      USE YOMPARALLEL, ONLY : NPROCA   ,NPROCB   ,MAX_MSGLEN,MAX_MSGLAG,
     &            NTREE    ,LBARRIER ,LMERGE
      USE YOMSTDIN
      USE YOMWT    , ONLY : CWTLABEL ,NWTMETHOD,NWTPARAM ,NWT      ,
     &            WTSCALING,WTLIST   ,NWTELEMS
      USE distio   , only : get_next_unit, dist_inquire
      USE yomvirt  , only : vnprocA, vnprocB, forced_virtual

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

c        inquire(file=cd_namelist_file, exist=LL_file_exist)
         call dist_inquire(file=cd_namelist_file, exist=LL_file_exist)

         if (LL_file_exist) then
            NMLFILE = cd_namelist_file
            CALL get_next_unit(nml_in)

            if (nml_in < 0) then
               error_code = -1
               NMLFILE = trim(cd_namelist_file)//
     $              ': <no free Fortran I/O-units were available>'
            endif

            CALL read_namelist(log_io, nml_in, '/NAM_WT/')

            CALL check_namelist(log_io, error_code)
         else
            write(log_io,*)
     $           'SETUP_WTFUNC_OBSORT: Namelist file "'//
     $           trim(cd_namelist_file)//'" not found'
            NMLFILE = trim(cd_namelist_file)//' <was not found>'

            CALL init_common(log_io, 'WT')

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


