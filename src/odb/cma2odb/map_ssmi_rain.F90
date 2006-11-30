SUBROUTINE map_ssmi_rain(klog_io, khandle, kpools, kmypools)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE ODB_MODULE
USE YOMTVRAD, ONLY : MSENSOR_SSMI
USE YOMVNMB, ONLY : NVNUMB

implicit none
INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

INTEGER(KIND=JPIM), intent(in) :: klog_io, khandle
INTEGER(KIND=JPIM), intent(in) :: kpools, kmypools(kpools)

INTEGER(KIND=JPIM) :: jpool
INTEGER(KIND=JPIM) :: ipoolno, iversion, iret, info(0)
REAL(KIND=JPRB) :: zinfo(0)
logical ::  LLskip_hdr

REAL(KIND=JPRB), allocatable :: zssmi_body(:,:)
INTEGER(KIND=JPIM) :: irows_hdr, irows_body, ibodies_per_hdr
INTEGER(KIND=JPIM) :: icols_ssmi_body, itmp, ioffset, irows_desc
INTEGER(KIND=JPIM) :: jrows, imodlevno

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('MAP_SSMI_RAIN',0,ZHOOK_HANDLE)

if (ODBMP_myproc == 1) write(0,*)'MAP_SSMI_RAIN: Begin'

!== Select a working set containing SSM/I's (12,127,6) as written by the BUFR2ODB
!   Note: BUFR2ODB_SSMI has been modified to add extra model level body entries
!         up to $LEVELS for each (lat,lon,date,time)-spot

imodlevno = ODB_getval(khandle,'$modlevno')

POOL_LOOP: do jpool=1,kpools
  CALL cleanup()

  ipoolno = kmypools(jpool)

!-- Check if @DESC table has > 0 length : if true, then SSM/I in this pool has already been updated
  iret = ODB_getsize(khandle, '@desc', irows_desc, itmp, poolno=ipoolno)
  if (irows_desc > 0) cycle POOL_LOOP
  
  LLskip_hdr = .FALSE.
  iversion = 0
  CALL getdb('MAP_SSMI_RAIN',iversion,iret,&
            & info,size(info),zinfo,size(zinfo),&
            & MDIDB, MDIDB, ipoolno, MDIDB, MDIDB, MSENSOR_SSMI)

  LLskip_hdr = (iret == 0)
  if (LLskip_hdr) goto 9999 ! Obs. in triplet (12,127,6) not found
   
  if (ODBMP_myproc == 1) &
      & write(0,*)'MAP_SSMI_RAIN: Pool# and # of header-entries : ',ipoolno,iret

  irows_hdr  = NROWS_ROBHDR
  irows_body = NROWS_ROBODY
  ibodies_per_hdr = irows_body/irows_hdr

  if (mod(irows_body,irows_hdr) /= 0) then
    write(0,*)'***Error in MAP_SSMI_RAIN: mod(irows_body,irows_hdr) not equal to zero'
    write(0,*)'   irows_hdr, irows_body, ibodies_per_hdr=',&
             &    irows_hdr, irows_body, ibodies_per_hdr
    CALL abortdb('MAP_SSMI_RAIN','mod(irows_body,irows_hdr) not equal to zero',mod(irows_body,irows_hdr))
  endif

  if (ODBMP_myproc == 1) &
      & write(0,*)'MAP_SSMI_RAIN: irows_hdr, irows_body, ibodies_per_hdr=',&
      &                           irows_hdr, irows_body, ibodies_per_hdr

!-- Initialize model level @body entries

  do jrows=1,irows_body
     if (ROBODY(jrows,MDBVNM) == 0) then ! uninitialized
        ROBODY(jrows,MDBVNM)  = NVNUMB(70)
        ROBODY(jrows,MDBVCO)  = imodlevno ! vertco_type => press@body is a model level number
     endif
  enddo

!-- Get the links right from @ssmi to @ssmi_body (soon to be created)

  ioffset = 0
  do jrows=1,irows_hdr
     ROBHDR(jrows,MLNK_SSMI2SSMI_BODY(1)) = ioffset         ! ssmi_body.offset
     ROBHDR(jrows,MLNK_SSMI2SSMI_BODY(2)) = ibodies_per_hdr ! ssmi_body.len
     ioffset = ioffset + ibodies_per_hdr
  enddo

 9999 continue
  CALL putdb('MAP_SSMI_RAIN',iversion,iret,&
            & info,size(info),zinfo,size(zinfo))

  if (LLskip_hdr) cycle POOL_LOOP ! No SSM/I,subtype=127 data => Skip the entire pool

!-- Create empty @ssmi_body that has correct lengths with respect to its @body-elements
      
  iret = ODB_remove(khandle, '@ssmi_body', poolno=ipoolno)
  if (irows_body > 0) then
     iret = ODB_getsize(khandle, '@ssmi_body', itmp, icols_ssmi_body, poolno=ipoolno)
     itmp = ODB_lda(irows_body)
     allocate(zssmi_body(itmp,0:icols_ssmi_body))
     zssmi_body(:,1:) = -abs(MDIDB)
     iret = ODB_put(khandle, '@ssmi_body', zssmi_body, irows_body, poolno=ipoolno)
     deallocate(zssmi_body)
  endif

enddo POOL_LOOP

CALL cleanup()

if (ODBMP_myproc == 1) write(0,*)'MAP_SSMI_RAIN: End'
IF (LHOOK) CALL DR_HOOK('MAP_SSMI_RAIN',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE cleanup()
implicit none
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MAP_SSMI_RAIN:CLEANUP',0,ZHOOK_HANDLE)
if (allocated(zssmi_body)) deallocate(zssmi_body)
irows_hdr = 0
irows_body = 0
ibodies_per_hdr = 0
icols_ssmi_body = 0
IF (LHOOK) CALL DR_HOOK('MAP_SSMI_RAIN:CLEANUP',1,ZHOOK_HANDLE)
END SUBROUTINE cleanup

END SUBROUTINE map_ssmi_rain
