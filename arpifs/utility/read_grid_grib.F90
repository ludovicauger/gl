SUBROUTINE READ_GRID_GRIB(CD_CFILE,kfld,pgrid)

!     Purpose.
!     --------
!     Read grid point fields on one processor and distribute it.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original : 12-02-01
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0, ONLY : NPROC
USE YOMLUN, ONLY : NULERR, nulout
USE YOMMP , ONLY : MYPROC
USE YOMDIM, ONLY : NPROMA, NGPBLKS
USE YOMGEM, ONLY : NGPTOTG
USE YOMMSC, ONLY : nintlen
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS
USE GRIB_HEADER_DEF

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CD_CFILE 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGRID(NPROMA,KFLD,NGPBLKS) 
INTEGER(KIND=JPIM) :: ii,jb,jj,jf,ioproc,iunit,ierr,iword,ibyte,ilen
REAL(KIND=JPRB) :: zbuf(nproma*ngpblks)
REAL(KIND=JPRB),ALLOCATABLE :: zgrid(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
TYPE(grib_header) :: YL_GRIBH
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ircvgpf.intfb.h"
#include "isndgpf.intfb.h"

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READ_GRID_GRIB',0,ZHOOK_HANDLE)
WRITE(nulout,*)'READ_GRID_GRIB: reading file ',CD_CFILE

ioproc=1
IF (MYPROC==ioproc) THEN
  ALLOCATE(zgrid(NGPTOTG))
  ALLOCATE(igrib(NGPTOTG))
  CALL allocate_grib_header(YL_GRIBH)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,0)
  CALL PBOPEN(iunit,CD_CFILE,'r',ierr)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,1)
  IF(ierr /= 0) THEN
    WRITE(nulerr,*)'READ_GRID_GRIB: PBOPEN returned error code',ierr
    CALL ABOR1('READ_GRID_GRIB: error in PBOPEN')
  ENDIF
ENDIF

DO jf=1,kfld
  zbuf=0.0_JPRB
  IF (MYPROC==ioproc) THEN
    ibyte=nintlen*NGPTOTG
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1755,0)
    CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1755,1)
    IF(ierr /= 0) THEN
      WRITE(nulerr,*)'READ_GRID_GRIB: PBGRIB returned error code',ierr
      WRITE(nulerr,*)'READ_GRID_GRIB: file,jf,kfld=',CD_CFILE,jf,kfld
      CALL ABOR1('READ_GRID_GRIB: error in PBGRIB')
    ENDIF

    ilen = ilen/nintlen
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,0)
    CALL GRIBEX(YL_GRIBH%nsec0,YL_GRIBH%nsec1,YL_GRIBH%nsec2gg, &
     & YL_GRIBH%rsec2,YL_GRIBH%nsec3,YL_GRIBH%rsec3,YL_GRIBH%nsec4gg, &
     & zgrid,NGPTOTG,igrib,ilen,iword,'D',ierr)  
    IF (ierr /= 0) THEN
      write(nulerr,*) 'READ_GRID_GRIB: GRIBEX returned error code ',ierr
      CALL ABOR1 ('READ_GRID_GRIB: error in GRIBEX')
    ENDIF

    CALL ISNDGPF(zgrid,zbuf)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,1)
  ENDIF

  IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,0)
  CALL IRCVGPF(zbuf,zgrid,ioproc)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,1)

  ii=0
  DO jb=1,ngpblks
    DO jj=1,nproma
      ii=ii+1
      pgrid(jj,jf,jb)=zbuf(ii)
    ENDDO
  ENDDO

  IF (NPROC>1) THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(717,0)
    CALL MPL_BARRIER(CDSTRING='READ_GRID_GRIB:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(717,1)
  ENDIF
ENDDO

IF (MYPROC==ioproc) THEN
  DEALLOCATE(igrib)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1756,0)
  CALL PBCLOSE(iunit,ierr)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1756,1)
  IF (ierr /= 0) THEN
    write(nulerr,*) 'READ_GRID_GRIB: PBCLOSE returned error code ',ierr
    CALL ABOR1 ('READ_GRID_GRIB: error in PBCLOSE')
  ENDIF
  DEALLOCATE(zgrid)
  CALL deallocate_grib_header(YL_GRIBH)
ENDIF

IF (LHOOK) CALL DR_HOOK('READ_GRID_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE READ_GRID_GRIB
