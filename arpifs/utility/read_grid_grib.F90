SUBROUTINE READ_GRID_GRIB(cfile,kfld,pgrid)

!     Purpose.
!     --------
!     Read grid point fields on one processor and distribute it.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original : 12-02-01
! ----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0, ONLY : NPROC
USE YOMLUN, ONLY : NULERR, nulout
USE YOMMP , ONLY : MYPROC
USE YOMDIM, ONLY : NPROMA, NGPBLKS, NFLEVG
USE YOMGEM, ONLY : NGPTOTG
USE YOMMSC, ONLY : nintlen
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS
USE GRIB_HEADER_DEF

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: kfld
REAL_B,INTENT(OUT) :: pgrid(nproma,kfld,ngpblks)
CHARACTER(LEN=*), INTENT(IN) :: cfile

INTEGER_M :: ii,jb,jj,jf,ioproc,iunit,ierr,iword,ibyte,ilen
REAL_B :: zbuf(nproma*ngpblks)
REAL_B,ALLOCATABLE :: zgrid(:)
INTEGER_M, ALLOCATABLE :: igrib(:)
TYPE(grib_header) :: gribh

! ----------------------------------------------------------------------

WRITE(nulout,*)'READ_GRID_GRIB: reading file ',cfile

ioproc=1
IF (MYPROC==ioproc) THEN
  ALLOCATE(zgrid(NGPTOTG))
  ALLOCATE(igrib(NGPTOTG))
  CALL allocate_grib_header(gribh)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,0)
  CALL PBOPEN(iunit,cfile,'r',ierr)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,1)
  IF(ierr /= 0) THEN
    WRITE(nulerr,*)'READ_GRID_GRIB: PBOPEN returned error code',ierr
    CALL ABOR1('READ_GRID_GRIB: error in PBOPEN')
  ENDIF
ENDIF

DO jf=1,kfld
  zbuf=_ZERO_
  IF (MYPROC==ioproc) THEN
    ibyte=nintlen*NGPTOTG
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1755,0)
    CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1755,1)
    IF(ierr /= 0) THEN
      WRITE(nulerr,*)'READ_GRID_GRIB: PBGRIB returned error code',ierr
      WRITE(nulerr,*)'READ_GRID_GRIB: file,jf,kfld=',cfile,jf,kfld
      CALL ABOR1('READ_GRID_GRIB: error in PBGRIB')
    ENDIF

    ilen = ilen/nintlen
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,0)
    CALL GRIBEX(gribh%nsec0,gribh%nsec1,gribh%nsec2gg, &
              & gribh%rsec2,gribh%nsec3,gribh%rsec3,gribh%nsec4gg, &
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
  CALL deallocate_grib_header(gribh)
ENDIF

RETURN
END SUBROUTINE READ_GRID_GRIB
