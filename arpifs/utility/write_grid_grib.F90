SUBROUTINE WRITE_GRID_GRIB(cfile,grib_head,ktype,k3d,k2d,pgrid,ldcubic)

!     Purpose.
!     --------
!     Gather grid point fields on one processor
!     and write it out in GRIB file.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original : 31-01-01
! ----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0, ONLY : NPROC
USE YOMLUN, ONLY : NULERR, NULOUT
USE YOMMP , ONLY : MYPROC
USE YOMDIM, ONLY : NPROMA, NGPBLKS, NDGLG, NFLEVG
USE YOMGEM, ONLY : NGPTOTG
USE YOMMSC, ONLY : NINTLEN
USE MPL_MODULE
USE GRIB_HEADER_DEF

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: k3d,k2d
REAL_B,INTENT(IN) :: pgrid(nproma,k3d*NFLEVG+k2d,ngpblks)
CHARACTER(LEN=*), INTENT(IN) :: cfile
TYPE(grib_header) :: grib_head
INTEGER_M,INTENT(IN) :: ktype(k3d+k2d)
LOGICAL,INTENT(IN) :: ldcubic

INTEGER_M :: ii,jb,jj,jf,jl,ioproc,iunit,ierr,iword,ifld
INTEGER_M :: jsec4(42),ilats,ilons(NDGLG),igpout
REAL_B :: zbuf(nproma*ngpblks),zlats(NDGLG)
LOGICAL :: linterp
REAL_B,ALLOCATABLE,TARGET :: zgrid(:),zlowres(:)
INTEGER_M, ALLOCATABLE :: igrib(:)
REAL_B, POINTER :: zout(:)

! ----------------------------------------------------------------------

ioproc=1
IF (MYPROC==ioproc) THEN
  CALL grid_from_grib(grib_head,ilats,ilons,zlats,igpout,ndglg)
!-----------------------------------------------------------!
! There should be a test in case the two grids are the same !
! set linterp to false in that case.                        !
! This test is a little crude...                            !
!-----------------------------------------------------------!
  linterp=(NGPTOTG/=igpout)
  ALLOCATE(zgrid(NGPTOTG))
  IF (linterp) THEN
    IF (ldcubic) THEN
      write(nulout,*)'WRITE_GRID_GRIB doing cubic interpolation'
    ELSE
      write(nulout,*)'WRITE_GRID_GRIB doing linear interpolation'
    ENDIF
    ALLOCATE(zlowres(igpout))
    zout => zlowres
  ELSE
    zout => zgrid
  ENDIF
  ALLOCATE(igrib(igpout))
  jsec4(1)=igpout
  jsec4(2)=16
  jsec4(3:42)=0
  CALL PBOPEN(iunit,cfile,'w',ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*)'WRITE_GRID_GRIB: PBOPEN error code ',ierr
    CALL ABOR1('WRITE_GRID_GRIB: error opening grib file')
  ENDIF
ENDIF

ifld=0
DO jf=1,k3d
DO jl=1,NFLEVG
  ifld=ifld+1
  ii=0
  DO jb=1,ngpblks
    DO jj=1,nproma
      ii=ii+1
      zbuf(ii)=pgrid(jj,ifld,jb)
    ENDDO
  ENDDO

  CALL OSNDGPF(zbuf,ioproc)

  IF (MYPROC==ioproc) THEN
    CALL ORCVGPF(zgrid,zbuf)

    IF (linterp) THEN
      IF (ldcubic) THEN
        CALL grid_bicubic (ilats,ilons,zlats,zgrid,igpout,zlowres)
      ELSE
        CALL grid_bilinear(ilats,ilons,zlats,zgrid,igpout,zlowres)
      ENDIF
    ENDIF

    grib_head%nsec1(6)=ktype(jf)
    grib_head%nsec1(8)=jl
    grib_head%nsec1(9)=jl
    CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2gg, &
              & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
              & jsec4,zout,igpout,igrib,igpout,iword,'C',ierr)
    IF (ierr /= 0) THEN
      write(nulerr,*)'WRITE_GRID_GRIB: GRIBEX error code ',ierr
      CALL ABOR1('WRITE_GRID_GRIB: error in GRIBEX')
    ENDIF

    CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
    IF (ierr < 0) THEN
      write(nulerr,*)'WRITE_GRID_GRIB: PBWRITE error code ',ierr
      CALL ABOR1('WRITE_GRID_GRIB: PBWRITE failed')
    ENDIF
  ENDIF

  IF (NPROC>1) CALL MPL_BARRIER(CDSTRING='WRITE_GRID_GRIB:')
ENDDO
ENDDO

DO jf=1,k2d
  ifld=ifld+1
  ii=0
  DO jb=1,ngpblks
    DO jj=1,nproma
      ii=ii+1
      zbuf(ii)=pgrid(jj,ifld,jb)
    ENDDO
  ENDDO

  CALL OSNDGPF(zbuf,ioproc)

  IF (MYPROC==ioproc) THEN
    CALL ORCVGPF(zgrid,zbuf)

    IF (linterp) THEN
      CALL grid_bilinear(ilats,ilons,zlats,zgrid,igpout,zlowres)
    ENDIF

    grib_head%nsec1(6)=ktype(k3d+jf)
    grib_head%nsec1(8)=NFLEVG
    grib_head%nsec1(9)=NFLEVG
    CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2gg, &
              & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
              & jsec4,zout,igpout,igrib,igpout,iword,'C',ierr)
    IF (ierr /= 0) THEN
      write(nulerr,*)'WRITE_GRID_GRIB: GRIBEX error code ',ierr
      CALL ABOR1('WRITE_GRID_GRIB: error in GRIBEX')
    ENDIF

    CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
    IF (ierr < 0) THEN
      write(nulerr,*)'WRITE_GRID_GRIB: PBWRITE error code ',ierr
      CALL ABOR1('WRITE_GRID_GRIB: PBWRITE failed')
    ENDIF
  ENDIF

  IF (NPROC>1) CALL MPL_BARRIER(CDSTRING='WRITE_GRID_GRIB:')
ENDDO

IF (MYPROC==ioproc) THEN
  CALL PBCLOSE(iunit,ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*)'WRITE_GRID_GRIB: PBCLOSE error code ',ierr
    CALL ABOR1('WRITE_GRID_GRIB: error closing grib file')
  ENDIF
  DEALLOCATE(igrib)
  NULLIFY(zout)
  DEALLOCATE(zgrid)
  IF (ALLOCATED(zlowres)) DEALLOCATE(zlowres)
ENDIF

RETURN
END SUBROUTINE WRITE_GRID_GRIB
