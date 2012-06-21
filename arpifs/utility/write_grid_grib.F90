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
USE YOMGRB, ONLY : NSEC2GG
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS
USE GRIB_HEADER_DEF

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: k3d,k2d
REAL_B,INTENT(IN) :: pgrid(nproma,k3d*NFLEVG+k2d,ngpblks)
CHARACTER(LEN=*), INTENT(IN) :: cfile
TYPE(grib_header) :: grib_head
INTEGER_M,INTENT(IN) :: ktype(k3d+k2d)
LOGICAL,INTENT(IN) :: ldcubic

INTEGER_M :: ii,jb,jj,jf,jl,ioproc,iunit,ierr,iword,ifld
INTEGER_M :: ilats,ilons(NDGLG),igpout
REAL_B :: zbuf(nproma*ngpblks),zlats(NDGLG),zzz(1)
LOGICAL :: linterp
REAL_B,TARGET :: zgrid(NGPTOTG)
REAL_B,ALLOCATABLE,TARGET :: zlowres(:)
INTEGER_M, ALLOCATABLE :: igrib(:)
INTEGER_M, ALLOCATABLE :: isec2gg(:)
REAL_B, POINTER :: zout(:)

INTERFACE
#include "pregrbenc.h"
END INTERFACE

! ----------------------------------------------------------------------

ioproc=1
IF (MYPROC==ioproc) THEN
  CALL grid_from_grib(grib_head,ilats,ilons,zlats,igpout,ndglg)
!-----------------------------------------------------------!
! To be cleaner, the definition of the grid should be       !
! passed as an argument, not a grid header.              YT !
!-----------------------------------------------------------!
! There should be a test in case the two grids are the same !
! set linterp to false in that case.                        !
! This test is a little crude...                         YT !
!-----------------------------------------------------------!
  linterp=(NGPTOTG/=igpout)
  IF (linterp) THEN
    IF (ldcubic) THEN
      write(nulout,*)'WRITE_GRID_GRIB doing cubic interpolation'
    ENDIF
    ALLOCATE(zlowres(igpout))
    zout => zlowres
  ELSE
    zout => zgrid
  ENDIF
  ALLOCATE(igrib(igpout))
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,0)
  CALL PBOPEN(iunit,cfile,'w',ierr)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,1)
  IF (ierr /= 0) THEN
    write(nulerr,*)'WRITE_GRID_GRIB: PBOPEN error code ',ierr
    CALL ABOR1('WRITE_GRID_GRIB: error opening grib file')
  ENDIF
  ALLOCATE(isec2gg(SIZE(NSEC2GG)))
ENDIF

ifld=0
DO jf=1,k3d
DO jl=1,NFLEVG
  ifld=ifld+1
  ii=0
  CALL GSTATS(1946,0)
  DO jb=1,ngpblks
    DO jj=1,nproma
      ii=ii+1
      zbuf(ii)=pgrid(jj,ifld,jb)
    ENDDO
  ENDDO
  CALL GSTATS(1946,1)

  CALL GATHERGPF(zbuf,zgrid,1,ioproc)

  IF (MYPROC==ioproc) THEN

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1989,0)
    IF (linterp) THEN
      IF (ldcubic) THEN
        CALL grid_bicubic (ilats,ilons,zlats,zgrid,igpout,zlowres)
      ELSE
        CALL grid_bilinear(ilats,ilons,zlats,zgrid,igpout,zlowres)
      ENDIF
    ENDIF
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1989,1)

    CALL PREGRBENC(ktype(jf),jl,'GG','ML', &
       & grib_head%nsec0,grib_head%nsec1,isec2gg, &
       & grib_head%nsec3,grib_head%nsec4gg, &
       & zzz,KPTS=igpout)

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
    CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2gg, &
              & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
              & grib_head%nsec4gg,zout,igpout,igrib,igpout,iword,'C',ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,1)
    IF (ierr /= 0) THEN
      write(nulerr,*)'WRITE_GRID_GRIB: GRIBEX error code ',ierr
      CALL ABOR1('WRITE_GRID_GRIB: error in GRIBEX')
    ENDIF

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1745,0)
    CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1745,1)
    IF (ierr < 0) THEN
      write(nulerr,*)'WRITE_GRID_GRIB: PBWRITE error code ',ierr
      CALL ABOR1('WRITE_GRID_GRIB: PBWRITE failed')
    ENDIF
  ENDIF

  IF (NPROC>1) THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(719,0)
    CALL MPL_BARRIER(CDSTRING='WRITE_GRID_GRIB:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(719,1)
  ENDIF
ENDDO
ENDDO

DO jf=1,k2d
  ifld=ifld+1
  ii=0
  CALL GSTATS(1946,0)
  DO jb=1,ngpblks
    DO jj=1,nproma
      ii=ii+1
      zbuf(ii)=pgrid(jj,ifld,jb)
    ENDDO
  ENDDO
  CALL GSTATS(1946,1)

  CALL GATHERGPF(zbuf,zgrid,1,ioproc)

  IF (MYPROC==ioproc) THEN

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1989,0)
    IF (linterp) THEN
      CALL grid_bilinear(ilats,ilons,zlats,zgrid,igpout,zlowres)
    ENDIF
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1989,1)

    CALL PREGRBENC(ktype(k3d+jf),1,'GG','SFC', &
       & grib_head%nsec0,grib_head%nsec1,isec2gg, &
       & grib_head%nsec3,grib_head%nsec4gg, &
       & zzz,KPTS=igpout)

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
    CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2gg, &
              & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
              & grib_head%nsec4gg,zout,igpout,igrib,igpout,iword,'C',ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,1)
    IF (ierr /= 0) THEN
      write(nulerr,*)'WRITE_GRID_GRIB: GRIBEX error code ',ierr
      CALL ABOR1('WRITE_GRID_GRIB: error in GRIBEX')
    ENDIF

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1745,0)
    CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1745,1)
    IF (ierr < 0) THEN
      write(nulerr,*)'WRITE_GRID_GRIB: PBWRITE error code ',ierr
      CALL ABOR1('WRITE_GRID_GRIB: PBWRITE failed')
    ENDIF
  ENDIF

  IF (NPROC>1) THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(719,0)
    CALL MPL_BARRIER(CDSTRING='WRITE_GRID_GRIB:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(719,1)
  ENDIF
ENDDO

IF (MYPROC==ioproc) THEN
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1726,0)
  CALL PBCLOSE(iunit,ierr)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1726,1)
  IF (ierr /= 0) THEN
    write(nulerr,*)'WRITE_GRID_GRIB: PBCLOSE error code ',ierr
    CALL ABOR1('WRITE_GRID_GRIB: error closing grib file')
  ENDIF
  DEALLOCATE(igrib)
  NULLIFY(zout)
  IF (ALLOCATED(zlowres)) DEALLOCATE(zlowres)
  DEALLOCATE(isec2gg)
ENDIF

RETURN
END SUBROUTINE WRITE_GRID_GRIB
