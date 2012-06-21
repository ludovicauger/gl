SUBROUTINE WRITE_GRID_GRIB(CD_CFILE,YD_GRIB_HEAD,ktype,k3d,k2d,pgrid,ldcubic)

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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

INTEGER(KIND=JPIM),INTENT(IN)    :: K3D 
INTEGER(KIND=JPIM),INTENT(IN)    :: K2D 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CD_CFILE 
TYPE(GRIB_HEADER)                :: YD_GRIB_HEAD ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE(K3D+K2D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRID(NPROMA,K3D*NFLEVG+K2D,NGPBLKS) 
LOGICAL           ,INTENT(IN)    :: LDCUBIC 
INTEGER(KIND=JPIM) :: ii,jb,jj,jf,jl,ioproc,iunit,ierr,iword,ifld
INTEGER(KIND=JPIM) :: ilats,ilons(NDGLG),igpout
REAL(KIND=JPRB) :: zbuf(nproma*ngpblks),zlats(NDGLG),zzz(1)
LOGICAL :: LL_LINTERP
REAL(KIND=JPRB),TARGET :: zgrid(NGPTOTG)
REAL(KIND=JPRB),ALLOCATABLE,TARGET :: zlowres(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: isec2gg(:)
REAL(KIND=JPRB), POINTER :: zout(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "pregrbenc.h"
END INTERFACE

#include "abor1.intfb.h"
#include "gathergpf.intfb.h"
#include "grid_bicubic.intfb.h"
#include "grid_bilinear.intfb.h"
#include "grid_from_grib.intfb.h"

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_GRIB',0,ZHOOK_HANDLE)
ioproc=1
IF (MYPROC==ioproc) THEN
  CALL grid_from_grib(YD_GRIB_HEAD,ilats,ilons,zlats,igpout,ndglg)
!-----------------------------------------------------------!
! To be cleaner, the definition of the grid should be       !
! passed as an argument, not a grid header.              YT !
!-----------------------------------------------------------!
! There should be a test in case the two grids are the same !
! set linterp to false in that case.                        !
! This test is a little crude...                         YT !
!-----------------------------------------------------------!
  LL_LINTERP=(NGPTOTG/=igpout)
  IF (LL_LINTERP) THEN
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
  CALL PBOPEN(iunit,CD_CFILE,'w',ierr)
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
      IF (LL_LINTERP) THEN
        IF (ldcubic) THEN
          CALL grid_bicubic (ilats,ilons,zlats,zgrid,igpout,zlowres)
        ELSE
          CALL grid_bilinear(ilats,ilons,zlats,zgrid,igpout,zlowres)
        ENDIF
      ENDIF
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1989,1)

      CALL PREGRBENC(ktype(jf),jl,'GG','ML', &
       & YD_GRIB_HEAD%nsec0,YD_GRIB_HEAD%nsec1,isec2gg, &
       & YD_GRIB_HEAD%nsec3,YD_GRIB_HEAD%nsec4gg, &
       & zzz,KPTS=igpout)  

      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
      CALL GRIBEX(YD_GRIB_HEAD%nsec0,YD_GRIB_HEAD%nsec1,YD_GRIB_HEAD%nsec2gg, &
       & YD_GRIB_HEAD%rsec2,YD_GRIB_HEAD%nsec3,YD_GRIB_HEAD%rsec3, &
       & YD_GRIB_HEAD%nsec4gg,zout,igpout,igrib,igpout,iword,'C',ierr)  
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
    IF (LL_LINTERP) THEN
      CALL grid_bilinear(ilats,ilons,zlats,zgrid,igpout,zlowres)
    ENDIF
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1989,1)

    CALL PREGRBENC(ktype(k3d+jf),1,'GG','SFC', &
     & YD_GRIB_HEAD%nsec0,YD_GRIB_HEAD%nsec1,isec2gg, &
     & YD_GRIB_HEAD%nsec3,YD_GRIB_HEAD%nsec4gg, &
     & zzz,KPTS=igpout)  

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
    CALL GRIBEX(YD_GRIB_HEAD%nsec0,YD_GRIB_HEAD%nsec1,YD_GRIB_HEAD%nsec2gg, &
     & YD_GRIB_HEAD%rsec2,YD_GRIB_HEAD%nsec3,YD_GRIB_HEAD%rsec3, &
     & YD_GRIB_HEAD%nsec4gg,zout,igpout,igrib,igpout,iword,'C',ierr)  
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

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_GRID_GRIB
