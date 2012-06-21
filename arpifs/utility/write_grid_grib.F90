SUBROUTINE WRITE_GRID_GRIB(CDFILE,YDGRID,YDHEADER,LDCUBIC)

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
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        Y.Tremolet    07-Jun-2004 Use type gridpoint_field
! ----------------------------------------------------------------------

USE PARKIND1,ONLY : JPIM, JPRB
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE YOMLUN, ONLY : NULERR, NULOUT
USE YOMMP , ONLY : MYPROC
USE YOMDIM, ONLY : NDGLG
USE YOMMSC, ONLY : NINTLEN
USE GRIDPOINT_FIELDS
USE GRIB_HEADER_DEF

IMPLICIT NONE

CHARACTER(LEN=*), INTENT(IN)      :: CDFILE 
TYPE(GRIDPOINT_FIELD), INTENT(IN) :: YDGRID
TYPE(GRIB_HEADER), OPTIONAL, INTENT(IN) :: YDHEADER
LOGICAL, OPTIONAL, INTENT(IN) :: LDCUBIC 

INTEGER(KIND=JPIM) :: ii,jb,jj,jf,jl,ioproc,iunit,ierr,iword
INTEGER(KIND=JPIM) :: ilats,ilons(NDGLG),igpout,ilen
REAL(KIND=JPRB) :: zlats(NDGLG),zzz(1)
LOGICAL :: LLINTERP, llcubic
REAL(KIND=JPRB), ALLOCATABLE :: zlocal(:), zlowres(:), zgrid(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:), isec2gg(:)
TYPE(GRIB_HEADER) :: YLHEADER
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "gathergpf.intfb.h"
#include "grid_bicubic.intfb.h"
#include "grid_bilinear.intfb.h"
#include "grid_from_grib.intfb.h"
#include "pregrbenc.intfb.h"

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_GRIB',0,ZHOOK_HANDLE)

llcubic=.true.
IF (PRESENT(LDCUBIC)) LLCUBIC=LDCUBIC

ioproc=1
IF (MYPROC==ioproc) THEN
  IF (PRESENT(YDHEADER)) THEN
    CALL grid_from_grib(YDHEADER,ilats,ilons,zlats,igpout,ndglg)
    LLINTERP=(YDGRID%NGPTOTG/=igpout)
    IF (LLINTERP) THEN
      IF (llcubic) THEN
        write(nulout,*)'WRITE_GRID_GRIB doing cubic interpolation'
      ENDIF
      ALLOCATE(zlowres(igpout))
!     Other parts of header set by PREGRBENC
      ALLOCATE(isec2gg(SIZE(YDHEADER%NSEC2GG)))
      isec2gg=YDHEADER%nsec2gg
    ENDIF
  ELSE
    llinterp=.false.
    igpout=YDGRID%NGPTOTG
  ENDIF

  ALLOCATE(igrib(igpout))
  CALL ALLOCATE_GRIB_HEADER(YLHEADER)

  CALL GSTATS(1721,0)
  CALL PBOPEN(iunit,CDFILE,'w',ierr)
  CALL GSTATS(1721,1)
  IF (ierr /= 0) THEN
    write(nulerr,*)'WRITE_GRID_GRIB: PBOPEN error code ',ierr
    CALL ABOR1('WRITE_GRID_GRIB: error opening grib file')
  ENDIF
ENDIF

IF (YDGRID%NG3D>0) THEN
  ALLOCATE(zlocal(YDGRID%NGPTOT*YDGRID%NFLEVG))
  ALLOCATE(zgrid(YDGRID%NGPTOTG,YDGRID%NFLEVG))
ENDIF

DO jf=1,YDGRID%NG3D
  CALL GSTATS(1946,0)
  ii=0
  DO jl=1,YDGRID%NFLEVG
    DO jb=1,YDGRID%NGPBLKS
      ilen=MIN(YDGRID%NPROMA, YDGRID%NGPTOT-(jb-1)*YDGRID%NPROMA)
      DO jj=1,ilen
        ii=ii+1
        zlocal(ii)=YDGRID%GP3D(jj,jl,jf,jb)
      ENDDO
    ENDDO
  ENDDO
  CALL GSTATS(1946,1)

  CALL GATHERGPF(zlocal,zgrid,YDGRID%NFLEVG,ioproc)

  IF (MYPROC==ioproc) THEN
    DO jl=1,YDGRID%NFLEVG
      CALL PREGRBENC(YDGRID%NGRIB(jf),jl,'GG','ML', &
       & YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
       & YLHEADER%nsec3,YLHEADER%nsec4gg, &
       & zzz,KPTS=igpout)

      IF (LLINTERP) THEN
        IF (llcubic) THEN
          CALL grid_bicubic (ilats,ilons,zlats,zgrid(:,jl),igpout,zlowres)
        ELSE
          CALL grid_bilinear(ilats,ilons,zlats,zgrid(:,jl),igpout,zlowres)
        ENDIF

        CALL GSTATS(1704,0)
        CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,isec2gg, &
         & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3, &
         & YLHEADER%nsec4gg,zlowres,igpout,igrib,igpout,iword,'C',ierr)  
        CALL GSTATS(1704,1)
      ELSE
        CALL GSTATS(1704,0)
        CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
         & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3, &
         & YLHEADER%nsec4gg,zgrid(:,jl),igpout,igrib,igpout,iword,'C',ierr)  
        CALL GSTATS(1704,1)
      ENDIF
      IF (ierr /= 0) THEN
        write(nulerr,*)'WRITE_GRID_GRIB: GRIBEX error code ',ierr
        CALL ABOR1('WRITE_GRID_GRIB: error in GRIBEX')
      ENDIF

      CALL GSTATS(1745,0)
      CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
      CALL GSTATS(1745,1)
      IF (ierr < 0) THEN
        write(nulerr,*)'WRITE_GRID_GRIB: PBWRITE error code ',ierr
        CALL ABOR1('WRITE_GRID_GRIB: PBWRITE failed')
      ENDIF
    ENDDO
  ENDIF
ENDDO

IF (ALLOCATED(zlocal)) DEALLOCATE(zlocal)
IF (ALLOCATED(zgrid)) DEALLOCATE(zgrid)

IF (YDGRID%NG2D>0) THEN
  ALLOCATE(zlocal(YDGRID%NGPTOT*YDGRID%NG2D))
  ALLOCATE(zgrid(YDGRID%NGPTOTG,YDGRID%NG2D))

  CALL GSTATS(1946,0)
  ii=0
  DO jf=1,YDGRID%NG2D
    DO jb=1,YDGRID%NGPBLKS
      ilen=MIN(YDGRID%NPROMA, YDGRID%NGPTOT-(jb-1)*YDGRID%NPROMA)
      DO jj=1,ilen
        ii=ii+1
        zlocal(ii)=YDGRID%GP2D(jj,jf,jb)
      ENDDO
    ENDDO
  ENDDO
  CALL GSTATS(1946,1)

  CALL GATHERGPF(zlocal,zgrid,YDGRID%NG2D,ioproc)

  IF (MYPROC==ioproc) THEN
    DO jf=1,YDGRID%NG2D
      CALL PREGRBENC(YDGRID%NGRIB(YDGRID%NG3D+jf),1,'GG','SFC', &
       & YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
       & YLHEADER%nsec3,YLHEADER%nsec4gg, &
       & zzz,KPTS=igpout)  

      IF (LLINTERP) THEN
        CALL grid_bilinear(ilats,ilons,zlats,zgrid(:,jf),igpout,zlowres)

        CALL GSTATS(1704,0)
        CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,isec2gg, &
         & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3, &
         & YLHEADER%nsec4gg,zlowres,igpout,igrib,igpout,iword,'C',ierr)  
        CALL GSTATS(1704,1)
      ELSE
        CALL GSTATS(1704,0)
        CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
         & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3, &
         & YLHEADER%nsec4gg,zgrid(:,jf),igpout,igrib,igpout,iword,'C',ierr)  
        CALL GSTATS(1704,1)
      ENDIF

      IF (ierr /= 0) THEN
        write(nulerr,*)'WRITE_GRID_GRIB: GRIBEX error code ',ierr
        CALL ABOR1('WRITE_GRID_GRIB: error in GRIBEX')
      ENDIF

      CALL GSTATS(1745,0)
      CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
      CALL GSTATS(1745,1)
      IF (ierr < 0) THEN
        write(nulerr,*)'WRITE_GRID_GRIB: PBWRITE error code ',ierr
        CALL ABOR1('WRITE_GRID_GRIB: PBWRITE failed')
      ENDIF
    ENDDO
  ENDIF

  DEALLOCATE(zlocal)
  DEALLOCATE(zgrid)
ENDIF

IF (MYPROC==ioproc) THEN
  CALL PBCLOSE(iunit,ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*)'WRITE_GRID_GRIB: PBCLOSE error code ',ierr
    CALL ABOR1('WRITE_GRID_GRIB: error closing grib file')
  ENDIF
  DEALLOCATE(igrib)
  IF (ALLOCATED(zlowres)) DEALLOCATE(zlowres)
  IF (ALLOCATED(isec2gg)) DEALLOCATE(isec2gg)
  CALL DEALLOCATE_GRIB_HEADER(YLHEADER)
ENDIF

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_GRID_GRIB
