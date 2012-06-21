SUBROUTINE WRITE_GRID_TRAJ(CDFILE,YDGRID,YDHEADER,KTYPE_INTERP,LDNEW)

!     Purpose.
!     --------
!     Gather grid point fields and write them out to GRIB file.

!     Arguments (all input)
!     ---------------------
!       CDFILE       : Filename
!       YDGRID       : Grid point fields to write
!       YDHEADER     : GRIB header for output
!       KTYPE_INTERP : Interpolation type
!                      1 - bilinear
!                      2 - bicubic
!                      3 - for Elias
!       LDNEW        : true : write to new file
!                      false: append to existing file

!     Author.
!     -------
!       L. Isaksen and Y. Tremolet

!     Modifications.
!     --------------
!       Original : 09-Jun-2004
! ----------------------------------------------------------------------

USE PARKIND1,ONLY: JPIM, JPRB
USE YOMHOOK ,ONLY: LHOOK, DR_HOOK
USE YOMCT0, ONLY : NPROC
USE YOMLUN, ONLY : NULERR, NULOUT
USE YOMMP , ONLY : MYPROC
USE YOMDIM, ONLY : NDGLG
USE YOMMSC, ONLY : NINTLEN
USE MPL_MODULE, ONLY : MPL_BARRIER
USE YOMGSTATS, ONLY : LSYNCSTATS
USE GRIDPOINT_FIELDS
USE GRIB_HEADER_DEF

IMPLICIT NONE

CHARACTER(LEN=*)  ,INTENT(IN)     :: CDFILE 
TYPE(GRIDPOINT_FIELD), INTENT(IN) :: YDGRID
TYPE(GRIB_HEADER) , INTENT(IN) :: YDHEADER
INTEGER(KIND=JPIM), INTENT(IN) :: KTYPE_INTERP
LOGICAL, INTENT(IN) :: LDNEW

INTEGER(KIND=JPIM) :: ii,jb,jj,jf,iunit,ierr,iword,ilev,jlev,ioproc
INTEGER(KIND=JPIM) :: ilats,ilons(NDGLG),igpout,ioff
REAL(KIND=JPRB) :: zlats(NDGLG),zzz(1)
LOGICAL :: LLINTERP
REAL(KIND=JPRB), ALLOCATABLE :: zlocal3(:),zlocal2(:)
REAL(KIND=JPRB), ALLOCATABLE :: zgrid3(:,:),zgrid2(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: zlowres(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: isec2gg(:)
TYPE(GRIB_HEADER) :: YLHEADER
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=128) :: CLFILELEV
CHARACTER(LEN=3) :: CLEV
CHARACTER(LEN=1) :: CLMODE

#include "abor1.intfb.h"
#include "gathergpf.intfb.h"
#include "grid_bicubic.intfb.h"
#include "grid_bilinear.intfb.h"
#include "grid_from_grib.intfb.h"
#include "pregrbenc.intfb.h"

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_TRAJ',0,ZHOOK_HANDLE)

IF (ldnew) THEN
  CLMODE='w'
ELSE
  CLMODE='a'
ENDIF

CALL grid_from_grib(YDHEADER,ilats,ilons,zlats,igpout,ndglg)

LLINTERP=(YDGRID%NGPTOTG/=igpout)
IF (LLINTERP) THEN
  SELECT CASE (ktype_interp)
  CASE(1)
    write(nulout,*)'WRITE_GRID_TRAJ: doing linear interpolation'
  CASE(2)
    write(nulout,*)'WRITE_GRID_TRAJ: doing cubic interpolation'
  CASE(3)
    write(nulout,*)'WRITE_GRID_TRAJ: will do Elias interpolation'
    CALL ABOR1('WRITE_GRID_TRAJ: will do Elias interpolation soon...')
  CASE DEFAULT
    CALL ABOR1('WRITE_GRID_TRAJ: unkown interpolation type')
  END SELECT

  ALLOCATE(zlowres(igpout))

! Other parts of header set by PREGRBENC
  ALLOCATE(isec2gg(SIZE(YDHEADER%NSEC2GG)))
  isec2gg=YDHEADER%nsec2gg
ENDIF

!-----------------------------------------------------------!
! To be cleaner, the definition of the grid should be       !
! passed as an argument, not a grid header.              YT !
!-----------------------------------------------------------!
! There should be a test in case the two grids are the same !
! set linterp to false in that case.                        !
! This test is a little crude...                         YT !
!-----------------------------------------------------------!

ALLOCATE(igrib(igpout))
CALL allocate_grib_header(YLHEADER)

IF (YDGRID%NG3D>0) THEN
  ALLOCATE(zlocal3(YDGRID%NGPTOT*YDGRID%NG3D))
  ALLOCATE(zgrid3(YDGRID%NGPTOTG,YDGRID%NG3D))
  DO jlev=1,YDGRID%NFLEVG
  
    ! Parallel io: The processors are responsible for all fields at one level 
    ! in a round-robin fashion
  
    ioproc=mod(jlev,NPROC)+1 

    if (ioproc == MYPROC) then
      WRITE(CLEV,'(I3.3)')JLEV
      clfilelev=CDFILE//'L'//CLEV
      write(nulerr,*) ' Processor ',myproc, 'writes ', clfilelev
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,0)
      CALL PBOPEN(IUNIT,CLFILELEV,CLMODE,IERR)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,1)
      IF (ierr /= 0) THEN
        write(nulerr,*)'WRITE_GRID_TRAJ: PBOPEN error code ',ierr
        CALL ABOR1('WRITE_GRID_TRAJ: error opening grib file')
      ENDIF
    ENDIF
  
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1946,0)
    DO jf=1,YDGRID%NG3D
      ii=0
      ioff=(jf-1)*YDGRID%NGPTOT
      DO jb=1,YDGRID%NGPBLKS
        DO jj=1,YDGRID%NPROMA
          ii=ii+1
          if (ii<=YDGRID%NGPTOT) zlocal3(ioff+ii)=YDGRID%GP3D(jj,jlev,jf,jb)
        ENDDO
      ENDDO
    ENDDO
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1946,1)
  
    write(nulerr,*) ' Processor ',myproc, 'before GATHERGPF ', ioproc
    CALL GATHERGPF(zlocal3,zgrid3,YDGRID%NG3D,ioproc)
    write(nulerr,*) ' Processor ',myproc, 'after GATHERGPF ', ioproc
  
    IF (MYPROC==ioproc) THEN
  
      DO jf=1,YDGRID%NG3D

        IF (LLINTERP) THEN
          SELECT CASE (ktype_interp)
          CASE(1)
            CALL grid_bilinear(ilats,ilons,zlats,zgrid3(:,jf),igpout,zlowres)
          CASE(2)
            CALL grid_bicubic (ilats,ilons,zlats,zgrid3(:,jf),igpout,zlowres)
          CASE(3)
            CALL ABOR1('WRITE_GRID_TRAJ: will do Elias interpolation soon...')
          END SELECT
        ENDIF

        CALL PREGRBENC(YDGRID%NGRIB(jf),jlev,'GG','ML', &
         & YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
         & YLHEADER%nsec3,YLHEADER%nsec4gg, &
         & zzz,KPTS=igpout)  
    
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
        IF (LLINTERP) THEN
          CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,isec2gg, &
           & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3, &
           & YLHEADER%nsec4gg,zlowres,igpout,igrib,igpout,iword,'C',ierr)  
        ELSE
          CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
           & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3, &
           & YLHEADER%nsec4gg,zgrid3(:,jf),igpout,igrib,igpout,iword,'C',ierr)  
        ENDIF
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,1)
        IF (ierr /= 0) THEN
          write(nulerr,*)'WRITE_GRID_TRAJ: GRIBEX error code ',ierr
          CALL ABOR1('WRITE_GRID_TRAJ: error in GRIBEX')
        ENDIF
    
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1745,0)
        CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1745,1)
        IF (ierr < 0) THEN
          write(nulerr,*)'WRITE_GRID_TRAJ: PBWRITE error code ',ierr
          CALL ABOR1('WRITE_GRID_TRAJ: PBWRITE failed')
        ENDIF
      ENDDO
  
    ENDIF
    
    IF (NPROC>1) THEN
      IF (.NOT.LSYNCSTATS) CALL GSTATS(719,0)
      CALL MPL_BARRIER(CDSTRING='WRITE_GRID_TRAJ:')
      IF (.NOT.LSYNCSTATS) CALL GSTATS(719,1)
    ENDIF
  
    IF (MYPROC==ioproc) THEN 
      CALL PBCLOSE(iunit,ierr)
      IF (ierr /= 0) THEN
        write(nulerr,*)'WRITE_GRID_TRAJ: PBCLOSE error code ',ierr
        CALL ABOR1('WRITE_GRID_TRAJ: error closing grib file')
      ENDIF
    ENDIF
  
  ENDDO
  DEALLOCATE(zlocal3)
  DEALLOCATE(zgrid3)
ENDIF

! Processor 1 handles the surface fields

IF (YDGRID%NG2D>0) THEN
  ALLOCATE(zlocal2(YDGRID%NGPTOT*YDGRID%NG2D))
  ALLOCATE(zgrid2(YDGRID%NGPTOTG,YDGRID%NG2D))
  ioproc=1
  IF (MYPROC==ioproc) THEN 
  
    IF (YDGRID%NG3D>0) THEN
      ILEV=0
      WRITE(CLEV,'(I3.3)')ILEV
      clfilelev=CDFILE//'L'//CLEV
    ELSE
      clfilelev=CDFILE
    ENDIF
    write(nulerr,*) ' Processor ',myproc, 'writes ', clfilelev
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,0)
    CALL PBOPEN(IUNIT,CLFILELEV,CLMODE,IERR)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,1)
    IF (ierr /= 0) THEN
      write(nulerr,*)'WRITE_GRID_TRAJ: PBOPEN error code ',ierr
      CALL ABOR1('WRITE_GRID_TRAJ: error opening grib file')
    ENDIF
  ENDIF
    
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1946,0)
  DO jf=1,YDGRID%NG2D
    ii=0
    ioff=(jf-1)*YDGRID%NGPTOT
    DO jb=1,YDGRID%NGPBLKS
      DO jj=1,YDGRID%NPROMA
        ii=ii+1
        if (ii<=YDGRID%NGPTOT) zlocal2(ioff+ii)=YDGRID%GP2D(jj,jf,jb)
      ENDDO
    ENDDO
  ENDDO
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1946,1)
  
  CALL GATHERGPF(zlocal2,zgrid2,YDGRID%NG2D,ioproc)
  
  IF (MYPROC==ioproc) THEN
  
    DO jf=1,YDGRID%NG2D
      IF (LLINTERP) THEN
        SELECT CASE (ktype_interp)
        CASE(1)
          CALL grid_bilinear(ilats,ilons,zlats,zgrid2(:,jf),igpout,zlowres)
        CASE(2) ! Cubic doesn't work for suface fields
          CALL grid_bilinear(ilats,ilons,zlats,zgrid2(:,jf),igpout,zlowres)
        CASE(3)
          CALL ABOR1('WRITE_GRID_TRAJ: will do Elias interpolation soon...')
        END SELECT
      ENDIF

      CALL PREGRBENC(YDGRID%NGRIB(YDGRID%NG3D+jf),1,'GG','SFC', &
       & YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
       & YLHEADER%nsec3,YLHEADER%nsec4gg, &
       & zzz,KPTS=igpout)  
    
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
      IF (LLINTERP) THEN
        CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,isec2gg, &
         & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3, &
         & YLHEADER%nsec4gg,zlowres,igpout,igrib,igpout,iword,'C',ierr)  
      ELSE
        CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
         & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3, &
         & YLHEADER%nsec4gg,zgrid2(:,jf),igpout,igrib,igpout,iword,'C',ierr)  
      ENDIF
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,1)
      IF (ierr /= 0) THEN
        write(nulerr,*)'WRITE_GRID_TRAJ: GRIBEX error code ',ierr
        CALL ABOR1('WRITE_GRID_TRAJ: error in GRIBEX')
      ENDIF
    
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1745,0)
      CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1745,1)
      IF (ierr < 0) THEN
        write(nulerr,*)'WRITE_GRID_TRAJ: PBWRITE error code ',ierr
        CALL ABOR1('WRITE_GRID_TRAJ: PBWRITE failed')
      ENDIF
    ENDDO
  
  ENDIF
    
  IF (NPROC>1) THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(719,0)
    CALL MPL_BARRIER(CDSTRING='WRITE_GRID_TRAJ:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(719,1)
  ENDIF
    
  IF (MYPROC==ioproc) THEN 
      CALL PBCLOSE(iunit,ierr)
      IF (ierr /= 0) THEN
        write(nulerr,*)'WRITE_GRID_TRAJ: PBCLOSE error code ',ierr
        CALL ABOR1('WRITE_GRID_TRAJ: error closing grib file')
      ENDIF
  ENDIF
  DEALLOCATE(zlocal2)
  DEALLOCATE(zgrid2)
ENDIF

IF (LLINTERP) THEN
  DEALLOCATE(zlowres)
  DEALLOCATE(isec2gg)
ENDIF
DEALLOCATE(igrib)
CALL deallocate_grib_header(YLHEADER)

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_TRAJ',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_GRID_TRAJ
