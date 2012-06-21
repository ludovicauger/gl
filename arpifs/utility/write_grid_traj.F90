SUBROUTINE WRITE_GRID_TRAJ(CDFILE,YDHEADER,KTYPE3D,KTYPE2D,K3D,K2D,&
                        & PGRID,PSPSP,KTYPE_INTERP,LDNEW)


!     Purpose.
!     --------
!     Gather grid point fields and write them out to GRIB file.

!     Arguments (all input)
!     ---------------------
!       CDFILE       : Filename
!       YDHEADER     : GRIB header for output
!       KTYPE3D      : List of 3D field variable GRIB definitions
!       KTYPE2D      : List of 2D field variable GRIB definitions
!       K3D          : Number of 3D field variables
!       K2D          : Number of 2D field variables
!       PGRID        : Grid point fields to write
!       PSPSP        : LnPs spectral field (required only if KTYPE_INTERP=3)
!       KTYPE_INTERP : Interpolation type
!                      1 - bilinear
!                      2 - bicubic
!                      3 - conserving bilinear/bicubic
!       LDNEW        : true : write to new file
!                      false: append to existing file

!     Author.
!     -------
!       L. Isaksen and Y. Tremolet

!     Modifications.
!     --------------
!       Original : 09-Jun-2004
!        L.Isaksen     18-Jan-2005 Introduce conserving interpolation
!        Y.Tremolet    18-Feb-2005 Split pre_grid_biconserv
!        Y.Tremolet    30-Mar-2005 PREGRBENC -> PRESET_GRIB_HEAD
! ----------------------------------------------------------------------

USE PARKIND1,ONLY: JPIM, JPRB
USE YOMHOOK ,ONLY: LHOOK, DR_HOOK
USE YOMCT0, ONLY : NPROC, NINTERPTRAJORDER, NINTERPTRAJLIMIT
USE YOMGEM, ONLY : VAH, VBH, VC, VDELB, NLOENG, NGPTOTG, NGPTOT
USE YOMLUN, ONLY : NULERR, NULOUT
USE YOMMP , ONLY : MYPROC
USE YOMDIM, ONLY : NDGLG, NFLEVG, NPROMA, NGPBLKS
USE YOMLEG, ONLY : RLATIG
USE YOMGRB, ONLY : NGRBV
USE YOMMSC, ONLY : NINTLEN
USE MPL_MODULE, ONLY : MPL_BARRIER
USE YOMGSTATS, ONLY : LSYNCSTATS
USE GRIB_HEADER_DEF

IMPLICIT NONE

CHARACTER(LEN=*)  ,INTENT(IN)    :: CDFILE 
TYPE(GRIB_HEADER) , INTENT(IN)   :: YDHEADER
INTEGER(KIND=JPIM),INTENT(IN)    :: K3D, K2D
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE3D(K3D),KTYPE2D(K2D)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRID(NPROMA,K3D*NFLEVG+K2D,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSP(:)
INTEGER(KIND=JPIM), INTENT(IN)   :: KTYPE_INTERP
LOGICAL, INTENT(IN)              :: LDNEW

INTEGER(KIND=JPIM) :: ii,jb,jj,jf,iunit,ierr,iword,ilev,jlev,ioproc
INTEGER(KIND=JPIM) :: ilats,ilons(NDGLG),igpout,ioff
REAL(KIND=JPRB) :: zlats(NDGLG)
LOGICAL :: LLINTERP, LLPARITY
REAL(KIND=JPRB), ALLOCATABLE :: zlocal3(:),zlocal2(:)
REAL(KIND=JPRB), ALLOCATABLE :: zgrid3(:,:),zgrid2(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: zlowres(:)
REAL(KIND=JPRB), ALLOCATABLE :: zdelpin(:,:), zdelpout(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: isec2gg(:)
TYPE(GRIB_HEADER) :: YLHEADER
CHARACTER(LEN=128) :: CLFILELEV
CHARACTER(LEN=3) :: CLEV
CHARACTER(LEN=1) :: CLMODE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "gathergpf.intfb.h"
#include "grid_bicubic.intfb.h"
#include "grid_bilinear.intfb.h"
#include "grid_biconserv.intfb.h"
#include "pre_grid_biconserv.intfb.h"
#include "grid_from_grib.intfb.h"
! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_TRAJ',0,ZHOOK_HANDLE)

IF (ldnew) THEN
  CLMODE='w'
ELSE
  CLMODE='a'
ENDIF

CALL grid_from_grib(YDHEADER,ilats,ilons,zlats,igpout,ndglg)

LLINTERP=(NGPTOTG /= igpout)
IF (LLINTERP) THEN
  SELECT CASE (ktype_interp)
  CASE(1)
    write(nulout,*)'WRITE_GRID_TRAJ: doing linear interpolation'
  CASE(2)
    write(nulout,*)'WRITE_GRID_TRAJ: doing cubic interpolation'
  CASE(3)
    write(nulout,*)'WRITE_GRID_TRAJ: doing conserving interpolation'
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

! Processor 1 handles the surface fields

IF (K2D > 0) THEN
  ALLOCATE(zlocal2(NGPTOT*K2D))
  ALLOCATE(zgrid2(NGPTOTG,K2D))
  ioproc=1
  IF (MYPROC==ioproc) THEN 
  
    IF (K3D>0) THEN
      ILEV=0
      WRITE(CLEV,'(I3.3)')ILEV
      clfilelev=CDFILE//'L'//CLEV
    ELSE
      clfilelev=CDFILE
    ENDIF
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,0)
    CALL PBOPEN(IUNIT,CLFILELEV,CLMODE,IERR)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,1)
    IF (ierr /= 0) THEN
      write(nulerr,*)'WRITE_GRID_TRAJ: PBOPEN error code ',ierr
      CALL ABOR1('WRITE_GRID_TRAJ: error opening grib file')
    ENDIF
  ENDIF
    
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1946,0)
  DO jf=1,K2D
    ii=0
    ioff=(jf-1)*NGPTOT
    DO jb=1,NGPBLKS
      DO jj=1,NPROMA
        ii=ii+1
        if (ii<=NGPTOT) zlocal2(ioff+ii)=pgrid(jj,k3d*NFLEVG+jf,jb)
      ENDDO
    ENDDO
  ENDDO
 
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1946,1)
  
  CALL GATHERGPF(zlocal2,zgrid2,K2D,ioproc)
  
  IF (MYPROC==ioproc) THEN
  
    DO jf=1,K2D
      IF (LLINTERP) THEN
        SELECT CASE (ktype_interp)
        CASE(1)
          CALL GRID_BILINEAR(NDGLG,NLOENG(1:NDGLG),RLATIG(1:NDGLG),&
           & NGPTOTG,ILATS,ILONS,ZLATS,IGPOUT,ZGRID2(:,JF),ZLOWRES)
        CASE(2) ! Cubic doesn't work for surface fields
          CALL grid_bilinear(NDGLG,NLOENG(1:NDGLG),RLATIG(1:NDGLG),&
           & NGPTOTG,ILATS,ILONS,ZLATS,IGPOUT,ZGRID2(:,JF),ZLOWRES)
        CASE(3)
          CALL GRID_BICONSERV(NDGLG,NLOENG(1:NDGLG),RLATIG(1:NDGLG),&
           & NGPTOTG,ILATS,ILONS,ZLATS,IGPOUT,ZGRID2(:,JF),&
           & ZLOWRES,NINTERPTRAJORDER,NINTERPTRAJLIMIT)
        END SELECT
      ENDIF

      CALL PRESET_GRIB_HEAD(YLHEADER,ktype2d(jf),1,'GG','SFC', &
                          & KPTS=igpout)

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

IF (K3D>0) THEN
  IF (LLINTERP .AND. KTYPE_INTERP==3) THEN
    ALLOCATE(ZDELPIN(NGPTOTG,NFLEVG))
    ALLOCATE(ZDELPOUT(igpout,NFLEVG))
    CALL PRE_GRID_BICONSERV(igpout,ILATS,ILONS,ZLATS,ZDELPIN,ZDELPOUT,PSPSP)
  ENDIF

  ALLOCATE(zlocal3(NGPTOT*K3D))
  ALLOCATE(zgrid3(NGPTOTG,K3D))
  zlocal3(:)=0.0
  DO jlev=1,NFLEVG
  
    ! Parallel io: The processors are responsible for all fields at one level 
    ! in a round-robin fashion
  
    ioproc=mod(jlev,NPROC)+1 

    if (ioproc == MYPROC) then
      WRITE(CLEV,'(I3.3)')JLEV
      clfilelev=CDFILE//'L'//CLEV
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,0)
      CALL PBOPEN(IUNIT,CLFILELEV,CLMODE,IERR)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1721,1)
      IF (ierr /= 0) THEN
        write(nulerr,*)'WRITE_GRID_TRAJ: PBOPEN error code ',ierr
        CALL ABOR1('WRITE_GRID_TRAJ: error opening grib file')
      ENDIF
    ENDIF
  
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1946,0)
    DO jf=1,K3D
      ii=0
      ioff=(jf-1)*NGPTOT
      DO jb=1,NGPBLKS
        DO jj=1,NPROMA
          ii=ii+1
          if (ii<=NGPTOT) zlocal3(ioff+ii)=PGRID(jj,(jf-1)*NFLEVG+jlev,jb)
        ENDDO
      ENDDO
    ENDDO
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1946,1)
  
    CALL GATHERGPF(zlocal3,zgrid3,K3D,ioproc)
  
    IF (MYPROC==ioproc) THEN
  
      DO jf=1,K3D

        IF (LLINTERP) THEN
          SELECT CASE (KTYPE_INTERP)
          CASE(1)
            CALL GRID_BILINEAR(NDGLG,NLOENG(1:NDGLG),RLATIG(1:NDGLG),&
             & NGPTOTG,ILATS,ILONS,ZLATS,IGPOUT,ZGRID3(:,JF),ZLOWRES)
          CASE(2)
            CALL GRID_BICUBIC(NDGLG,NLOENG(1:NDGLG),RLATIG(1:NDGLG),&
             & NGPTOTG,ILATS,ILONS,ZLATS,IGPOUT,ZGRID3(:,JF),ZLOWRES)
          CASE(3)
            LLPARITY=.NOT.(KTYPE3D(JF)==NGRBV)
            CALL GRID_BICONSERV(NDGLG,NLOENG(1:NDGLG),RLATIG(1:NDGLG),&
             & NGPTOTG,ILATS,ILONS,ZLATS,IGPOUT,ZGRID3(:,JF),ZLOWRES,&
             & NINTERPTRAJORDER,NINTERPTRAJLIMIT,&
             & LLPARITY,ZDELPIN(:,jlev),ZDELPOUT(:,jlev))
          END SELECT
        ENDIF

        CALL PRESET_GRIB_HEAD(YLHEADER,KTYPE3D(JF),JLEV,'GG','ML', &
                            & KPTS=igpout)  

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

IF (LLINTERP) THEN
  DEALLOCATE(zlowres)
  DEALLOCATE(isec2gg)
  IF (ALLOCATED(zdelpin))  DEALLOCATE(zdelpin)
  IF (ALLOCATED(zdelpout)) DEALLOCATE(zdelpout)
ENDIF
DEALLOCATE(igrib)
CALL deallocate_grib_header(YLHEADER)

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_TRAJ',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_GRID_TRAJ
