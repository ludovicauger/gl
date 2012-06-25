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
USE YOMCT0, ONLY : NPROC
USE YOMGEM, ONLY : NGPTOTG
USE YOMLUN, ONLY : NULOUT
USE YOMMP , ONLY : MYPROC
USE YOMDIM, ONLY : NDGLG, NFLEVG, NPROMA, NGPBLKS
USE GRIB_HEADER_MIX
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_PUT, &
 & CLOSE_IOSTREAM, TYPE_IOSTREAM , TYPE_IOREQUEST, &
 & CLOSE_IOREQUEST

IMPLICIT NONE

CHARACTER(LEN=*)  ,INTENT(IN)    :: CDFILE 
TYPE(GRIB_HEADER) , INTENT(IN)   :: YDHEADER
INTEGER(KIND=JPIM),INTENT(IN)    :: K3D, K2D
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE3D(K3D),KTYPE2D(K2D)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRID(NPROMA,K3D*NFLEVG+K2D,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSP(:)
INTEGER(KIND=JPIM), INTENT(IN)   :: KTYPE_INTERP
LOGICAL, INTENT(IN)              :: LDNEW

INTEGER(KIND=JPIM) :: JF,ILEV,JLEV,IOPROC,JBLK,IOFF,IOFFG
INTEGER(KIND=JPIM) :: ILATS,ILONS(NDGLG),IGPOUT
INTEGER(KIND=JPIM) :: IOPROCS(NPROC),ILEVLIST(NFLEVG)
INTEGER(KIND=JPIM) :: IGRIB2D(NFLEVG*K3D),ILEVS2D(NFLEVG*K3D),IPROC2D(NFLEVG*K3D)
INTEGER(KIND=JPIM) :: IONPROCS,ICHUNKS,JROC,JCH,ISTLEV,IENLEV,ILEVS
REAL(KIND=JPRB) :: ZLATS(NDGLG)
REAL(KIND=JPRB),ALLOCATABLE :: ZGRID(:,:,:)
LOGICAL :: LLINTERP
CHARACTER(LEN=128) :: CLFILELEV
CHARACTER(LEN=3) :: CLEV
CHARACTER(LEN=1) :: CLMODE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST

#include "abor1.intfb.h"
#include "grid_from_grib.intfb.h"
! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_TRAJ',0,ZHOOK_HANDLE)

IF (LDNEW) THEN
  CLMODE='w'
ELSE
  CLMODE='a'
ENDIF

CALL GRID_FROM_GRIB(YDHEADER,ILATS,ILONS,ZLATS,IGPOUT,NDGLG)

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

ENDIF

!-----------------------------------------------------------!
! To be cleaner, the definition of the grid should be       !
! passed as an argument, not a grid header.              YT !
!-----------------------------------------------------------!
! There should be a test in case the two grids are the same !
! set linterp to false in that case.                        !
! This test is a little crude...                         YT !
!-----------------------------------------------------------!

! Processor 1 handles the surface fields

IF (K2D > 0) THEN
  IOPROC = 1
  IF (K3D>0) THEN
    ILEV = 0
    WRITE(CLEV,'(I3.3)')ILEV
    CLFILELEV = CDFILE//'L'//CLEV
  ELSE
    CLFILELEV = CDFILE
  ENDIF
  CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(clfilelev),CDMODE=CLMODE,&
   & KIOMASTER=ioproc)
  CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS_MIX',LDGRIB=.TRUE.,&
   & KGRIB2D=KTYPE2D(1:K2D),KPROMA=NPROMA,&
   & LDINTERP=LLINTERP,YDGRIBHD=YDHEADER)

  CALL IO_PUT(Yl_IOSTREAM,YL_IOREQUEST,&
   & PR3=PGRID(:,K3D*NFLEVG+1:K3D*NFLEVG+K2D,:))
  CALL CLOSE_IOREQUEST(YL_IOREQUEST)
  CALL CLOSE_IOSTREAM(YL_IOSTREAM)
ENDIF

IF (K3D>0) THEN
  IONPROCS = MIN(NPROC,NFLEVG)
  ICHUNKS  = (NFLEVG-1)/IONPROCS+1
  DO JROC=1,IONPROCS
    IOPROCS(JROC) = JROC
  ENDDO
  DO JCH=1,ICHUNKS
    ISTLEV = (JCH-1)*IONPROCS+1
    IENLEV = MIN(NFLEVG,JCH*IONPROCS)
    ILEVS  = IENLEV-ISTLEV+1
    DO JLEV=ISTLEV,IENLEV
      
      IOPROC = JLEV-ISTLEV+1
      ILEVLIST(IOPROC) = JLEV

      IF (IOPROC == MYPROC) THEN
        WRITE(CLEV,'(I3.3)')JLEV
        CLFILELEV=CDFILE//'L'//CLEV
      ENDIF
    ENDDO
    CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLFILELEV),CDMODE=CLMODE,&
     & KIOPROCS=IOPROCS(1:ILEVS))
  
    ALLOCATE(ZGRID(NPROMA,K3D*ILEVS,NGPBLKS))
    DO JF=1,K3D
      IOFF = (JF-1)*ILEVS
      IGRIB2D(IOFF+1:IOFF+ILEVS) = KTYPE3D(JF)
      ILEVS2D(IOFF+1:IOFF+ILEVS) = ILEVLIST(1:ILEVS)
      IPROC2D(IOFF+1:IOFF+ILEVS) = IOPROCS(1:ILEVS)
    ENDDO
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JBLK,JF,IOFF,IOFFG)
    DO JBLK=1,NGPBLKS
      DO JF=1,K3D
        IOFF = (JF-1)*ILEVS
        IOFFG = (JF-1)*NFLEVG
        ZGRID(:,IOFF+1:IOFF+ILEVS,JBLK)=  PGRID(:,IOFFG+ISTLEV:IOFFG+IENLEV,JBLK)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

    CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS_MIX',LDGRIB=.TRUE.,&
     & KGRIB2D=IGRIB2D(1:K3D*ILEVS),KLEVS2D=ILEVS2D(1:K3D*ILEVS),&
     & KPROMA=NPROMA,LDINTERP=LLINTERP,YDGRIBHD=YDHEADER)
    CALL IO_PUT(Yl_IOSTREAM,YL_IOREQUEST,&
     & PR3=ZGRID,KFLDPROC2D=IPROC2D(1:K3D*ILEVS))
    CALL CLOSE_IOREQUEST(YL_IOREQUEST)
    CALL CLOSE_IOSTREAM(YL_IOSTREAM)
    DEALLOCATE(ZGRID)
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('WRITE_GRID_TRAJ',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_GRID_TRAJ
