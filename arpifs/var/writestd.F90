SUBROUTINE WRITESTD(YDGEOMETRY,YDRIP,K3D,K2D,KGRB3,KGRB2,PGP3,PGP2,CDFILE)
!-----------------------------------------------------------------------
!*** *WRITESTD* ***
!
!   Purpose.
!   --------
!      Write standard deviations
! 
!   Interface.
!   ----------
!      CALL WRITESTD(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP3,PGP2,CDFILE)
! 
!   Explicit arguments : 
!   --------------------   
!      YDGEOMETRY : geometry type  
!      K3D : number of 3D variables
!      K2D : number of 2D variables
!      KGRB3 : 3D GRIB indices
!      KGRB2 : 2D GRIB indices         
!      PGP3 : 3D variance (in grid-point space), to filter
!      PGP2 : 2D variance (in grid-point space), to filter
!      PGP3M4 : 3D fourth-order moment
!      PGP2M4 : 2D fourth-order moment
!      CDFILE : GRIB file name
!
!   Reference.
!   ----------
!
!   Author.
!   -------
!      Laure Raynaud
!
!   Modifications.
!   --------------
!      Original   09- 
!      B. Ménétrier   15-04-17  Cleaning and grid-point input 
!-----------------------------------------------------------------------
USE YOMRIP   , ONLY : TRIP
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN,   ONLY : NULOUT   
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_PUT, &
  & CLOSE_IOSTREAM, TYPE_IOSTREAM, TYPE_IOREQUEST, CLOSE_IOREQUEST
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(IN) :: YDGEOMETRY
TYPE(TRIP)    ,INTENT(INOUT):: YDRIP
INTEGER(KIND=JPIM),INTENT(IN) :: K3D
INTEGER(KIND=JPIM),INTENT(IN) :: K2D
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB3(K3D)
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB2(K2D)
REAL(KIND=JPRB)   , INTENT(IN) :: PGP3(:,:,:,:)
REAL(KIND=JPRB)   , INTENT(IN) :: PGP2(:,:,:)
CHARACTER(LEN=*)  , INTENT(IN) :: CDFILE
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IVAR, ILEV
INTEGER(KIND=JPIM) :: JKGLO, ISTC, IENDC, IBL, JROF
INTEGER(KIND=JPIM), ALLOCATABLE :: IGRIB2D(:), ILEVS2D(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGG(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(TYPE_IOSTREAM)  :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITESTD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NGPTOT=>YDGEM%NGPTOT, NPROMA=>YDDIM%NPROMA)
!-----------------------------------------------------------------------
!* Open output file
CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CDFILE),CDMODE='w',KIOMASTER=1)

!* 3D variables
ALLOCATE(IGRIB2D(NFLEVG))
ALLOCATE(ILEVS2D(NFLEVG))
ALLOCATE(ZGG(NGPTOT,NFLEVG,1))
DO IVAR=1,K3D
  WRITE (NULOUT,*) 'WRITESTD, 3D field #',IVAR,' : ',KGRB3(IVAR)

  !* GRIB codes and vertical levels
  DO ILEV=1,NFLEVG
    IGRIB2D(ILEV)=KGRB3(IVAR)
    ILEVS2D(ILEV)=ILEV
  ENDDO

  !* Setup request
  CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,&
        & KGRIB2D=IGRIB2D,KLEVS2D=ILEVS2D,CDLEVTYPE='ML ')

  !* Format data
  DO JKGLO=1,NGPTOT,NPROMA
    ISTC=1
    IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    DO JROF=ISTC,IENDC
      DO ILEV=1,NFLEVG
        ZGG(JKGLO-1+JROF,ILEV,1) = PGP3(JROF,ILEV,IVAR,IBL)
      ENDDO      
    ENDDO
  ENDDO

  !* Write data
  CALL IO_PUT(YDGEOMETRY%YRDIM,YDRIP,YL_IOSTREAM,YL_IOREQUEST,PR3=ZGG)

  !* Close request
  CALL CLOSE_IOREQUEST(YL_IOREQUEST)
ENDDO
DEALLOCATE(IGRIB2D)
DEALLOCATE(ILEVS2D)
DEALLOCATE(ZGG)

!* 2D variables
ALLOCATE(IGRIB2D(1))
ALLOCATE(ILEVS2D(1))
ALLOCATE(ZGG(NGPTOT,1,1))
DO IVAR=1,K2D
  WRITE (NULOUT,*) 'WRITESTD, 2D field #',IVAR,' : ',KGRB2(IVAR)

  !* GRIB codes and vertical levels
  IGRIB2D(1)=KGRB2(IVAR)
  ILEVS2D(1)=1

  !* Setup request
  CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,&
       & KGRIB2D=IGRIB2D,KLEVS2D=ILEVS2D,CDLEVTYPE='ML ')

  !* Format data
  DO JKGLO=1,NGPTOT,NPROMA
    ISTC=1
    IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    DO JROF=ISTC,IENDC
      ZGG(JKGLO-1+JROF,1,1) = PGP2(JROF,IVAR,IBL)
    ENDDO
  ENDDO

  !* Write data
  CALL IO_PUT(YDGEOMETRY%YRDIM,YDRIP,YL_IOSTREAM,YL_IOREQUEST,PR3=ZGG)

  !* Close request
  CALL CLOSE_IOREQUEST(YL_IOREQUEST)
ENDDO
DEALLOCATE(IGRIB2D)
DEALLOCATE(ILEVS2D)
DEALLOCATE(ZGG)

!* Close file
CALL CLOSE_IOSTREAM(YL_IOSTREAM)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRITESTD',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE WRITESTD
!-----------------------------------------------------------------------
