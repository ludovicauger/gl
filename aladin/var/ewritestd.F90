SUBROUTINE EWRITESTD(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP3,PGP2,CDFILE)
!-----------------------------------------------------------------------
!*** *EWRITESTD* ***
!
!   Purpose.
!   --------
!      Write field in LAM geometry, using GRIB_API
! 
!   Interface.
!   ----------
!      CALL EWRITESTD(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP3,PGP2,CDFILE)
! 
!   Explicit arguments : 
!   --------------------   
!      YDGEOMETRY : geometry type  
!      K3D : number of 3D variables
!      K2D : number of 2D variables
!      KGRB3 : 3D GRIB indices
!      KGRB2 : 2D GRIB indices         
!      PGP3 : 3D field
!      PGP2 : 2D field
!      CDFILE : GRIB file name
!
!   Reference.
!   ----------
!
!   Author.
!   -------
!      Yann Michel
!
!   Modifications.
!   --------------
!      21th April 2016: Y. Michel. Debug vertical levels
!       6th Sept. 2016: Y. Michel. Debug horizontal geometry
!-----------------------------------------------------------------------
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RPI
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMLUN   , ONLY : NULOUT   
USE YOMARG   , ONLY : UVALH,UVBH
USE YOMRIP0  , ONLY : NINDAT,NSSSSS
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE MPL_MODULE  , ONLY: MPL_BARRIER
USE GRIB_API, ONLY : GRIB_OPEN_FILE,GRIB_NEW_FROM_SAMPLES,GRIB_SET,&
     & GRIB_WRITE,GRIB_RELEASE,GRIB_CLOSE_FILE
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(IN) :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN) :: K3D
INTEGER(KIND=JPIM),INTENT(IN) :: K2D
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB3(K3D)
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB2(K2D)
REAL(KIND=JPRB), INTENT(IN) :: PGP3(:,:,:,:)
REAL(KIND=JPRB), INTENT(IN) :: PGP2(:,:,:)
CHARACTER(LEN=*), INTENT(IN) :: CDFILE
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: IOMASTER=1
INTEGER(KIND=JPIM) :: IVAR,ILEV,ITAG
INTEGER(KIND=JPIM) :: JKGLO,IBL
INTEGER(KIND=JPIM) :: ILUN,IRET,IGRB,ICEND
REAL(KIND=JPRB) :: ZLON0,ZLON1
REAL(KIND=JPRB),ALLOCATABLE :: ZGP(:),ZGPTOT(:),ZPV(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWRITESTD',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
& YDEGEO=>YDGEOMETRY%YREGEO)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, NPROMA=>YDDIM%NPROMA, &
 & ELON0=>YDEGEO%ELON0, ELAT0=>YDEGEO%ELAT0, &
 & ELON1=>YDEGEO%ELON1, ELAT1=>YDEGEO%ELAT1, &
 & EDELX=>YDEGEO%EDELX, EDELY=>YDEGEO%EDELY, &
 & NDGLG=>YDDIM%NDGLG, NDLON=>YDDIM%NDLON, &
 & NGPTOTG=>YDGEM%NGPTOTG)
!-----------------------------------------------------------------------
!* Allocation
ALLOCATE(ZGP(NGPTOT))
ALLOCATE(ZGPTOT(NGPTOTG))
ALLOCATE(ZPV(2*(YDDIMV%NFLEVG+1)))
!-----------------------------------------------------------------------
!* Open file
CALL GRIB_OPEN_FILE(ILUN,TRIM(CDFILE),'w',IRET)
IGRB=0

! Start from a clean sample
CALL GRIB_NEW_FROM_SAMPLES(IGRB,"GRIB1")
CALL GRIB_SET(IGRB,'table2Version',1)
CALL GRIB_SET(IGRB,'centre',98)
CALL GRIB_SET(IGRB,'generatingProcessIdentifier',161)
CALL GRIB_SET(IGRB,'gridDefinition',3)
CALL GRIB_SET(IGRB,'section1Flags',128)
CALL GRIB_SET(IGRB,'dataDate',NINDAT)
CALL GRIB_SET(IGRB,'dataTime',NSSSSS/3600)
CALL GRIB_SET(IGRB,'stepType','instant')
CALL GRIB_SET(IGRB,'stepUnits','h')
CALL GRIB_SET(IGRB,'setLocalDefinition',1)       ! EC local usage, for metview
CALL GRIB_SET(IGRB,'localDefinitionNumber',1)    ! EC local usage 'Mars or ensemble forecast'
CALL GRIB_SET(IGRB,'marsClass',2)                ! EC class 1=od 2=rd
CALL GRIB_SET(IGRB,'marsType',9)                 ! EC type 1=fg 2=an 9=fc
CALL GRIB_SET(IGRB,'marsStream',1025)            ! EC stream 1025=oper 
CALL GRIB_SET(IGRB,'perturbationNumber',0)             ! EC: put 0 if not an ensemble
CALL GRIB_SET(IGRB,'numberOfForecastsInEnsemble',0)    ! EC: put 0 if not an ensemble

ZLON0 = ELON0
IF (ZLON0>RPI) ZLON0 = ZLON0-2.*RPI     ! grib wants longitudes between -180 and 180
ZLON1 = ELON1
IF (ZLON1>RPI) ZLON1 = ZLON1-2.*RPI     ! grib wants longitudes between -180 and 180

CALL GRIB_SET(IGRB,'gridType','lambert')
CALL GRIB_SET(IGRB,'Nx',NDLON)
CALL GRIB_SET(IGRB,'Ny',NDGLG)
CALL GRIB_SET(IGRB,'latitudeOfFirstGridPointInDegrees',ELAT1*180./RPI)
CALL GRIB_SET(IGRB,'longitudeOfFirstGridPointInDegrees',ZLON1*180./RPI)
CALL GRIB_SET(IGRB,'resolutionAndComponentFlags',0)
CALL GRIB_SET(IGRB,'Latin1InDegrees',ELAT0*180./RPI)
CALL GRIB_SET(IGRB,'Latin2InDegrees',ELAT0*180./RPI)
CALL GRIB_SET(IGRB,'orientationOfTheGridInDegrees',ZLON0*180./RPI)
CALL GRIB_SET(IGRB,'latitudeOfSouthernPoleInDegrees',-90.)
CALL GRIB_SET(IGRB,'longitudeOfSouthernPoleInDegrees',0.)
CALL GRIB_SET(IGRB,'xDirectionGridLength',EDELX)
CALL GRIB_SET(IGRB,'yDirectionGridLength',EDELY)
CALL GRIB_SET(IGRB,'scanningMode',0)
CALL GRIB_SET(IGRB,'iScansNegatively',0)
CALL GRIB_SET(IGRB,'jScansPositively',1)
CALL GRIB_SET(IGRB,'earthIsOblate',0)
CALL GRIB_SET(IGRB,'uvRelativeToGrid',0)

! Define vertical coordinate (hybrid model levels)
CALL GRIB_SET(IGRB,'typeOfLevel','hybrid')
CALL GRIB_SET(IGRB,'level',2)
DO ILEV=1,NFLEVG+1
   ZPV(ILEV)=UVALH(ILEV)
   ZPV(NFLEVG+1+ILEV)=UVBH(ILEV)
ENDDO
CALL GRIB_SET(IGRB,'PVPresent',1)
CALL GRIB_SET(IGRB,'pv',ZPV)

! Define field values
CALL GRIB_SET(IGRB,'bitsPerValue',24)
!-----------------------------------------------------------------------
!* 3D Variables
!-----------------------------------------------------------------------
WRITE(NULOUT,*) 'EWRITESTD: 3D Variables'
ITAG=1
DO IVAR=1,K3D
   !* GRIB parameter index
   CALL GRIB_SET(IGRB,'paramId',KGRB3(IVAR))
   WRITE(NULOUT,*) 'GRIB parameter index ',KGRB3(IVAR)
   !* Separate output for each level
   DO ILEV=1,NFLEVG
      ITAG=ITAG+1
      CALL GRIB_SET(IGRB,'level',ILEV)
      !* Data transform
      DO JKGLO=1,NGPTOT,NPROMA
         ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
         IBL=(JKGLO-1)/NPROMA+1
         ZGP(JKGLO:JKGLO+ICEND-1) = PGP3(1:ICEND,ILEV,IVAR,IBL)
      ENDDO
      IF (NPROC > 1) THEN
         !* Send field to IOMASTER
         IF (MYPROC/=IOMASTER) THEN
            CALL DIWRGRID_SEND(YDGEM,IOMASTER,1,ZGP,ITAG)  
         ENDIF
         !* Receive in IOMASTER
         IF (MYPROC==IOMASTER) THEN
            CALL DIWRGRID_RECV(YDGEOMETRY,1,ZGP,ITAG,ZGPTOT)
         ENDIF
         CALL MPL_BARRIER(CDSTRING='EWRITESTD')
      ELSE
         ZGPTOT=ZGP
      ENDIF
      IF (MYPROC==IOMASTER) THEN
         ! Define field values
         CALL GRIB_SET(IGRB,'values',ZGPTOT)
         ! Write the GRIB product to the file
         CALL GRIB_WRITE(IGRB,ILUN)
      ENDIF
   ENDDO
ENDDO
!-----------------------------------------------------------------------
!* 2D Variables
!-----------------------------------------------------------------------
WRITE(NULOUT,*) 'EWRITESTD: 2D Variables'
DO IVAR=1,K2D
   ITAG=ITAG+1
   !* GRIB parameter index
   CALL GRIB_SET(IGRB,'paramId',KGRB2(IVAR))
   WRITE(NULOUT,*) 'GRIB parameter index ',KGRB2(IVAR)
   !* Data transform
   DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      ZGP(JKGLO:JKGLO+ICEND-1) = PGP2(1:ICEND,IVAR,IBL)
   ENDDO
   IF (NPROC > 1) THEN
      !* Send field to IOMASTER
      IF (MYPROC/=IOMASTER) THEN
         CALL DIWRGRID_SEND(YDGEM,IOMASTER,1,ZGP,ITAG)
      ENDIF
      !* Receive in IOMASTER
      IF (MYPROC==IOMASTER) THEN
         CALL DIWRGRID_RECV(YDGEOMETRY,1,ZGP,ITAG,ZGPTOT)
      ENDIF
      CALL MPL_BARRIER(CDSTRING='EWRITESTD')
   ELSE
      ZGPTOT=ZGP
   ENDIF
   IF (MYPROC==IOMASTER) THEN
      ! Define field values
      CALL GRIB_SET(IGRB,'values',ZGPTOT)
      ! Write the GRIB product to the file
      CALL GRIB_WRITE(IGRB,ILUN)
   ENDIF
ENDDO
!-----------------------------------------------------------------------
! Close grib file after writing the last field
CALL GRIB_RELEASE(IGRB)
CALL GRIB_CLOSE_FILE(ILUN,IRET)
!-----------------------------------------------------------------------
!* De-allocation
DEALLOCATE(ZGP)
DEALLOCATE(ZGPTOT)
DEALLOCATE(ZPV)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWRITESTD',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE EWRITESTD
!-----------------------------------------------------------------------
