SUBROUTINE EREADSTD(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP3,PGP2,CDFILE)
!-----------------------------------------------------------------------
!*** *READSTD* ***
!
!   Purpose.
!   --------
!      Read fields
! 
!   Interface.
!   ----------
!      CALL EREADSTD(K3D,K2D,KGRB3,KGRB2,PGP3,PGP2,CDFILE)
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
!-----------------------------------------------------------------------
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMLUN   , ONLY : NULOUT   
USE DISGRID_MOD , ONLY : DISGRID_SEND, DISGRID_RECV
USE MPL_MODULE  , ONLY: MPL_BARRIER
USE GRIB_API    , ONLY : GRIB_OPEN_FILE, GRIB_NEW_FROM_FILE,GRIB_GET,GRIB_RELEASE,&
     & GRIB_CLOSE_FILE,GRIB_INDEX_CREATE,GRIB_INDEX_SELECT,GRIB_INDEX_RELEASE,GRIB_SUCCESS
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(IN) :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN) :: K3D
INTEGER(KIND=JPIM),INTENT(IN) :: K2D
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB3(K3D)
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB2(K2D)
REAL(KIND=JPRB), INTENT(INOUT) :: PGP3(:,:,:,:)
REAL(KIND=JPRB), INTENT(INOUT) :: PGP2(:,:,:)
CHARACTER(LEN=*), INTENT(IN) :: CDFILE
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: IOMASTER=1
INTEGER(KIND=JPIM) :: JKGLO,IBL
INTEGER(KIND=JPIM) :: IVAR,ILEV,ITAG,IDLON,IDGLG,IINDAT,ISSSSS
INTEGER(KIND=JPIM) :: IFILE,IRET,IGRIB,ICEND,IDX
INTEGER(KIND=JPIM)::  ICENTER,IGRIDDEF
REAL(KIND=JPRB),ALLOCATABLE :: ZGP(:),ZGPTOT(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EREADSTD',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
     & YDEGEO=>YDGEOMETRY%YREGEO)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, NPROMA=>YDDIM%NPROMA,&
 & NDGLG=>YDDIM%NDGLG, NDLON=>YDDIM%NDLON, &
 & NGPTOTG=>YDGEM%NGPTOTG)
!-----------------------------------------------------------------------
!* Allocation
ALLOCATE(ZGP(NGPTOT))
ALLOCATE(ZGPTOT(NGPTOTG))

!* Open file
CALL GRIB_OPEN_FILE(IFILE,TRIM(CDFILE),'r')
CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB)

!* Get basic info
CALL GRIB_GET(IGRIB,'centre',ICENTER)
CALL GRIB_GET(IGRIB,'gridDefinition',IGRIDDEF)
WRITE(NULOUT,*) 'gridDefinition is ',IGRIDDEF
!* no control on date so far
CALL GRIB_GET(IGRIB,'dataDate',IINDAT,IRET)
CALL GRIB_GET(IGRIB,'dataTime',ISSSSS)
WRITE(NULOUT,*) 'Date is ',IINDAT,' NSSSSS=',ISSSSS
CALL GRIB_GET(IGRIB,'Nx',IDLON)
CALL GRIB_GET(IGRIB,'Ny',IDGLG)
WRITE(NULOUT,*) 'Domain size is ',IDLON,IDGLG
!* control domain size
IF (IDLON /= NDLON .OR. IDGLG /= NDGLG) CALL ABOR1('Wrong Domain size')
CALL GRIB_RELEASE(IGRIB)
CALL GRIB_CLOSE_FILE(IFILE)

!* create index of levels and fields
CALL GRIB_INDEX_CREATE(IDX,TRIM(CDFILE),'paramId,level')

ITAG=1
!* get 3D Variables
WRITE(NULOUT,*) 'EREADSTD: 3D Variables'
DO IVAR=1,K3D   
   WRITE(NULOUT,*) 'GRIB parameter index ',KGRB3(IVAR)
   !* GRIB parameter index
   CALL GRIB_INDEX_SELECT(IDX,'paramId',KGRB3(IVAR),IRET)
   IF (IRET/=GRIB_SUCCESS) CALL ABOR1("Error while selecting the grib parameter index")
   !* Separate input for each level
   DO ILEV=1,NFLEVG
      ITAG=ITAG+1
      CALL GRIB_INDEX_SELECT(IDX,'level',ILEV,IRET)
      IF (IRET/=GRIB_SUCCESS) CALL ABOR1("Error while selecting the level")
      CALL GRIB_NEW_FROM_INDEX(IDX,IGRIB,IRET)
      IF (MYPROC==IOMASTER) THEN
         CALL GRIB_GET(IGRIB,'values',ZGPTOT,IRET)
         IF (IRET/=GRIB_SUCCESS) CALL ABOR1("Error while getting the grib values")
      ENDIF
      CALL GRIB_RELEASE(IGRIB)
      IF (NPROC > 1) THEN
         !* Send field from IOMASTER
         IF (MYPROC==IOMASTER) THEN
            CALL DISGRID_SEND(YDGEOMETRY,1,ZGPTOT,ITAG,ZGP)
         ENDIF
         !* Receive from IOMASTER
         IF (MYPROC/=IOMASTER) THEN
            CALL DISGRID_RECV(YDGEOMETRY,IOMASTER,1,ZGP,ITAG)
         ENDIF
         CALL MPL_BARRIER(CDSTRING='EREADSTD')
      ELSE
         ZGP=ZGPTOT
      ENDIF
      !* Data transform
      DO JKGLO=1,NGPTOT,NPROMA
         ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
         IBL=(JKGLO-1)/NPROMA+1
         PGP3(1:ICEND,ILEV,IVAR,IBL)=ZGP(JKGLO:JKGLO+ICEND-1)
      ENDDO
   ENDDO
ENDDO

!* 2D Variables
WRITE(NULOUT,*) 'EREADSTD: 2D Variables'
DO IVAR=1,K2D
   ITAG=ITAG+1
   WRITE(NULOUT,*) 'GRIB parameter index ',KGRB2(IVAR)
   !* GRIB parameter index
   CALL GRIB_INDEX_SELECT(IDX,'paramId',KGRB2(IVAR),IRET)
   IF (IRET/=GRIB_SUCCESS) CALL ABOR1("Error while selecting the grib parameter index")
   CALL GRIB_NEW_FROM_INDEX(IDX,IGRIB,IRET)
   IF (MYPROC==IOMASTER) THEN
      CALL GRIB_GET(IGRIB,'values',ZGPTOT,IRET)
      IF (IRET/=GRIB_SUCCESS) CALL ABOR1("Error while getting the grib values")
   ENDIF
   CALL GRIB_RELEASE(IGRIB)
   IF (NPROC > 1) THEN
      !* Send field from IOMASTER
      IF (MYPROC==IOMASTER) THEN
         CALL DISGRID_SEND(YDGEOMETRY,1,ZGPTOT,ITAG,ZGP)
      ENDIF
      !* Receive from IOMASTER
      IF (MYPROC/=IOMASTER) THEN
         CALL DISGRID_RECV(YDGEOMETRY,IOMASTER,1,ZGP,ITAG)
      ENDIF
      CALL MPL_BARRIER(CDSTRING='EREADSTD')
   ELSE
      ZGP=ZGPTOT
   ENDIF
    !* Data transform
   DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      PGP2(1:ICEND,IVAR,IBL)=ZGP(JKGLO:JKGLO+ICEND-1)
   ENDDO
ENDDO

! Close
CALL GRIB_INDEX_RELEASE(IDX)
!-----------------------------------------------------------------------
! Deallocate
DEALLOCATE(ZGP)
DEALLOCATE(ZGPTOT)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EREADSTD',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE EREADSTD
!-----------------------------------------------------------------------
