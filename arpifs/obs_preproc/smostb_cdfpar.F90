SUBROUTINE SMOSTB_CDFPAR

!**** ROUTINE SMOSTB_CDFPAR ****

!          J. Munoz Sabater  ECMWF          11/APR/2012

!*    METHOD
!     ------
!         read A and B parameters for smos brightness temperature transformation
!         using a CDF matching technique

!         it is a linear transform, so two parameters are needed which are currently
!         stored as seperate T511 RGG grib CLFs (asmos.grib, bsmos.grib) in $WDIR

!*    INTERFACE
!     ---------
!     CALL SMOSTB_CDFPAR (called from CSEKF2) 

!*    EXTERNALS
!     ---------


!*   MODIFICATIONS
!     -------------
!     J. Munoz Sabater - Dec 2012 --> adapted to use grib parameters separate per polarisation and angle
!     ------------------------------------------------------------------

USE YOMHOOK    ,ONLY : LHOOK, DR_HOOK
USE PARKIND1   ,ONLY : JPIM, JPRB
USE YOMANCS    ,ONLY : RMDI, RDEGREES
USE YOMLUN     ,ONLY : NULOUT
USE YOMSMOS    ,ONLY : ASMOS, BSMOS, ILONE, INROWS, ZLAT0, ZLATI0,&
                      &NPOL_MAX, NANG_MAX, NSMOS_ANG
!USE PARSMOS    ,ONLY : NSMOS_ANG
USE IOSTREAM_MIX   ,ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_GET, CLOSE_IOSTREAM, &
    &                 TYPE_IOSTREAM, TYPE_IOREQUEST, CLOSE_IOREQUEST, IO_INQUIRE
USE PARDIM     ,ONLY : JPMXGL
USE MPL_MODULE ,ONLY : MPL_BROADCAST

IMPLICIT NONE


INTEGER(KIND=JPIM)           :: II, INPTE, IFIELDS, IPOL, IANG
INTEGER(KIND=JPIM)           :: IGRIB2D(2)

REAL(KIND=JPRB)              :: ZHOOK_HANDLE
REAL(KIND=JPRB)              :: ZLATE(JPMXGL)
REAL(KIND=JPRB), ALLOCATABLE :: ZCDF(:,:,:)

CHARACTER (LEN=25)           :: CLF, CLFANG_FMT="(I2)"
CHARACTER (LEN=2)            :: CLFPOL, CLFANG

TYPE(TYPE_IOSTREAM)          :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST)         :: YL_IOREQUEST


IF (LHOOK) CALL DR_HOOK('SMOSTB_CDFPAR',0,ZHOOK_HANDLE)

WRITE(NULOUT,*) 'START SMOSTB_CDFPAR'
CALL FLUSH(NULOUT)



   !*       0. Define Grib Parameters

   ! Change paremeters by SMOS ones when IMPLEMENTED. Now as for ASCAT!!!!!!!!!!
   IFIELDS=2
   IGRIB2D(1) = 228229
   IGRIB2D(2) = 228230

   DO IPOL= 0, NPOL_MAX-1
    DO IANG= 1, NANG_MAX

     IF (IPOL == 0) THEN
        CLFPOL='XX'
     ELSEIF (IPOL == 1) THEN
        CLFPOL='YY'
     ENDIF
     WRITE(CLFANG,FMT=CLFANG_FMT) INT(NSMOS_ANG(IANG))

     CLF='smoscdfpar'//CLFANG//CLFPOL

     !*       1. Allocate Arrays
     !* To allocate arrays get grib header information using IO_INQUIRE from one of the CLFs
   

     ! Only read and allocate once for same resolution grib fields
     IF (IPOL==0 .AND. IANG==1) THEN
       WRITE(NULOUT,*) 'SMOSTB_CDFPAR: IO_INQUIRE'
       CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLF),CDMODE='r',KIOMASTER=1)!
       CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.    , &
                         & KGRIB2D=IGRIB2D(1:IFIELDS))
       CALL IO_INQUIRE(YL_IOSTREAM,YL_IOREQUEST,KLATS=INROWS,KLONS=ILONE,PLATS=ZLATE)
       CALL CLOSE_IOREQUEST(YL_IOREQUEST)
       CALL CLOSE_IOSTREAM(YL_IOSTREAM)

       INPTE = SUM(ILONE(1:INROWS))
       ALLOCATE (ASMOS(INPTE,0:NPOL_MAX-1,NANG_MAX))
       ALLOCATE (BSMOS(INPTE,0:NPOL_MAX-1,NANG_MAX))
       ALLOCATE (ZCDF(INPTE,2,1))
     ENDIF

     ZCDF(:,:,1)=-9999._JPRB
     WRITE(NULOUT,*) 'INPTE for allocation is:',INPTE
     WRITE(NULOUT,*) 'ALLOCATION DONE IN SMOSTB_CDFPAR'

     !*      2. Read transformation parameters

        !CLF = 'smoscdfpar'
        WRITE(NULOUT,*) 'CDF PAR CLF TO READ: ', CLF
        CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLF),CDMODE='r',KIOMASTER=1)
        WRITE(NULOUT,*) 'CDFPAR: start IOREQUEST'
        CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,KPROMA=INPTE,&
                       & KGRIB2D=IGRIB2D(1:IFIELDS),LDISTRIBUTE=.FALSE.)
        WRITE(NULOUT,*) 'CDFPAR: start IO_GET'
        CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR3=ZCDF)
        WRITE(NULOUT,*) 'CDFPAR: start IOREQUEST'
        CALL CLOSE_IOREQUEST(YL_IOREQUEST)
        WRITE(NULOUT,*) 'CDFPAR: start IOSTREAM'
        CALL CLOSE_IOSTREAM(YL_IOSTREAM)

        !*      3. resort arrays and use IFS missing value

       DO II = 1, INPTE
         IF ((ZCDF(II,1,1) == -9999.).OR.(ZCDF(II,2,1) == -9999.)) THEN
             ASMOS(II,IPOL,IANG)=RMDI
             BSMOS(II,IPOL,IANG)=RMDI
          ELSE
             ASMOS(II,IPOL,IANG)=ZCDF(II,1,1)
             BSMOS(II,IPOL,IANG)=ZCDF(II,2,1)
             !WRITE(NULOUT,*) 'CDF PAR : ',ASMOS(II,IPOL,IANG),BSMOS(II,IPOL,IANG)
         ENDIF
       ENDDO

 
     !*      4. calculate parameters necesary for nearest neighbour indexing
     !*         these are stored in module yomsmos

     ZLAT0=ZLATE(1)*RDEGREES*1._JPRB
     ZLATI0=-2._JPRB*ZLAT0/REAL(INROWS-1)

    ENDDO ! IANG
   ENDDO ! IPOL

   CALL MPL_BROADCAST(ASMOS,KROOT=1,KTAG=2221,CDSTRING='SMOSTB_CDFPAR_A:')
   CALL MPL_BROADCAST(BSMOS,KROOT=1,KTAG=2222,CDSTRING='SMOSTB_CDFPAR_B:')

   !*      5. cleanup

  IF (ALLOCATED(ZCDF)) DEALLOCATE(ZCDF)


CALL FLUSH(NULOUT)

IF (LHOOK) CALL DR_HOOK('SMOSTB_CDFPAR',1,ZHOOK_HANDLE)


END SUBROUTINE SMOSTB_CDFPAR
