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

!     ------------------------------------------------------------------

USE YOMHOOK    ,ONLY : LHOOK, DR_HOOK
USE PARKIND1   ,ONLY : JPIM, JPRB
USE YOMANCS    ,ONLY : RMDI, RDEGREES
USE YOMLUN     ,ONLY : NULOUT
USE YOMSMOS    ,ONLY : ASMOS, BSMOS, ILONE, INROWS, ZLAT0, ZLATI0 
USE IOSTREAM_MIX   ,ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_GET, CLOSE_IOSTREAM, &
    &                 TYPE_IOSTREAM, TYPE_IOREQUEST, CLOSE_IOREQUEST, IO_INQUIRE
USE PARDIM     ,ONLY : JPMXGL
USE MPL_MODULE ,ONLY : MPL_BROADCAST

IMPLICIT NONE


INTEGER(KIND=JPIM)           :: II, INPTE, IFIELDS
INTEGER(KIND=JPIM)           :: IGRIB2D(2)

REAL(KIND=JPRB)              :: ZHOOK_HANDLE
REAL(KIND=JPRB)              :: ZLATE(JPMXGL)
REAL(KIND=JPRB), ALLOCATABLE :: ZCDF(:,:,:)

CHARACTER (LEN=11)           :: CLF

TYPE(TYPE_IOSTREAM)          :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST)         :: YL_IOREQUEST


IF (LHOOK) CALL DR_HOOK('SMOSTB_CDFPAR',0,ZHOOK_HANDLE)

WRITE(NULOUT,*) 'START SMOSTB_CDFPAR'
CALL FLUSH(NULOUT)



   !*       0. Define Grib Parameters

   ! Change paremeters by SMOS ones when IMPLEMENTED. Now as for ASCAT!!!!!!!!!!
   IFIELDS=2
   IGRIB2D(1) = 228253
   IGRIB2D(2) = 228254


   !*       1. Allocate Arrays

   !* To allocate arrays get grib header information using IO_INQUIRE from one of the CLFs

   CLF='smoscdfpar'
   WRITE(NULOUT,*) 'SMOSTB_CDFPAR: IO_INQUIRE'
   CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLF),CDMODE='r',KIOMASTER=1)!
   CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.    , &
                     & KGRIB2D=IGRIB2D(1:IFIELDS))
   CALL IO_INQUIRE(YL_IOSTREAM,YL_IOREQUEST,KLATS=INROWS,KLONS=ILONE,PLATS=ZLATE)
   CALL CLOSE_IOREQUEST(YL_IOREQUEST)
   CALL CLOSE_IOSTREAM(YL_IOSTREAM)


   INPTE = SUM(ILONE(1:INROWS))
   ALLOCATE (ASMOS(INPTE))
   ALLOCATE (BSMOS(INPTE))
   ALLOCATE (ZCDF(INPTE,2,1))

   ZCDF(:,:,1)=-9999._JPRB
   WRITE(NULOUT,*) 'INPTE for allocation is:',INPTE
   WRITE(NULOUT,*) 'ALLOCATION DONE IN SMOSTB_CDFPAR'

   !*      2. Read transformation parameters


   CLF = 'smoscdfpar'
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

   do II = 1, INPTE
   if ((ZCDF(II,1,1) == -9999.).OR.(ZCDF(II,2,1) == -9999.)) then
         ASMOS(II)=RMDI
         BSMOS(II)=RMDI
      else
         ASMOS(II)=ZCDF(II,1,1)
         BSMOS(II)=ZCDF(II,2,1)
         WRITE(NULOUT,*) 'CDF PAR : ',ASMOS(II),BSMOS(II)
      endif
   enddo


   !*      4. calculate parameters necesary for nearest neighbour indexing
   !*         these are stored in module yomascatsm

   ZLAT0=ZLATE(1)*RDEGREES*1._JPRB
   ZLATI0=-2._JPRB*ZLAT0/REAL(INROWS-1)

   CALL MPL_BROADCAST(ASMOS,KROOT=1,KTAG=2221,CDSTRING='SMOSTB_CDFPAR_A:')
   CALL MPL_BROADCAST(BSMOS,KROOT=1,KTAG=2222,CDSTRING='SMOSTB_CDFPAR_B:')

   !*      5. cleanup

  if (allocated(ZCDF)) deallocate(ZCDF)


CALL FLUSH(NULOUT)

IF (LHOOK) CALL DR_HOOK('SMOSTB_CDFPAR',1,ZHOOK_HANDLE)


END SUBROUTINE SMOSTB_CDFPAR
