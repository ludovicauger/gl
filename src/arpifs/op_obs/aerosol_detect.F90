SUBROUTINE AEROSOL_DETECT (&
&    K__SENSOR,     &
&    K__NCHANS,     &
&    K__CHANID,     &
&    P__MODELBTS,   &    
&    P__OBSBTS,     &
&    LD__AEROSOLPRESENT)

!**** Aerosol Detection
!        A. Collard  ECMWF 17/05/06   

!     PURPOSE
!     -------
!        Look for aerosol signal in AIRS/IASI radiances

!**   INTERFACE
!     ---------
!        aerosol_detect is called from cloud_detect

!     METHOD
!     ------
!        A unique theoretically derived aerosol signal is sought through
!        linear regression of firt guess departures.

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------
!     17/05/06  Original code.     A. Collard
!     21/01/15  Change code for IASI  J. Letertre-Danczak

USE PARKIND1,  ONLY : JPIM     ,JPRB
USE YOMHOOK,   ONLY : LHOOK,   DR_HOOK
USE YOMCLDDET, ONLY : S__CLOUD_DETECT_SETUP
USE YOMLUN,    ONLY : NULOUT   
USE RTTOV_CONST,ONLY : INST_ID_IASI


IMPLICIT NONE

! Subroutine arguments

INTEGER(KIND=JPIM),INTENT(IN)    :: K__SENSOR ! sensor
INTEGER(KIND=JPIM),INTENT(IN)    :: K__NCHANS ! no. of channels 
INTEGER(KIND=JPIM),INTENT(IN)    :: K__CHANID(K__NCHANS)  ! Channel IDs
REAL(KIND=JPRB)   ,INTENT(IN)    :: P__MODELBTS(K__NCHANS)! Model clear 
                                                          ! radiance estimates
REAL(KIND=JPRB)   ,INTENT(IN)    :: P__OBSBTS(K__NCHANS)  ! Observed radiances
LOGICAL           ,INTENT(OUT)   :: LD__AEROSOLPRESENT

! Local variables

INTEGER(KIND=JPIM)           :: J, J__M, I__TB, I__K, I__TEST
INTEGER(KIND=JPIM)           :: I__MAXCHANS
INTEGER(KIND=JPIM)           :: I__NUM_AEROSOL_CHANS
INTEGER(KIND=JPIM)           :: I__NUMFOUNDCHANS
INTEGER(KIND=JPIM)           :: I__AEROSOL, I__CLOUD

INTEGER(KIND=JPIM), POINTER  :: I__AEROSOL_CHANS(:)
INTEGER(KIND=JPIM)           :: I__M

REAL(KIND=JPRB),POINTER      :: Z__AEROSOL_ABSCISSAE(:)
REAL(KIND=JPRB)              :: Z__AEROSOL_THRESHOLD
REAL(KIND=JPRB)              :: Z__AEROSOLMINNORM

REAL(KIND=JPRB), ALLOCATABLE :: Z__X(:), Z__Y(:)
REAL(KIND=JPRB)              :: Z__SUMX, Z__SUMY, Z__SUMXX, Z__SUMXY, Z__DET
REAL(KIND=JPRB)              :: Z__GRADIENT
REAL(KIND=JPRB)              :: Z__NORM

REAL(KIND=JPRB)                  :: Z_DIFF_AEROSOL1, Z_DIFF_AEROSOL2, Z_DIFF_AEROSOL3
REAL(KIND=JPRB), ALLOCATABLE :: Z_TBM(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: I__NUMFOUNDCHANS_1(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------
! Initialise
!-----------------------------------

IF (LHOOK) CALL DR_HOOK('AEROSOL_DETECT',0,ZHOOK_HANDLE)

LD__AEROSOLPRESENT = .FALSE.

I__MAXCHANS = &
&      MAXVAL(S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_AEROSOL_CHANS(:))
ALLOCATE(Z__X(I__MAXCHANS))
ALLOCATE(Z__Y(I__MAXCHANS))

!-----------------------------------
! Loop through tests
!-----------------------------------

IF (K__SENSOR/=INST_ID_IASI) THEN

TESTLOOP : DO I__TEST = &
&                1, S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_AEROSOL_TESTS

   I__NUM_AEROSOL_CHANS = &
&        S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_AEROSOL_CHANS(I__TEST)
   I__AEROSOL_CHANS => S__CLOUD_DETECT_SETUP(K__SENSOR) % &
&        N__AEROSOL_CHANS(1:I__NUM_AEROSOL_CHANS,I__TEST)
   Z__AEROSOL_ABSCISSAE => S__CLOUD_DETECT_SETUP(K__SENSOR) % &
&        R__AEROSOL_ABSCISSAE(1:I__NUM_AEROSOL_CHANS,I__TEST)
   Z__AEROSOL_THRESHOLD = &
&        S__CLOUD_DETECT_SETUP(K__SENSOR) % R__AEROSOL_THRESHOLD(I__TEST)
   Z__AEROSOLMINNORM = &
&        S__CLOUD_DETECT_SETUP(K__SENSOR) % R__AEROSOLMINNORM(I__TEST)

   ! Get appropriate first guess departures.
   I__NUMFOUNDCHANS = 0
   DO J=1,I__NUM_AEROSOL_CHANS
      DO I__K=1,K__NCHANS
         IF (K__CHANID(I__K) == I__AEROSOL_CHANS(J)) THEN
            IF (P__OBSBTS(I__K) < 0. .OR. P__MODELBTS(I__K) < 0.) CYCLE
            I__NUMFOUNDCHANS = I__NUMFOUNDCHANS + 1
            Z__Y(I__NUMFOUNDCHANS) = P__OBSBTS(I__K)-P__MODELBTS(I__K)
            Z__X(I__NUMFOUNDCHANS) = Z__AEROSOL_ABSCISSAE(J)
         ENDIF
      ENDDO
   ENDDO
!      IF ( I__NumFoundChans == 0 ) THEN
   IF ( I__NUMFOUNDCHANS < 3 ) THEN
      WRITE(NULOUT,*) &
&       '**AEROSOL_DETECT - WARNING: CHANNELS NOT FOUND CYCLING TEST: **', &
           &          I__Test
      CYCLE TESTLOOP
   ENDIF

   ! Normalise and do least squares fit to get gradient

   Z__NORM = MAX(SUM(ABS(Z__Y(1:I__NUMFOUNDCHANS)))/I__NUMFOUNDCHANS, &
&                  Z__AEROSOLMINNORM)
   Z__Y(1:I__NUMFOUNDCHANS) = Z__Y(1:I__NUMFOUNDCHANS)/Z__NORM 
   Z__SUMX = SUM(Z__X(1:I__NUMFOUNDCHANS))
   Z__SUMY = SUM(Z__Y(1:I__NUMFOUNDCHANS))
   Z__SUMXX = SUM(Z__X(1:I__NUMFOUNDCHANS)*Z__X(1:I__NUMFOUNDCHANS))
   Z__SUMXY = SUM(Z__X(1:I__NUMFOUNDCHANS)*Z__Y(1:I__NUMFOUNDCHANS))
   Z__DET   = I__NUMFOUNDCHANS*Z__SUMXX - (Z__SUMX)**2
   ! Gradient is -ve as we are looking for -ve FG departures
   Z__GRADIENT = -(I__NUMFOUNDCHANS*Z__SUMXY - Z__SUMX*Z__SUMY)/Z__DET

   ! Compare to pre-determined threshold
   IF (Z__GRADIENT > Z__AEROSOL_THRESHOLD) THEN 
      LD__AEROSOLPRESENT = .TRUE.
      EXIT TESTLOOP
   ENDIF

ENDDO TESTLOOP

ELSE IF (K__SENSOR==INST_ID_IASI) THEN

TESTLOOP2 : DO I__TEST = &
&                1, S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_AEROSOL_TESTS

   I__NUM_AEROSOL_CHANS = &
&        S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_AEROSOL_CHANS(I__TEST)
   I__AEROSOL_CHANS => S__CLOUD_DETECT_SETUP(K__SENSOR) % &
&        N__AEROSOL_CHANS(1:I__NUM_AEROSOL_CHANS,I__TEST)
   ALLOCATE(Z_TBM(I__NUM_AEROSOL_CHANS))
   ALLOCATE(I__NUMFOUNDCHANS_1(I__NUM_AEROSOL_CHANS))

   DO I__TB=1, I__NUM_AEROSOL_CHANS
      I__NUMFOUNDCHANS_1(I__TB)=0
      Z_TBM(I__TB)=0
   ENDDO

   DO I__K=1,K__NCHANS
      IF (P__OBSBTS(I__K) <= 0.) CYCLE
      DO J=1, 11
         DO I__TB=1, I__NUM_AEROSOL_CHANS
            I__M = I__AEROSOL_CHANS(I__TB)-6+J
            IF (I__M == K__CHANID(I__K)) THEN
               Z_TBM(I__TB) = Z_TBM(I__TB)+P__OBSBTS(I__K)
               I__NUMFOUNDCHANS_1(I__TB) = I__NUMFOUNDCHANS_1(I__TB)+1
            ENDIF
         ENDDO
      ENDDO
   ENDDO
   
   DO I__TB=1, I__NUM_AEROSOL_CHANS
      IF(I__NUMFOUNDCHANS_1(I__TB)==0) CYCLE TESTLOOP2
      Z_TBM(I__TB) = Z_TBM(I__TB)/I__NUMFOUNDCHANS_1(I__TB)
   ENDDO

   Z_DIFF_AEROSOL1=Z_TBM(1)-Z_TBM(3)
   Z_DIFF_AEROSOL2=Z_TBM(2)-Z_TBM(4)
   Z_DIFF_AEROSOL3=Z_TBM(5)-Z_TBM(4)

   I__AEROSOL=0
   I__CLOUD=0
   IF (Z_DIFF_AEROSOL1 <= 0.2) I__AEROSOL=I__AEROSOL+1
   IF (Z_DIFF_AEROSOL2 <= -1.7) I__AEROSOL=I__AEROSOL+1
      
   IF (I__AEROSOL==2)  LD__AEROSOLPRESENT= .TRUE.

END DO TESTLOOP2
END IF

DEALLOCATE(Z__X)
DEALLOCATE(Z__Y)
NULLIFY(I__AEROSOL_CHANS)
NULLIFY(Z__AEROSOL_ABSCISSAE)

IF (LHOOK) CALL DR_HOOK('AEROSOL_DETECT',1,ZHOOK_HANDLE)

END SUBROUTINE AEROSOL_DETECT
