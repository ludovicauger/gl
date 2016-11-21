SUBROUTINE AEROSOL_DETECT (&
&    K__SENSOR,     &
&    K__NCHANS,     &
&    K__CHANID,     &  
&    P__OBSBTs,     &
&    K__AER_FLAG)

!**** Aerosol Detection
!        A. Collard  ECMWF 17/05/06   

!     PURPOSE
!     -------
!        Look for aerosol signal in AIRS/IASI radiances

!**   INTERFACE
!     ---------
!        aerosol_detect is called from hretr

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
!     06/10/15  Code change for all IR J. Letertre-Danczak 

USE PARKIND1,  ONLY : JPIM     ,JPRB
USE YOMHOOK,   ONLY : LHOOK,   DR_HOOK
USE YOMAERDET, ONLY : S__Aerosol_Detect_Setup
USE YOMLUN,    ONLY : NULOUT   


IMPLICIT NONE

! Subroutine arguments

INTEGER(KIND=JPIM),INTENT(IN)    :: K__SENSOR             ! sensor
INTEGER(KIND=JPIM),INTENT(IN)    :: K__NCHANS             ! no. of channels 
INTEGER(KIND=JPIM),INTENT(IN)    :: K__CHANID(K__NCHANS)  ! Channel IDs
REAL(KIND=JPRB)   ,INTENT(IN)    :: P__OBSBTS(K__NCHANS)  ! Observed radiances
INTEGER(KIND=JPIM),INTENT(OUT)   :: K__AER_FLAG           ! aerosol flags

! Local variables

INTEGER(KIND=JPIM)           :: J, I__TB, I__K, I__Test
INTEGER(KIND=JPIM)           :: I__MaxChans
INTEGER(KIND=JPIM)           :: I__Num_Aerosol_Chans
INTEGER(KIND=JPIM)           :: I__Aerosol

INTEGER(KIND=JPIM), POINTER  :: I__Aerosol_Chans(:)
INTEGER(KIND=JPIM)           :: I__M
INTEGER(KIND=JPIM)           :: I__Mean_Aerosol_Chans

REAL(KIND=JPRB)              :: Z_DIFF_Aerosol
REAL(KIND=JPRB), POINTER     :: Z__TBD(:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_TBM(:)

INTEGER(KIND=JPIM), ALLOCATABLE :: I__NumFoundChans_1(:)
INTEGER(KIND=JPIM)              :: I__Mean2_Aerosol_Chans

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------
! Initialise
!-----------------------------------

IF (LHOOK) CALL DR_HOOK('AEROSOL_DETECT',0,ZHOOK_HANDLE)

I__MaxChans = &
&      MAXVAL(S__Aerosol_Detect_Setup(K__SENSOR) % N__Num_Aerosol_Chans(:))

!-----------------------------------
! Loop through tests
!-----------------------------------
ALLOCATE(Z_TBM(I__MaxChans))
ALLOCATE(I__NumFoundChans_1(I__MaxChans))
I__Aerosol=0

TestLoop : DO I__Test = &
&                1, S__Aerosol_Detect_Setup(K__SENSOR) % N__Num_Aerosol_Tests

   I__Num_Aerosol_Chans = &
&        S__Aerosol_Detect_Setup(K__SENSOR) % N__Num_Aerosol_Chans(I__Test)
   I__Aerosol_Chans => S__Aerosol_Detect_Setup(K__SENSOR) % &
&        N__Aerosol_Chans(I__Test,1:I__Num_Aerosol_Chans) 
   Z__TBD => S__Aerosol_Detect_Setup(K__SENSOR) % &
&        R__Aerosol_TBD(I__Test,1:I__Num_Aerosol_Chans)
   I__Mean_Aerosol_Chans = S__Aerosol_Detect_Setup(K__SENSOR) % &
&        N__Mean_Aerosol_Chans 
   I__Mean2_Aerosol_Chans = int(I__Mean_Aerosol_Chans/2)+1

   DO I__TB=1, I__Num_Aerosol_Chans
      I__NumFoundChans_1(I__TB)=0
      Z_TBM(I__TB)=0
   ENDDO

   DO I__K=1,K__NCHANS
      IF (P__OBSBTS(I__K) <= 0.) CYCLE
      DO I__TB=1, I__Num_Aerosol_Chans
         DO J=1, I__Mean_Aerosol_Chans
            I__M = I__Aerosol_Chans(I__TB)-I__Mean2_Aerosol_Chans+J
            IF (I__M == K__CHANID(I__K)) THEN
               Z_TBM(I__TB) = Z_TBM(I__TB)+P__OBSBTS(I__K)
               I__NumFoundChans_1(I__TB) = I__NumFoundChans_1(I__TB)+1
            ENDIF
         ENDDO
      ENDDO
   ENDDO
   
   DO I__TB=1, I__Num_Aerosol_Chans
      IF(I__NumFoundChans_1(I__TB)==0) CYCLE TestLoop
      Z_TBM(I__TB) = Z_TBM(I__TB)/I__NumFoundChans_1(I__TB)
   ENDDO

   Z_DIFF_Aerosol=Z_TBM(1)-Z_TBM(2)
   IF (Z_DIFF_Aerosol <= Z__TBD(1)) I__Aerosol=I__Aerosol+1
   Z_DIFF_Aerosol=Z_TBM(3)-Z_TBM(4)
   IF (Z_DIFF_Aerosol <= Z__TBD(2)) I__Aerosol=I__Aerosol+1

ENDDO TestLoop
      
IF (I__Aerosol==2)  K__AER_FLAG=1


DEALLOCATE(Z_TBM,I__NumFoundChans_1)
NULLIFY(I__Aerosol_Chans)
NULLIFY(Z__TBD)

IF (LHOOK) CALL DR_HOOK('AEROSOL_DETECT',1,ZHOOK_HANDLE)

END SUBROUTINE AEROSOL_DETECT
