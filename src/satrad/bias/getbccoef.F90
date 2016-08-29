SUBROUTINE GETBCCOEF(pbcf,knpred,kseries,ksatid,ksubtype,kchan,kchoff) 

!     ROUTINE.
!     --------
!     GETBCCOEF

!     PURPOSE.
!     --------
!     Routine called by CSVARBC to obtain predictor coefficients
!     to initialise the variational bias correction. Also sets
!     the predictor coefficients intended for GETBIAS to zero.
!     This effectively turns off the old air-mass dependent bias
!     correction based on static predictor coefficients.
!
!     INPUT.
!     ------
!     kseries  - satellite series index
!     ksatid   - satellite id index
!     ksubtype - satellite subtype
!     kchan    - rt channel number
!
!     OUTPUT.
!     ------
!     PBCF(0:knpred) - requested bias coefficients

!     AUTHOR.
!     -------
!     Dick Dee 2003-11-27

!     Modifications:
!     --------------
!      K. Yessad (July 2014): Move some variables.
!--------------------------------------------------------------

USE PARKIND1, ONLY : jpim, jprb 
USE YOMLUN  , ONLY : nulerr
USE YOMMP0  , ONLY : NPRINTLEV
USE COMBCOR , ONLY : nx, bccoef, jpsetupb

!--------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: kseries,ksatid,ksubtype,kchan,kchoff
INTEGER(KIND=JPIM), INTENT(IN)  :: knpred
REAL(KIND=JPRB),    INTENT(OUT) :: pbcf(0:knpred)

INTEGER(KIND=JPIM) :: ip, jp, jmx

!--------------------------------------------------------------

jmx = NX(kseries,ksatid,ksubtype)

!     Get requested coefficients
!     --------------------------
DO ip = 0, knpred
  jp = ip
  IF (kseries==2) THEN ! Different predictors for SSM/I
    IF (ip==3) jp = 2  ! T_skin
    IF (ip==4) jp = 3  ! Total column water
    IF (ip==7) jp = 4  ! Wind speed (10m)
  ENDIF
  IF (jp>jmx) THEN
    PBCF(ip) = 0.0
  ELSE
    IF (jp==0) jp = jmx+1 ! Constant
    IF (BCCOEF(kchan+kchoff,jp)%MSETUPBCC==JPSETUPB) THEN
      PBCF(ip) = BCCOEF(kchan+kchoff,jp)%DATACO(kseries,ksatid,ksubtype)
    ELSE
      IF (NPRINTLEV >= 1) THEN
        WRITE(NULERR,*) 'BCCOEF NOT ALLOCATED and NOT INITIALISED',&
         &   'FOR the channel',kchan,&
         &   'FOR the bias predictor',jp,&
         &   'FOR the number of satellite series ',kseries,&
         &   'FOR the number of satellite used by this serie ',ksatid,&
         &   'and FOR number of subtypes used by this serie ',ksubtype
      ENDIF
    ENDIF
  ENDIF
ENDDO
                      
!     Set original coefficients to zero
!     ---------------------------------
DO jp = 1, jmx+1
  IF (BCCOEF(kchan+kchoff,jp)%MSETUPBCC==JPSETUPB) THEN
      BCCOEF(kchan+kchoff,jp)%DATACO(kseries,ksatid,ksubtype) = 0.0_JPRB
  ELSE
      IF (NPRINTLEV >= 1) THEN
        WRITE(NULERR,*) 'BCCOEF NOT ALLOCATED and NOT INITIALISED',&
         &   'FOR the channel',kchan,&
         &   'FOR the bias predictor',jp,&
         &   'FOR the number of satellite series ',kseries,&
         &   'FOR the number of satellite used by this serie ',ksatid,&
         &   'and FOR number of subtypes used by this serie ',ksubtype
      ENDIF
  ENDIF
ENDDO

END SUBROUTINE GETBCCOEF
