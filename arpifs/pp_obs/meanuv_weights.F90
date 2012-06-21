SUBROUTINE MEANUV_WEIGHTS(KDLEN,KLEN,KDCOUNT,KLEV,COBS_OPER,PTAU,PVPOBS,PPRES,&
 &                        PSIGMA,PW)

!**** *MEANUV_WEIGHTS*   Calculate weights for SATOB/AMV obs operator
!
!  N. Bormann     19/02/2001    ECMWF
!
!     PURPOSE
!     -------
!
!     Calculates the weights used in the observation operator for
!     SATOB/AMVs. 
!
!**   INTERFACE
!     ---------
!     *CALL* *MEANUV_WEIGHTS
!     WHERE KDLEN  = First dimension: Max number of members in set
!           KLEN   = Actual number of members
!           KDCOUNT = Second dimension (Data per observations)
!           KLEV   = Number of pressure levels
!           COBS_OPER= Method used for weight calculation
!           PTAU   = Transmittances on RTTOV levels
!           PVPOBS = SATOB/AMV pressure
!           PPRES  = Pressure on model or RTTOV levels
!           PSIGMA = Sigma used for Gaussian
!           PW     = Weights (output)
!
!     MEANUV_WEIGHTS is called from HOP, HOPTL, HOPAD
!
!**   METHOD
!     ------
!     Gauss average:
!     Use a Gaussian function to calculate weights. Reduce weight
!     linearly to zero between 200 and 100 hPa, as there won't be
!     contribution above 100 hPa in SATOB/AMVs.
!
!     RT average:
!     Calculate weights corresponding to numerical approximation of
!     radiance integral (integral( B(T(tau)) * dtau )), from 
!     transmittances tau.
!
!**   EXTERNALS
!     --------- 
!
!**   MODIFICATIONS
!     -------------
!     Niels Bormann   2001/02/19: Original
!----------------------------------------------------------

#include "tsmbkind.h"

USE yomlun   , ONLY : nulout, nulerr

IMPLICIT none

! Arguments
INTEGER_M, INTENT(IN) :: KDLEN, KLEN       ! 1st dimension, number of obs
INTEGER_M, INTENT(IN) :: KDCOUNT           ! Data per observations
INTEGER_M, INTENT(IN) :: KLEV              ! Number of pressure levels
CHARACTER(LEN=16), INTENT(IN):: COBS_OPER  ! Method used for weight calculation
REAL_B, DIMENSION(KDLEN,KDCOUNT,KLEV), INTENT(IN) :: PTAU ! Transmittances
REAL_B, DIMENSION(KDLEN,KDCOUNT), INTENT(IN) :: PVPOBS ! Pressure of obs
REAL_B, DIMENSION(KDLEN,KLEV), INTENT(IN):: PPRES ! Pres. of model/RTTOV levels
REAL_B, INTENT(IN)                    :: PSIGMA  ! Sigma of Gaussian [Pa]
REAL_B, DIMENSION(KDLEN,KLEV), INTENT(OUT):: PW  ! Weights

! Local parameters 
REAL_B       :: ZMXNSIGMA = 3._JPRB

! Local variables
REAL_B       :: ZSIGMA
INTEGER_M    :: JOBS
!==================================================================
IF(KDCOUNT.GT.1)&
   &CALL ABOR1('MEANUV_WEIGHTS: MULTISPECTRAL WINDS NOT YET IMPLEMENTED')

PW = _ZERO_

SELECT CASE (TRIM(COBS_OPER))

!    1      Calculate weights for simple Gauss averaging
!           ============================================

  CASE ('Gauss average')
    DO JOBS=1, KLEN
      ! Adjust sigma (for lower levels)
      ZSIGMA = MAX(MIN(PSIGMA,(PPRES(JOBS,KLEV)-PVPOBS(JOBS,1))/ZMXNSIGMA), &
       & 1000._JPRB)
      ! Calculate Gaussian
      PW(JOBS,:) = EXP(-0.5_JPRB * ((PPRES(JOBS,:)-PVPOBS(JOBS,1))/ZSIGMA)**2)
      ! Reduce weights to 0 above 200 hPa
      PW(JOBS,:) = PW(JOBS,:) &                   
       &  * MAX(0._JPRB,MIN(1._JPRB,0.0001_JPRB*(PPRES(JOBS,:)-10000._JPRB)))
      ! Set weights to 0 for pressure levels outside ZMXNSIGMA ZSIGMAs 
      ! around p
      IF(ANY(ABS(PPRES(JOBS,:)-PVPOBS(JOBS,1)) <= ZMXNSIGMA*ZSIGMA))THEN
        WHERE(ABS(PPRES(JOBS,:)-PVPOBS(JOBS,1)) > ZMXNSIGMA*ZSIGMA) &
         &  PW(JOBS,:) = _ZERO_
      ENDIF
      ! Calculate integral over dp
      PW(JOBS,2:KLEV-1) = PW(JOBS,2:KLEV-1) &    
       &  * ( PPRES(JOBS,3:KLEV) - PPRES(JOBS,1:KLEV-2) )
      PW(JOBS,1)    = PW(JOBS,1) * ( PPRES(JOBS,2) - PPRES(JOBS,1) )
      PW(JOBS,KLEV) = PW(JOBS,KLEV) * ( PPRES(JOBS,KLEV) - PPRES(JOBS,KLEV-1) )
      ! Normalise weight
     IF(SUM(PW(JOBS,:))> _ZERO_)THEN
        PW(JOBS,:) = PW(JOBS,:) / SUM(PW(JOBS,:))
     ELSE
        WRITE(nulout,*) 'WARNING meanuv_weigths: Detected zero weights.'
        WRITE(nulout,*) PW(JOBS,:)
     ENDIF   
    END DO

!    2      Calculate weights from transmittances
!           (Note: PW are calculated so that we can write
!                  H(v-profile) = < PW , v-profile >)
!           ===================================================

  CASE ('RT average')

    DO JOBS = 1,KLEN
      PW(JOBS,2:KLEV-1) = PTAU(JOBS,1,1:KLEV-2) - PTAU(JOBS,1,3:KLEV)
      PW(JOBS,1)    = PTAU(JOBS,1,1) - PTAU(JOBS,1,2)
      PW(JOBS,KLEV) = PTAU(JOBS,1,KLEV-1) - PTAU(JOBS,1,KLEV)
      PW(JOBS,:) = PW(JOBS,:) / SUM(PW(JOBS,:))
    ENDDO

END SELECT

IF(ANY(PW < _ZERO_))THEN
  WRITE(NULOUT,*) 'MEANUV_WEIGHTS: Negative weight:'
  DO JOBS = 1,KLEN
    IF(ANY(PW(JOBS,:) < _ZERO_))THEN
      WRITE(NULOUT,*) jobs, PW(JOBS,:)
    ENDIF
  ENDDO
  CALL ABOR1('MEANUV_WEIGHTS: NEGATIVE WEIGHT')
ENDIF

RETURN
END SUBROUTINE
