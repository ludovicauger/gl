SUBROUTINE csvarbc
!-----------------------------------------------------------------------
!   CSVARBC - Cold start for variational bias correction

!   Purpose.
!   --------
!   This routine handles cold-start parameter initialization and if 
!   needed deactivates the 'old' air-mass dependent bias correction.

!   Interface.
!   ----------
!   CALL csvarbc ()

!   Implicit input:
!      YVARBC
!      satgrp_table      

!   Implicit output:
!      YVARBC

!   Externals.
!   ----------
!   GETBCCOEF - returns off-line bias coefficients and sets them to zero

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!   D.Dee & T. Auligne 19/04/2006 Implement option 2 deferred to fgchk
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomvarbc, ONLY : YVARBC, JPMXNPRED, PPREDNORM, NCS_CONFIG, LCS, &
                   & AOMF, ZBIN, MPREDXHST
USE yomtvrad, ONLY : satgrp_table, nsatgrp, msensor_airs, airschan, &
                   & MSENSOR_IASI, IASICHAN,                        &
                   & MSENSOR_CHANOFFL, CHSENSOR,                    &
                   & MSENSOR_AMSRE, MSENSOR_TMI, MSENSOR_SSMIS
USE yomlun  , ONLY : nulout
USE yomancs , ONLY : rmdi

IMPLICIT NONE

INTEGER(KIND=JPIM) :: j, ich, ix, jch, ip, jp, ichindex
INTEGER(KIND=JPIM) :: iseries, isatid, isubtype, isensor
INTEGER(KIND=JPIM) :: ICHOFF
REAL(KIND=JPRB)    :: zhook_handle

REAL(KIND=JPRB),    ALLOCATABLE :: zbccoef(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: iairsx(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: iiasix(:)

#include "abor1.intfb.h"

IF (lhook) CALL dr_hook('CSVARBC',0,zhook_handle)

ALLOCATE(zbccoef(0:JPMXNPRED),iairsx(maxval(airschan)), &
  & iiasix(maxval(iasichan)))

! Get indices of AIRS channels

DO ich = 1, SIZE(airschan)
  iairsx(airschan(ich)) = ich
ENDDO

! Get indices of IASI channels

DO ich = 1, SIZE(iasichan)
  iiasix(iasichan(ich)) = ich
ENDDO

DO j = 1, nsatgrp
  isensor = satgrp_table(j)%sensor
  DO ich = 1, satgrp_table(j)%nrtchannels
    ix = satgrp_table(j)%varbc_ix(ich)
    IF (ix==0) CYCLE

    iseries  = satgrp_table(j)%rtseries_ix
    isatid   = satgrp_table(j)%rtid_ix
    isubtype = satgrp_table(j)%rtsubtype_ix
    jch      = satgrp_table(j)%rtchan_list(ich)
    SELECT CASE(isensor)
      CASE (MSENSOR_AIRS)
        ichindex = iairsx(jch)
      CASE (MSENSOR_IASI)
        ichindex = iiasix(jch)
      CASE DEFAULT
        ichindex = jch
    END SELECT    
    ICHOFF=MSENSOR_CHANOFFL(ISENSOR)

!   Get predictor coefficients loaded from file and replace them
!   by zeros - this effectively turns off the air-mass-dependent 
!   component of GETBIAS
!   ------------------------------------------------------------ 
    IF(      isensor /= MSENSOR_AMSRE .AND. isensor /= MSENSOR_TMI &
      & .AND. isensor /= MSENSOR_SSMIS .AND. isensor /= MSENSOR_IASI)THEN
      CALL getbccoef(zbccoef,JPMXNPRED,iseries,isatid,isubtype,ichindex,ICHOFF)
      WRITE(nulout,'(a,i4)') &
       & 'CSVARBC: Zeroing GETBIAS predictor coefficients for group ', ix 
    ENDIF 

!   See if this group needs to be cold-started
!   ------------------------------------------

    IF (lcs(ix) .OR. (ANY(YVARBC(ix)%APARAMS==RMDI)) ) THEN 

!     Cold start for this group
!     -------------------------
      IF (NCS_CONFIG==0) THEN

!       Initialise to zero
!       ------------------
        YVARBC(ix)%APARAMS = 0.0_JPRB
        WRITE(nulout,'(a,i4,a,i1)') &
         & 'CSVARBC: Bias parameters set to zero for group ', ix

      ELSEIF (NCS_CONFIG==1) THEN

!       Use predictor coefficients returned by GETBCCOEF 
!       ------------------------------------------------

        IF(isensor == MSENSOR_AMSRE .OR. isensor == MSENSOR_TMI .OR. &
          & isensor == MSENSOR_IASI)THEN
          CALL ABOR1('CSVARBC: No old-style bias files available for '//  &
           & TRIM(CHSENSOR(isensor)))
        ENDIF

!       Scale using global mean and stdv of predictors.
!       This only works if the first predictor is p0 (constant)
!       ------------------------------------------------
        IF (YVARBC(ix)%NPREDCS(1)/=0) &
          & CALL ABOR1('CSVARBC: First bias predictor must be p0 (constant)')

        YVARBC(ix)%APARAMS(1) = zbccoef(0)
        DO ip = 2, YVARBC(ix)%NPARAM
          jp = YVARBC(ix)%NPREDCS(ip)
          YVARBC(ix)%APARAMS(ip) = zbccoef(jp)*PPREDNORM(2,jp)
          YVARBC(ix)%APARAMS( 1) = YVARBC(ix)%APARAMS(1) &
                                & + zbccoef(jp)*PPREDNORM(1,jp)
        ENDDO

        WRITE(nulout,'(a,i4)') &
          & 'CSVARBC: Adopting GETBIAS predictor coefficients for group ', ix

      ELSEIF (NCS_CONFIG==2) THEN
      
!       Use the mode of the first-guess departures 
!       ------------------------------------------     
        IF (SUM(MPREDXHST(IX,:))>0) THEN   ! Histogram of uncorrected departures is defined
          YVARBC(ix)%APARAMS(:)   = 0.0_JPRB
          YVARBC(ix)%APARAMS(1:1) = MAXLOC(MPREDXHST(IX,:))*ZBIN - AOMF 
          
          WRITE(nulout,'(a,i4,a,i1)') &
          & 'CSVARBC: Bias parameters set to the mode of uncorrected departures for group ', ix
        ELSE
          YVARBC(ix)%APARAMS(:) = RMDI
        ENDIF    
        
      ENDIF

!     quality control
!     ---------------
      IF (ABS(SUM(YVARBC(ix)%APARAMS))>=999.0_JPRB) THEN 
        YVARBC(ix)%APARAMS = RMDI
        WRITE(nulout,'(a,i4,a,i1)') &
        & 'CSVARBC: Setting to RMDI bias parameters for group ', ix
      ELSEIF (ABS(SUM(YVARBC(ix)%APARAMS))>30.0_JPRB) THEN
        YVARBC(ix)%APARAMS = 0.0_JPRB
        WRITE(nulout,'(a,i4,a,i1)') &
         & 'CSVARBC: Zeroing bias parameters for group ', ix
      ENDIF
	      
      YVARBC(ix)%APARAM0 = YVARBC(ix)%APARAMS
      YVARBC(ix)%APARAM5 = YVARBC(ix)%APARAMS

    ENDIF

  ENDDO
ENDDO

DEALLOCATE(zbccoef,iairsx,iiasix)

IF (lhook) CALL dr_hook('CSVARBC',1,zhook_handle)

END SUBROUTINE csvarbc
