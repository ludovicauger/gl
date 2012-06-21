SUBROUTINE csvarbc
!-----------------------------------------------------------------------
!   CSVARBC - Cold start for variational bias correction
!
!   Purpose.
!   --------
!   This routine handles cold-start parameter initialization 
!   Interface.
!   ----------
!   CALL csvarbc ()
!
!   Implicit input:
!      YVARBC
!      satgrp_table      
!
!   Implicit output:
!      YVARBC
!
!   Externals.
!   ----------
!   GETBCCOEF - returns off-line bias coefficients and sets them to zero
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!   D.Dee & T. Auligne 19/04/2006 Implement option 2 deferred to fgchk
!   T. Auligne 10/01/2007 Do not interact with Harris & Kelly correction
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomvarbc, ONLY : YVARBC, JPMXNPRED, PPREDNORM, NCS_CONFIG, LCS, &
                   & AOMF, ZBIN, MPREDXHST
USE yomtvrad, ONLY : satgrp_table, nsatgrp, msensor_airs, airschan, &
                   & MSENSOR_CHANOFFL, CHSENSOR,                    &
                   & MSENSOR_AMSRE, MSENSOR_TMI, MSENSOR_SSMIS
USE yomlun  , ONLY : nulout
USE yomancs , ONLY : rmdi

IMPLICIT NONE

INTEGER(KIND=JPIM) :: j, ich, ix, ip, jp
INTEGER(KIND=JPIM) :: isensor
REAL(KIND=JPRB)    :: zhook_handle

#include "abor1.intfb.h"

IF (lhook) CALL dr_hook('CSVARBC',0,zhook_handle)

DO j = 1, nsatgrp
  isensor = satgrp_table(j)%sensor
  DO ich = 1, satgrp_table(j)%nrtchannels
    ix = satgrp_table(j)%varbc_ix(ich)
    IF (ix==0) CYCLE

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

        CALL ABOR1('CSVARBC: Coldstart from old-style bias files not supported any more '//  &
         & TRIM(CHSENSOR(isensor)))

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

IF (lhook) CALL dr_hook('CSVARBC',1,zhook_handle)

END SUBROUTINE csvarbc
