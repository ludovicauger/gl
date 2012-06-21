SUBROUTINE csvarbc
!-----------------------------------------------------------------------
!   CSVARBC - Cold start for variational bias correction
!
!   Purpose.
!   --------
!   This routine deactivates the 'old' air-mass dependent bias 
!   correction and turns on the variational bias correction instead,
!   and handles cold-start parameter initialization.
!
!   Interface.
!   ----------
!   CALL csvarbc ()
!
!   Implicit input:
!      yvarbc
!      satgrp_table      
!
!   Implicit output:
!      yvarbc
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
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomvarbc, ONLY : yvarbc, mxnpred, prednorm, ncs_config
USE yomtvrad, ONLY : satgrp_table, nsatgrp, msensor_airs, airschan 
USE yomlun  , ONLY : nulout
USE yomancs , ONLY : rmdi

IMPLICIT NONE

INTEGER(KIND=JPIM) :: j, ich, ix, jch, ip, jp
INTEGER(KIND=JPIM) :: iseries, isatid, isubtype, isensor
LOGICAL            :: llprint, llcs
REAL(KIND=JPRB)    :: zhook_handle

REAL(KIND=JPRB),    ALLOCATABLE :: zbccoef(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: iairsx(:)

#include "abor1.intfb.h"
#include "prvarbc.intfb.h"

IF (lhook) CALL dr_hook('CSVARBC',0,zhook_handle)

ALLOCATE(zbccoef(0:mxnpred),iairsx(maxval(airschan)))

! Get indices of AIRS channels

DO ich = 1, SIZE(airschan)
  iairsx(airschan(ich)) = ich
ENDDO

llprint = .false.
DO j = 1, nsatgrp
  isensor = satgrp_table(j)%sensor
  DO ich = 1, satgrp_table(j)%nrtchannels
    ix = satgrp_table(j)%varbc_ix(ich)
    IF (ix==0) CYCLE

    iseries  = satgrp_table(j)%rtseries_ix
    isatid   = satgrp_table(j)%rtid_ix
    isubtype = satgrp_table(j)%rtsubtype_ix
    jch      = satgrp_table(j)%rtchan_list(ich)
    if (isensor==MSENSOR_AIRS) jch = iairsx(jch)

!   Get predictor coefficients loaded from file and replace them
!   by zeros - this effectively turns off the air-mass-dependent 
!   component of GETBIAS
!   ------------------------------------------------------------ 
    CALL getbccoef(zbccoef,mxnpred,iseries,isatid,isubtype,jch)
    WRITE(nulout,'(a,i4)') &
     & 'CSVARBC: Zeroing GETBIAS predictor coefficients for group ', ix  

!   See if any parameters in this group are undefined (RMDI)
!   --------------------------------------------------------
    llcs = .false.
    DO ip = 1, yvarbc(ix)%nparam
      IF (yvarbc(ix)%params(ip)==RMDI) llcs = .true.
    ENDDO

    IF (llcs) THEN

!     Cold start for this group
!     -------------------------
      IF (ncs_config==0) THEN

!       Initialise to zero
!       ------------------
        yvarbc(ix)%params = 0.0_JPRB
        WRITE(nulout,'(a,i4,a,i1)') &
         & 'CSVARBC: Zeroing bias parameters for group ', ix

      ELSEIF (ncs_config==1) THEN

!       Use predictor coefficients returned by GETBCCOEF 
!       ------------------------------------------------
        IF (SIZE(prednorm,1)==1) THEN

!         scale using global mean predictor values
!         ----------------------------------------
          DO ip = 1, yvarbc(ix)%nparam
            jp = yvarbc(ix)%predcs(ip)
            yvarbc(ix)%params(ip) = zbccoef(jp)*prednorm(1,jp)
          ENDDO

        ELSEIF (SIZE(prednorm,1)==2) THEN

!         Scale using global mean and stdv of predictors.
!         This only works if the first predictor is p0 (constant)
!         ------------------------------------------------
          IF (yvarbc(ix)%predcs(1)/=0) &
            & CALL ABOR1('CSVARBC: First bias predictor must be p0 (constant)')

          yvarbc(ix)%params(1) = zbccoef(0)
          DO ip = 2, yvarbc(ix)%nparam
            jp = yvarbc(ix)%predcs(ip)
            yvarbc(ix)%params(ip) = zbccoef(jp)*prednorm(2,jp)
            yvarbc(ix)%params( 1) = yvarbc(ix)%params(1) &
                                & + zbccoef(jp)*prednorm(1,jp)
          ENDDO

        ENDIF

        WRITE(nulout,'(a,i4)') &
          & 'CSVARBC: Adopting GETBIAS predictor coefficients for group ', ix

      ENDIF

!     quality control
!     ---------------
      IF (ABS(SUM(yvarbc(ix)%params))>30.0_JPRB) THEN 
        yvarbc(ix)%params = 0.0_JPRB
        WRITE(nulout,'(a,i4,a,i1)') &
         & 'CSVARBC: Zeroing bias parameters for group ', ix
      ENDIF

      yvarbc(ix)%param0 = yvarbc(ix)%params
      yvarbc(ix)%param5 = yvarbc(ix)%params

      llprint = .true.

    ENDIF

  ENDDO
ENDDO

! (Re-)print the table

IF (llprint) CALL prvarbc(1)

IF (lhook) CALL dr_hook('CSVARBC',1,zhook_handle)

END SUBROUTINE csvarbc
