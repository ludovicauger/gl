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
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomvarbc, ONLY : YVARBC, JPMXNPRED, PPREDNORM, NCS_CONFIG
USE yomtvrad, ONLY : satgrp_table, nsatgrp, msensor_airs, airschan, &
                   & MSENSOR_CHANOFFL 
USE yomlun  , ONLY : nulout
USE yomancs , ONLY : rmdi

IMPLICIT NONE

INTEGER(KIND=JPIM) :: j, ich, ix, jch, ip, jp
INTEGER(KIND=JPIM) :: iseries, isatid, isubtype, isensor
INTEGER(KIND=JPIM) :: ICHOFF
LOGICAL            :: llprint, llcs
REAL(KIND=JPRB)    :: zhook_handle

REAL(KIND=JPRB),    ALLOCATABLE :: zbccoef(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: iairsx(:)

#include "abor1.intfb.h"
#include "prvarbc.intfb.h"

IF (lhook) CALL dr_hook('CSVARBC',0,zhook_handle)

ALLOCATE(zbccoef(0:JPMXNPRED),iairsx(maxval(airschan)))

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
    ICHOFF=MSENSOR_CHANOFFL(ISENSOR)

!   Get predictor coefficients loaded from file and replace them
!   by zeros - this effectively turns off the air-mass-dependent 
!   component of GETBIAS
!   ------------------------------------------------------------ 
    CALL getbccoef(zbccoef,JPMXNPRED,iseries,isatid,isubtype,jch,ICHOFF)
    WRITE(nulout,'(a,i4)') &
     & 'CSVARBC: Zeroing GETBIAS predictor coefficients for group ', ix  

!   See if any parameters in this group are undefined (RMDI)
!   --------------------------------------------------------
    llcs = (ANY(YVARBC(ix)%APARAMS(1:YVARBC(ix)%NPARAM)==RMDI))

    IF (llcs) THEN

!     Cold start for this group
!     -------------------------
      IF (NCS_CONFIG==0) THEN

!       Initialise to zero
!       ------------------
        YVARBC(ix)%APARAMS = 0.0_JPRB
        WRITE(nulout,'(a,i4,a,i1)') &
         & 'CSVARBC: Zeroing bias parameters for group ', ix

      ELSEIF (NCS_CONFIG==1) THEN

!       Use predictor coefficients returned by GETBCCOEF 
!       ------------------------------------------------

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

      llprint = .true.

    ENDIF

  ENDDO
ENDDO

! (Re-)print the table

IF (llprint) CALL prvarbc(1)

IF (lhook) CALL dr_hook('CSVARBC',1,zhook_handle)

END SUBROUTINE csvarbc
