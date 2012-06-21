SUBROUTINE radtrbtl (kset, kgrp, kmxcount, kcount, ppobs, kdlen, klen, &
                       & ppres, ptpp5, pqpp5, pts5, &
                       & pus5, pvs5, klev, pbias, LDMASK_VARBC )  
!-----------------------------------------------------------------------
!   RADTRBTL - Tangent Linear of Radiative transfer bias
!
!   Purpose. 
!   --------
!   Compute radiative transfer bias based on a linear predictor model.
!
!   Interface.
!   ----------
!   CALL SUBROUTINE radtrb (kgrp, kmxcount, kcount, ppobs, kdlen, klen, &
!                               & ppres, ptpp5, pqpp5, pts5, klev, pbias )
!
!   Input arguments: 
!      kset     = Number (numero) of the obs set to be treated
!      kgrp     = satgrp_table index
!      kmxcount = maximum number of data per obs
!      kcount   = actual number of data for each obs
!      ppobs    = channel numbers (offset for RTTOV)
!      kdlen    = first dimension: maximum number of obs
!      klen     = actual number of obs (profiles)
!      ppres    = pressure levels
!      ptpp5    = model temperatures
!      pqpp5    = model humidities
!      pts5     = model surface temperatures
!      pus5     = model surface u-wind
!      pvs5     = model surface v-wind
!      klev     = number of pressure levels
!      LDMASK_VARBC = masking for VARBC parameters update
!              
!   Output arguments:
!      pbias    = bias estimates
!
!   Implicit input:  
!      YVARBC
!
!   Externals.
!   ----------
!      biaspred - calculates bias predictors
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!        T.Auligne :  01-04-04 Created TL from RADTRB
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook,  ONLY : lhook, dr_hook
USE yomtvrad, ONLY : satgrp_table
USE YOMVARBC, ONLY : YVARBC, JPMXNPRED

IMPLICIT NONE

! Arguments

INTEGER(KIND=JPIM),INTENT(IN)  :: kset
INTEGER(KIND=JPIM),INTENT(IN)  :: kmxcount 
INTEGER(KIND=JPIM),INTENT(IN)  :: kdlen 
INTEGER(KIND=JPIM),INTENT(IN)  :: klev 
INTEGER(KIND=JPIM),INTENT(IN)  :: kgrp 
INTEGER(KIND=JPIM),INTENT(IN)  :: kcount(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: ppobs(kdlen,kmxcount) 
INTEGER(KIND=JPIM),INTENT(IN)  :: klen 
REAL(KIND=JPRB)   ,INTENT(IN)  :: ppres(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: ptpp5(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pqpp5(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pts5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pus5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pvs5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: pbias(kdlen,kmxcount) 
LOGICAL           ,INTENT(IN)  :: LDMASK_VARBC(kdlen)

! Local arrays

REAL(KIND=JPRB), ALLOCATABLE   :: zpred(:,:)         ! predictor values
REAL(KIND=JPRB)                :: zbeta(0:JPMXNPRED)   ! predictor coefficients
INTEGER(KIND=JPIM)             :: ipred(1:JPMXNPRED+1) ! predictor selection

! Etc.

INTEGER(KIND=JPIM) :: ich, ichrt, ipf, ibd, ix
INTEGER(KIND=JPIM) :: inparam, inpred
REAL(KIND=JPRB)    :: zhook_handle

#include "biaspred.intfb.h"

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook('RADTRB',0,zhook_handle)
pbias(1:kdlen,1:kmxcount) = 0.0_JPRB

! Check if there is anything to do
! --------------------------------
IF (ALL(satgrp_table(kgrp)%varbc_ix==0)) THEN
    IF (lhook) CALL dr_hook('RADTRB',1,zhook_handle)
    RETURN
ENDIF

! Precompute all predictors that may be needed
! --------------------------------------------
inpred = JPMXNPRED
ALLOCATE(zpred(0:inpred,klen))
CALL biaspred (kset,kdlen, klen, ppres, ptpp5, pqpp5, &
            &  pts5, pus5, pvs5, klev, inpred, zpred)

! For each channel, search the data and compute the bias
! ------------------------------------------------------
DO ich = 1, satgrp_table(kgrp)%nrtchannels

  ix = satgrp_table(kgrp)%varbc_ix(ich)
  IF (ix==0) CYCLE        ! no bias correction on this channel
  ichrt = satgrp_table(kgrp)%rtchan_list(ich)  ! RTTOV channel number

  DO ibd = 1, kmxcount    ! search ppobs for this channel number
    DO ipf = 1, klen
      IF (ibd>kcount(ipf)) CYCLE
      IF (NINT(ppobs(ipf,ibd))==ichrt) THEN   ! found it

        zbeta(0:inpred)         = 0.0_JPRB
        inparam                 = YVARBC(ix)%NPARAM
        ipred(1:inparam)        = YVARBC(ix)%NPREDCS(1:inparam)
        zbeta(ipred(1:inparam)) = YVARBC(ix)%APARAMS(1:inparam)

        IF (LDMASK_VARBC(ipf)) &
        & pbias(ipf,ibd) = SUM(zbeta(0:inpred)*zpred(0:inpred,ipf))

      ENDIF
    ENDDO
  ENDDO

ENDDO

DEALLOCATE(zpred)
IF (lhook) CALL dr_hook('RADTRB',1,zhook_handle)

END SUBROUTINE radtrbtl
