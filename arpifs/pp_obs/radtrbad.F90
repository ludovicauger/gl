SUBROUTINE radtrbad (kset, kgrp, kmxcount, kcount, ppobs, kdlen, klen, &
                       & ppres, ptpp5, pqpp5, pts5, &
                       & pus5, pvs5, klev, pbias, LDMASK_VARBC )  
!-----------------------------------------------------------------------
!   RADTRBAD - Adjoint of radiative transfer bias
!
!   Purpose. 
!   --------
!   Compute radiative transfer bias based on a linear predictor model.
!
!   Interface.
!   ----------
!   CALL SUBROUTINE radtrbad (kset, kgrp, kmxcount, kcount, ppobs, kdlen, klen, &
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
!        P.Burton :  29-09-04 LVARBC cleanup
!        P.Burton    04/09/09 : Fix reproducibility of sat. bias correction
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook,  ONLY : lhook, dr_hook
USE yomtvrad, ONLY : satgrp_table
USE yomvarbc, ONLY : YVARBC, JPMXNPRED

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
REAL(KIND=JPRB)   ,INTENT(IN)  :: pbias(kdlen,kmxcount) 
LOGICAL           ,INTENT(IN)  :: LDMASK_VARBC(kdlen)

! Local arrays

REAL(KIND=JPRB), ALLOCATABLE   :: zpred(:,:)         ! predictor values
INTEGER(KIND=JPIM)             :: ipred(1:JPMXNPRED+1) ! predictor selection

! Etc.

INTEGER(KIND=JPIM) :: ich, ichrt, ipf, ibd, ix
INTEGER(KIND=JPIM) :: inparam, inpred
REAL(KIND=JPRB)    :: zhook_handle

#include "biaspred.intfb.h"

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook('RADTRBAD',0,zhook_handle)

! Check if there is anything to do
! --------------------------------
IF (ALL(satgrp_table(kgrp)%varbc_ix==0)) THEN
    IF (lhook) CALL dr_hook('RADTRBAD',1,zhook_handle)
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
  inparam = YVARBC(IX)%NPARAM

  IF (inparam > 0) THEN
    DO ibd = 1, kmxcount    ! search ppobs for this channel number
      DO ipf = 1, klen
        IF (ibd>kcount(ipf)) CYCLE
        IF (NINT(ppobs(ipf,ibd))==ichrt) THEN   ! found it

          ipred(1:inparam)        = YVARBC(ix)%NPREDCS(1:inparam) 

          IF (LDMASK_VARBC(ipf)) THEN
            YVARBC(ix)%APARCOM(1:inparam,kset) = &
             & YVARBC(ix)%APARCOM(1:inparam,kset) &
             & + pbias(ipf,ibd)*zpred(ipred(1:inparam),ipf)
          ENDIF

        ENDIF
      ENDDO
    ENDDO
  ENDIF

ENDDO

DEALLOCATE(zpred)
IF (lhook) CALL dr_hook('RADTRBAD',1,zhook_handle)

END SUBROUTINE radtrbad
