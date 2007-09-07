SUBROUTINE radtrbad (kset, kgrp, kmxcount, kcount, ppobs, kdlen, klen, &
                       & ppres, ptpp5, pqpp5, pts5, &
                       & pus5, pvs5, pnvang, klev, kvisnir, plat, plon, pomf, &
                       & pbias)  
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
!      pnvang   = satellite nadir viewing angle
!      klev     = number of pressure levels
!      kvisnir  = AIRS Visible NearInfraRed cloud percentage
!      plat     = latitude in degrees
!      plon     = longitude in degrees
!      pomf     = observation minus first-guess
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
!        T.Auligne:  01-04-04 : Added masking option
!        T.Auligne:  09-12-05 : Included scan bias correction
!        T.Auligne   09-12-05 : Added Radiosonde mask option
!        T.Auligne   09-12-14 : Second metric for bias parameters update
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB, JPIB
USE yomhook,  ONLY : lhook, dr_hook
USE yomtvrad, ONLY : satgrp_table
USE YOMVAR, ONLY : LREPRO4DVAR
USE yomvarbc, ONLY : YVARBC, JPMXNPRED, NBINS, AOMF, ZBIN, &
                   & MPREDXHST, LCLDCOVER_AIRS, NCLDCOVER_AIRS,&
                   & LCONSTANT_VARBC, LMASKRS, IMASKRS ,LMODE
USE yomancs , ONLY : RMDI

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
REAL(KIND=JPRB)   ,INTENT(IN)  :: pnvang(kdlen) 
INTEGER(KIND=JPIM),INTENT(IN)  :: kvisnir(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: plat(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: plon(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: pomf(kdlen,kmxcount) 
REAL(KIND=JPRB)   ,INTENT(INOUT):: pbias(kdlen,kmxcount) 

! Local arrays

REAL(KIND=JPRB), ALLOCATABLE   :: zpred(:,:)           ! predictor values
INTEGER(KIND=JPIM)             :: ipred(1:JPMXNPRED+1) ! predictor selection
LOGICAL                        :: LLMASK(0:JPMXNPRED)  ! mask on bias update

! Etc.

INTEGER(KIND=JPIM) :: ich, ichrt, ipf, ibd, ix
INTEGER(KIND=JPIM) :: isensor, ichannl, inparam, inpred
REAL(KIND=JPRB)    :: znormalize, zalpha
REAL(KIND=JPRB)    :: ZMAX
REAL(KIND=JPRB)    :: zhook_handle
INTEGER(KIND=JPIM) :: ibin,II

#include "biaspred.intfb.h"
#include "abor1.intfb.h"

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook('RADTRBAD',0,zhook_handle)

! Check if there is anything to do
! --------------------------------
IF (ALL(satgrp_table(kgrp)%varbc_ix==0)) THEN
  IF (lhook) CALL dr_hook('RADTRBAD',1,zhook_handle)
  RETURN
ENDIF

! Precompute all predictors that may be needed
! -----------------------------
inpred = JPMXNPRED
ALLOCATE(zpred(0:inpred,klen))
CALL biaspred (kset,kdlen, klen, ppres, ptpp5, pqpp5, &
            &  pts5, pus5, pvs5, pnvang, klev, inpred, zpred)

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

          ipred(1:inparam) = YVARBC(ix)%NPREDCS(1:inparam) 
          isensor          = YVARBC(ix)%NSENSOR
          ichannl          = YVARBC(ix)%NCHANNL

          ! Masking
          !--------
          LLMASK(:) = .TRUE.
          !! Constant bias correction !!
          WHERE (LCONSTANT_VARBC(isensor,ichannl,:)) LLMASK(:)=.FALSE.
          !! AIRS VISNIR cloud cover mask !!
          WHERE ((LCLDCOVER_AIRS(isensor,ichannl,:)) .AND. & 
               & (kvisnir(ipf) > NCLDCOVER_AIRS)) &
               & LLMASK(:) = .FALSE.
          !! Radio-sonde mask !!
          WHERE ((LMASKRS(isensor,ichannl,:)) .AND. &
               & (IMASKRS(MOD(NINT(plon(ipf)),360)+1,NINT(90.0-plat(ipf))+1) == 0)) &
               & LLMASK(:) = .FALSE.
          
          ! Weighting with normalized histogram of departures
          ! -------------------------------------------------
          IF (LMODE(isensor,ichannl)) THEN
            IF ((pomf(ipf,ibd)/=RMDI) .AND. (SUM(MPREDXHST(ix,:))>0)) THEN
              ibin=NINT((pomf(ipf,ibd)+aomf)/zbin)         
              IF ((ibin>0).AND.(ibin<=nbins)) THEN
                znormalize=float(SUM(MPREDXHST(ix,:)**2)) / &
                         & float(SUM(MPREDXHST(ix,:)))
                zalpha = MPREDXHST(ix,ibin)/znormalize
              ELSE
                zalpha = 0.0_JPRB
              ENDIF
              pbias(ipf,ibd) = pbias(ipf,ibd) * zalpha
            ENDIF            
          ENDIF  
          IF(.NOT.LREPRO4DVAR)THEN
            WHERE (LLMASK(ipred(1:inparam))) &
              & YVARBC(ix)%APARCOM(1:inparam,kset) = &
              & YVARBC(ix)%APARCOM(1:inparam,kset)   &
              & + pbias(ipf,ibd)*zpred(ipred(1:inparam),ipf)
          ELSE
!
! For bit reproducible sum we do sum's in 64-bit integers - to guard
! against integer overflow we check in reals first. The reals have
! been scaled by 10**6 before summing.
!
            ZMAX=2*(1024_JPIB**6-1)
            DO II=1,inparam
              IF(LLMASK(II))THEN
                IF(YVARBC(ix)%IPARCOM(II,kset) &
                  & +1000000.0_JPRB*pbias(ipf,ibd)*zpred(ipred(II),ipf)  &
                                        & > ZMAX .OR. &
                  &YVARBC(ix)%IPARCOM(II,kset) &
                  & +1000000.0_JPRB*pbias(ipf,ibd)*zpred(ipred(II),ipf)  &
                                        & < -ZMAX)THEN
                   CALL ABOR1('RADTRBAD:SUM MAY EXCEED 64bit INTEGER LIMIT')
                ENDIF
                YVARBC(ix)%IPARCOM(II,kset) = &
                & YVARBC(ix)%IPARCOM(II,kset)   &
                & +INT(1000000.0_JPRB*pbias(ipf,ibd)*zpred(ipred(II),ipf))
              ENDIF
            ENDDO
          ENDIF
        ENDIF
      ENDDO
    ENDDO
  ENDIF

ENDDO

DEALLOCATE(zpred)
IF (lhook) CALL dr_hook('RADTRBAD',1,zhook_handle)

END SUBROUTINE radtrbad
