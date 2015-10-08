!****-------------------------------------------------------------------
!**** *ONEDVAR_RAINTB_RCV* - ONEDVAR LOAD BALANCING
!****-------------------------------------------------------------------
!     Purpose.      Receives 1D Var output where processing has
!                   been done by helper processes

!     Externals.
!     ----------
!       Called from EC_PHYS

!     Modifications.
!     --------------
!        A. Geer       22-Mar-2006  Include analysed 10m wind
!        A. Geer       23-Oct-2006  Check M1QN3 failure codes, info to ODB
!     ------------------------------------------------------------------

SUBROUTINE ONEDVAR_RAINTB_RCV(YDDIM, KSTART, KEND, KCOPROC, KT, &
 &      KID_DV     ,&! out: q/c indicator                         
 &      KIT_DV     ,&! out: no. of iterations  
 &      KIS_DV     ,&! out: no. of simulations 
 &      PEPSG      ,&! out: ratio of gradient norms = convergence test 
 &      KIM_DV     ,&! out: M1QN3 minimisation failure code (0 = OK)   
 &      PU_10M_AN  ,&! out: 2-d 10m u wind, AN
 &      PV_10M_AN  ,&! out: 2-d 10m v wind, AN  
 &      PRST_FG    ,&! out: 2-d strat. precip. @ sfc, FG
 &      PRCO_FG    ,&! out: 2-d conv.  precip. @ sfc, FG
 &      PRST_AN    ,&! out: 2-d strat. precip. @ sfc, AN
 &      PRCO_AN    ,&! out: 2-d conv.  precip. @ sfc, AN
 &      PTCWV_FG   ,&! out: 2-d total column water vapor, FG
 &      PTCWV_AN   ,&! out: 2-d total column water vapor, AN
 &      PTCWV_FG_ER,&! out: 2-d total column water vapor error
 &      PTCWV_AN_ER,&! out: 2-d total column water vapor error
 &      PCO        ,&! out: 2-d cost function ratio, Jo_1/Jo_n 
 &      PTB_FG     ,&! out: 3-d radiance, FG
 &      PTB_AN     ,&! out: 3-d radiance, AN
 &      PTB_ER     ,&! out: 3-d radiance, OBS-Err.
 &      PTB_BI     ,&! out: 3-d radiance, Bias 
 &      PTB_FG_3D  ,&! out: 3-d radiance, FG from 3D model clouds not 1D 
 &      P1DDIAG     )    ! out: cloud and rain diagnostics)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
 
USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARONEDVAR, ONLY: NMAX_CHANNELS
USE YOM_PTR_SSMI,ONLY : MFLDS_1DDIAG
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE MPL_MODULE,ONLY : MPL_RECV

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER (KIND=JPIM), INTENT (IN) :: KSTART, KEND, KCOPROC, KT
INTEGER (KIND=JPIM), INTENT (INOUT), DIMENSION (YDDIM%NPROMA)   :: KID_DV
INTEGER (KIND=JPIM), INTENT (  OUT), DIMENSION (YDDIM%NPROMA)   :: KIT_DV, KIS_DV, KIM_DV
REAL (KIND=JPRB), INTENT (  OUT), DIMENSION (YDDIM%NPROMA)   :: PEPSG

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YDDIM%NPROMA) ::&
    & PU_10M_AN  ,&! out: 2-d 10m u wind, AN
    & PV_10M_AN  ,&! out: 2-d 10m v wind, AN  
    & PTCWV_FG   ,&! out: 2-d TCWV, FG
    & PTCWV_AN   ,&! out: 2-d TCWV, AN
    & PTCWV_FG_ER,&! out: 2-d TCWV, FG-Error
    & PTCWV_AN_ER,&! out: 2-d TCWV, FG-Error
    & PRST_FG    ,&! out: 2-d strat. precip. @ sfc, FG
    & PRCO_FG    ,&! out: 2-d conv.  precip. @ sfc, FG
    & PRST_AN    ,&! out: 2-d strat. precip. @ sfc, AN
    & PRCO_AN    ,&! out: 2-d conv.  precip. @ sfc, AN
    & PCO               ! out: 2-d cost function ratio, Jo_1/Jo_n 

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YDDIM%NPROMA,NMAX_CHANNELS) ::&
    & PTB_FG     ,&! out: 3-d TB, FG
    & PTB_AN     ,&! out: 3-d TB, AN
    & PTB_ER     ,&! out: 3-d TB, Error
    & PTB_BI     ,&! out: 3-d TB, Bias
    & PTB_FG_3D         ! out: 3-d TB, FG from 3D model clouds not 1D 

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YDDIM%NPROMA,MFLDS_1DDIAG) :: P1DDIAG

INTEGER(KIND=JPIM) :: ISTJ, IEND, ILEN, IOFF, ICH
REAL(KIND=JPRB)    :: ZRBF(3+11*YDDIM%NPROMA+5*YDDIM%NPROMA*NMAX_CHANNELS), ZNBF(YDDIM%NPROMA),&
    &  ZDIAG(YDDIM%NPROMA,MFLDS_1DDIAG)
INTEGER(KIND=JPIM) :: IRBF(4*YDDIM%NPROMA)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAINTB_RCV',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDDIM%NPROMA)
    ISTJ=KSTART
    IEND=KEND
    ILEN =IEND-ISTJ
    CALL MPL_RECV(IRBF,KTAG=KT+100,KSOURCE=KCOPROC,CDSTRING='ONEDVAR_RAINTB_RCV:')
    CALL MPL_RECV(ZRBF,KTAG=KT,KSOURCE=KCOPROC,CDSTRING='ONEDVAR_RAINTB_RCV:')
    CALL MPL_RECV(ZNBF,KTAG=KT+101,KSOURCE=KCOPROC,CDSTRING='ONEDVAR_RAINTB_RCV:')
    CALL MPL_RECV(ZDIAG,KTAG=KT+102,KSOURCE=KCOPROC,CDSTRING='ONEDVAR_RAINTB_RCV:')

    PEPSG(ISTJ:IEND)       = ZNBF(1:1+ILEN)
    P1DDIAG(ISTJ:IEND,:)   = ZDIAG(1:1+ILEN,:)

    IOFF=1
    KID_DV(ISTJ:IEND)          = IRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    KIT_DV(ISTJ:IEND)          = IRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    KIS_DV(ISTJ:IEND)          = IRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    KIM_DV(ISTJ:IEND)          = IRBF(IOFF:IOFF+ILEN)

    IOFF=4
    PU_10M_AN(ISTJ:IEND)       = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PV_10M_AN(ISTJ:IEND)       = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PRST_FG(ISTJ:IEND)         = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PRCO_FG(ISTJ:IEND)         = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PRST_AN(ISTJ:IEND)         = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PRCO_AN(ISTJ:IEND)         = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PTCWV_FG(ISTJ:IEND)        = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PTCWV_AN(ISTJ:IEND)        = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PTCWV_FG_ER(ISTJ:IEND)     = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PTCWV_AN_ER(ISTJ:IEND)     = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    PCO(ISTJ:IEND)             = ZRBF(IOFF:IOFF+ILEN)
    IOFF=IOFF+NPROMA
    DO ICH=1,NMAX_CHANNELS
      PTB_FG(ISTJ:IEND,ICH) = ZRBF(IOFF:IOFF+ILEN)
      IOFF=IOFF+NPROMA
    ENDDO
    DO ICH=1,NMAX_CHANNELS
      PTB_AN(ISTJ:IEND,ICH) = ZRBF(IOFF:IOFF+ILEN)
      IOFF=IOFF+NPROMA
    ENDDO
    DO ICH=1,NMAX_CHANNELS
      PTB_ER(ISTJ:IEND,ICH) = ZRBF(IOFF:IOFF+ILEN)
      IOFF=IOFF+NPROMA
    ENDDO
    DO ICH=1,NMAX_CHANNELS
      PTB_BI(ISTJ:IEND,ICH) = ZRBF(IOFF:IOFF+ILEN)
      IOFF=IOFF+NPROMA
    ENDDO
    DO ICH=1,NMAX_CHANNELS
      PTB_FG_3D(ISTJ:IEND,ICH) = ZRBF(IOFF:IOFF+ILEN)
      IOFF=IOFF+NPROMA
    ENDDO
    
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAINTB_RCV',1,ZHOOK_HANDLE)
END SUBROUTINE ONEDVAR_RAINTB_RCV
