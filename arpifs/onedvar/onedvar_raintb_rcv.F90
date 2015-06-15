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

SUBROUTINE ONEDVAR_RAINTB_RCV( KSTART, KEND, KCOPROC, KT, &
 &      KID_DV     , &   ! out: q/c indicator                         
 &      kit_dv     , &   ! out: no. of iterations  
 &      kis_dv     , &   ! out: no. of simulations 
 &      pepsg      , &   ! out: ratio of gradient norms = convergence test 
 &      kim_dv     , &   ! out: M1QN3 minimisation failure code (0 = OK)   
 &      pu_10m_an  , &   ! out: 2-d 10m u wind, AN
 &      pv_10m_an  , &   ! out: 2-d 10m v wind, AN  
 &      prst_fg    , &   ! out: 2-d strat. precip. @ sfc, FG
 &      prco_fg    , &   ! out: 2-d conv.  precip. @ sfc, FG
 &      prst_an    , &   ! out: 2-d strat. precip. @ sfc, AN
 &      prco_an    , &   ! out: 2-d conv.  precip. @ sfc, AN
 &      ptcwv_fg   , &   ! out: 2-d total column water vapor, FG
 &      ptcwv_an   , &   ! out: 2-d total column water vapor, AN
 &      ptcwv_fg_er, &   ! out: 2-d total column water vapor error
 &      ptcwv_an_er, &   ! out: 2-d total column water vapor error
 &      pco        , &   ! out: 2-d cost function ratio, Jo_1/Jo_n 
 &      ptb_fg     , &   ! out: 3-d radiance, FG
 &      ptb_an     , &   ! out: 3-d radiance, AN
 &      ptb_er     , &   ! out: 3-d radiance, OBS-Err.
 &      ptb_bi     , &   ! out: 3-d radiance, Bias 
 &      ptb_fg_3d  , &   ! out: 3-d radiance, FG from 3D model clouds not 1D 
 &      p1ddiag     )    ! out: cloud and rain diagnostics
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMDIM    ,ONLY : YRDIM
USE PARONEDVAR, ONLY: NMAX_CHANNELS
USE YOM_PTR_SSMI,ONLY : MFLDS_1DDIAG
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE MPL_MODULE,ONLY : MPL_RECV

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT (IN) :: KSTART, KEND, KCOPROC, KT
INTEGER (KIND=JPIM), INTENT (INOUT), DIMENSION (YRDIM%NPROMA)   :: KID_DV
INTEGER (KIND=JPIM), INTENT (  OUT), DIMENSION (YRDIM%NPROMA)   :: KIT_DV, KIS_DV, KIM_DV
REAL (KIND=JPRB), INTENT (  OUT), DIMENSION (YRDIM%NPROMA)   :: PEPSG

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIM%NPROMA) :: &
    & PU_10M_AN  , &    ! out: 2-d 10m u wind, AN
    & pv_10m_an  , &    ! out: 2-d 10m v wind, AN  
    & ptcwv_fg   , &    ! out: 2-d TCWV, FG
    & ptcwv_an   , &    ! out: 2-d TCWV, AN
    & ptcwv_fg_er, &    ! out: 2-d TCWV, FG-Error
    & ptcwv_an_er, &    ! out: 2-d TCWV, FG-Error
    & prst_fg    , &    ! out: 2-d strat. precip. @ sfc, FG
    & prco_fg    , &    ! out: 2-d conv.  precip. @ sfc, FG
    & prst_an    , &    ! out: 2-d strat. precip. @ sfc, AN
    & prco_an    , &    ! out: 2-d conv.  precip. @ sfc, AN
    & pco               ! out: 2-d cost function ratio, Jo_1/Jo_n 

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIM%NPROMA,NMAX_CHANNELS) :: &
    & PTB_FG     , &    ! out: 3-d TB, FG
    & ptb_an     , &    ! out: 3-d TB, AN
    & ptb_er     , &    ! out: 3-d TB, Error
    & ptb_bi     , &    ! out: 3-d TB, Bias
    & ptb_fg_3d         ! out: 3-d TB, FG from 3D model clouds not 1D 

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIM%NPROMA,MFLDS_1DDIAG) :: P1DDIAG

INTEGER(KIND=JPIM) :: ISTJ, IEND, ILEN, IOFF, ICH
REAL(KIND=JPRB)    :: ZRBF(3+11*YRDIM%NPROMA+5*YRDIM%NPROMA*NMAX_CHANNELS), ZNBF(YRDIM%NPROMA), &
    &  ZDIAG(YRDIM%NPROMA,MFLDS_1DDIAG)
INTEGER(KIND=JPIM) :: IRBF(4*YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAINTB_RCV',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA)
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
