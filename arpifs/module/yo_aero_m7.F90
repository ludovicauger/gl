MODULE YO_AERO_M7
  
  ! *yo_aero_m7*  Contains paramters, switches and initialization
  !               routines for the m7 aerosol scheme obtained from 
  !               a merger between from mo_aero_m7 and mo_aero
  !
  ! Authors:
  ! --------
  ! P. Stier (MPI)                                 2001/2002 
  ! E. Vignati and J. Wilson (JRC / EI)            2000

  ! JJMorcrette 20100120  Rewritten and adapted to ECMWF IFS


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!-------------------------------------------------------------------------------------
LOGICAL :: LEPAEM7  ! .true. if M7 aerosol model is activated
LOGICAL :: LM7UPHYS ! .true. if M7 aerosol microphysics is activated
INTEGER(KIND=JPIM) :: NAERM7

!===== parameters originally imported from mo_aero ===================================

CHARACTER(LEN=2) :: CMODE(7)
CHARACTER(LEN=3) :: CTYPE(6)

INTEGER(KIND=JPIM) :: NDUST, NSEASALT, NPIST, NEMISS, NTYPE

REAL(KIND=JPRB) :: RSULFATE2SULFUR
REAL(KIND=JPRB) :: RBB_WSOC_PERC,  RBGE_WSOC_PERC,  ROM2OC 
REAL(KIND=JPRB) :: RCMR_FF,  RCMR_BB,  RCMR_BG,  RCMR_SK,  RCMR_SA,  RCMR_SC
REAL(KIND=JPRB) :: RFACSO2,  RSO2TS

REAL(KIND=JPRB) :: RM2N_BCKI_FF, RM2N_BCKI_BB, RM2N_BCKS_BB, RM2N_OCKI_FF &
  &              , RM2N_OCKI_BB, RM2N_OCKI_BG, RM2N_OCKS_BB, RM2N_OCKS_BG &
  &              , RM2N_S4KS_SK, RM2N_S4AS_SA, RM2N_S4CS_SC

!===== parameters originally imported from mo_aero_m7 ================================

LOGICAL :: LSNUCL,  LSCOAG,  LSCOND 
  
INTEGER(KIND=JPIM) :: NNUCL 

LOGICAL :: LMASS_DIAG

INTEGER(KIND=JPIM) :: NAERMOD, NMOD,  NSS,  NSOL,  NGAS,  NSULF , NM7AER, NTRAC
                        
INTEGER(KIND=JPIM) :: ISO4NS,  ISO4KS,  ISO4AS,  ISO4CS & 
    &              ,  IBCKS ,  IBCAS ,  IBCCS ,  IBCKI  &
    &              ,  IOCKS ,  IOCAS ,  IOCCS ,  IOCKI  &
    &              ,  ISSAS ,  ISSCS                    &
    &              ,  IDUAS ,  IDUCS ,  IDUAI ,  IDUCI   

INTEGER(KIND=JPIM) :: INUCS ,  IAITS ,  IACCS ,  ICOAS  ,  IAITI ,  IACCI ,  ICOAI    

REAL(KIND=JPRB) :: CRDIV(4)

REAL(KIND=JPRB) :: SIGMA(7) 
REAL(KIND=JPRB) :: SIGMALN(7)

REAL(KIND=JPRB) :: CMR2RAS(7)
REAL(KIND=JPRB) :: CMR2MMR(7)
REAL(KIND=JPRB) :: CMEDR2MMEDR(7)
REAL(KIND=JPRB) :: CMR2RAM(7)
REAL(KIND=JPRB) :: RAM2CMR(7)

REAL(KIND=JPRB) :: CMIN_AERML, CMIN_AERNL

REAL(KIND=JPRB) :: CACCSO4(7)

REAL(KIND=JPRB) :: CRH

REAL(KIND=JPRB) :: BK, AVO, RERG, R_KCAL
  
REAL(KIND=JPRB) :: DH2SO4 , DDUST , DBC   , DOC    , DNACL  , DNA2SO4 &
    &           ,  DNAHSO4, DH2O  , WH2SO4, WH2O   , WSO4   , WSO2    &
    &           ,  WNA    , WCL   , WNACL , WNA2SO4, WNAHSO4

REAL(KIND=JPRB) :: CRITN , FMAX  , CLAYERTHICKNESS

REAL(KIND=JPRB) :: WVB(17), GMB(9)

LOGICAL :: LOCOAGMASK(7,7)

REAL(KIND=JPRB) :: RMONSS1, RMONSS2  !  coefficient for sea-salt Monahan et al. 1986

REAL(KIND=JPRB) :: RMASS1(0:40), RMASS2(0:40) & ! mass fluxes per wind class [kg m-2 s-1]
    &            , rnumb1(0:40), rnumb2(0:40) & ! number fluxes per wind class [m-2 s-1]
    &            , rdmas1(0:40), rdmas2(0:40) & ! mass flux gradient for interpol [kg m-3]
    &            , rdnum1(0:40), rdnum2(0:40)   ! number flux gradient for interpol. [m-3]

REAL(KIND=JPRB) :: PM6RP_LON_LEV(7), PRAS(7), PAS(7),  PCRTCST(7)


!Other parameters taken from various routines

REAL(KIND=JPRB) :: RCARBON_NH(12), RCARBON_SH

!-- mo_aero_trac
REAL(KIND=JPRB)    :: RDENS(32), ROSM(32), RION(32), RMOWG(32), RHENR(32), RDRYR(32)
INTEGER(KIND=JPIM) :: NDRYD(32), NSOLU(32), NMODE(32)
LOGICAL            :: LWETD(32), LSEDI(32)
CHARACTER(LEN=3)   :: CPHAS(32), CTRAC(32)

!-- bgc_dust_calc_emis ... see su_aerm7 for computation
REAL(KIND=JPRB) :: RFCON_AI, RFCON_CI, RMMR_AI, RMMR_CI

!--- Mean mass scavenging coefficients normalized by rain-rate [kg m-2]:
!    Rain: Seinfeld & Pandis, Fig 20.15:
REAL(KIND=JPRB) :: RBCR(7)
!    Snow: Little available, graphs in Prupbacher show similar order of magnitude in 
!          collection efficiency as rain,therefore assume typical mean value as above:
REAL(KIND=JPRB) :: RBCS(7)
!--- Assumed updraft velocity in convective clouds [m s-1]:
REAL(KIND=JPRB) :: RWU

!--- Prescribed scavenging ratios:
REAL(KIND=JPRB) :: CSR_STRAT_WAT(7)
REAL(KIND=JPRB) :: CSR_STRAT_MIX(7)
REAL(KIND=JPRB) :: CSR_STRAT_ICE(7)
REAL(KIND=JPRB) :: CSR_CONV(7)

!-------------------------------------------------------------------------------------
END MODULE YO_AERO_M7
