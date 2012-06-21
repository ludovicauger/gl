SUBROUTINE WRITEPHYSIO &
 & (KEND, &
 & KPCT,  KST, KGL1, KGL2, KSTGLO, LDLADNMI, LDLADVI, LDLADVL, &
 & LDLDIAB,  LDLNHSITER,  PB1, PB2, PDIVT0, PGECLO, PGELAM, PGEMU, PGESLO, &
 & PGM,  PIT0,  PLT0,  POROG, PQT0, &
 & PRCORI,  PSVT0,  PTT0,  PUT0,  PVT0, PALPH0, PALPH9, &
 & PCAPE,  PCLCC, PCLCH, PCLCL, PCLCM, PCLCT, PCLPH, PCP0, PCP9, &
 & PCT,  PCVGQ,  PDELP0,  PDELP9,  PDHSF,  PDIFCQ, PDIFCQL, &
 & PDIFCS,  PDIFTQ,  PDIFTQL, PDIFTS, PDTPHY, PEVEL0, &
 & PFCCQL,  PFCCQN,  PFCHOZ,  PFCHSP, PFCLL, PFCLN, PFCQLNG, PFCQNG, PFCS, &
 & PFCSQL,  PFCSQN, PFDIS, PFEVL, PFEVN, PFEVV, PFGEL, PFGELS, PFHP, &
 & PFHPCL,  PFHPCN, PFHPSL, PFHPSN, PFHSCL, PFHSCN, PFHSSL, PFHSSN, PFLWSP, PFONTE, &
 & PFPLCL,  PFPLCN,  PFPLSL,  PFPLSN, PFRMH, PFRSO, PFRSOC, PFRSODS, PFRSOLU, &
 & PFRSOPS,  PFRSOPT,  PFRTH,  PFRTHC, PFRTHDS, PFTR, PGP, PGP1, PIT9, PKOZO, &
 & PLCVQ,  PLNPR0,  PLNPR9, PLT9, PMMU0, PMOCON, PMU0, PMU0LU, &
 & PMU0M,  PNEB, PPHI0, PPHI9, PPHIF0, PPHIF9, PPRE0, PPRE0F, PPRE9, PPRE9F, &
 & PQCLS,  PQICE,  PQLI,  PQS,  PQSOL, PQT9, PR0, PR9, &
 & PRDELP0,  PRDELP9,  PRH,  PRHCLS, PRUISL, PRUISP, PRUISS, PSDFI0, PSDVBC0, &
 & PSPT9,  PSTRCU,  PSTRCV, PSTRDU, PSTRDV, PSTRMU, PSTRMV, PSTRTU, PSTRTV, &
 & PSVT9,  PTCLS, PTENDU, PTENDV,&
 & PTT9,  PUCLS,  PUGST,  PUT9,  PUT9L, PVCASRS0F, PVCASRS0H, PVCLS, PVCTS0F, &
 & PVCW0F, PVGST, PVORT9, PVT9, PVT9L, PVVEL0, &
 !
 !-------------------------------------------------
 ! Add dynamical arrays from CPG.
 !-------------------------------------------------
 !
 & POROGL, POROGM, PQT0L,PQT0M,PRATATH,PRATATX,PSPT0, &
 & PSPT0L,PSPT0M,PTT0L,PTT0M, &
 & PVORT0, &
 !
 !-------------------------------------------------
 ! Add arrays from MF_PHYS.
 !-------------------------------------------------
 !
 & PSNS0,PTP0,PTS0,PWL0,PWP0,PWPI0,PWS0,PWSI0, &
 & PALBF,PALBSF,PARG,PD2,PEMISF,PGETRL,PGZ0F,PGZ0RLF,PHV, &
 & PITM,PIVEG,PLAI,PFPLCH,PFPLSH,PTCCH,PSCCH,PBCCH,PBLH,&
 & PRSMIN,PSAB,PVEG0,PVRLAN,PVRLDI,PGZ0HF, &
 & PAESEA,PAELAN,PAESOO,PAEDES,PVO3ABC, &
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

! --------------------------------------------------------------
! **** *writephysio* Write SCM input/output of physics on file.
! --------------------------------------------------------------
! Subject:
!     Write on files all inputs and some outputs from MF_PHYS
!     for profiles matching a given criteria.
!     The arguments from the present routine should be
!     the same as those from MF_PHYS,
!     (to be copied/pasted from MF_PHYS source)
!     plus some dynamical array like vorticity, horizontal derivatives
!     of temperature, humidity...
!     (to be added "hand make" from the CPG ones)

! Method:
! Authors:  1999-03, J.M. Piriou / F. Bouyssel.
! Modifications:
!   2000-10, J.M. Piriou: use of a namelist for SCM extractions.
!   2002-03, J.M. Piriou: same arguments for writephysio as for MF_PHYS.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! --------------------------------------------------------------

!-------------------------------------------------
! Use for the SCM extraction.
!-------------------------------------------------

USE YOMLUN, ONLY: NULFP15,NULOUT
USE YOMRIP, ONLY: RSTATI, NINDAT, NSSSSS
USE YOMDYN  , ONLY : TSTEP
USE YOMSCM  , ONLY : &
 & NFRSCM, NSCMTS, NSCM_SPACE_S &
 & , GSCM_LON1, GSCM_LON2, GSCM_LAT1, GSCM_LAT2 &
 & , GSCM_RADIUS, NSCM_ADD_SAMPL  

!-------------------------------------------------
! End use for the SCM extraction.
!-------------------------------------------------

USE YOMSC2  , ONLY :    &
 & NFLDSLB1 ,NFLDSLB2  
USE YOMDPHY  , ONLY : NGP    ,NGPP    ,NCSS    ,NVCLIV  ,&
 & NVCLIN  ,NVCLIS  ,NVCLIA  ,NTSSG
USE YOMGEM  , ONLY :     VBH    ,VAH, TEQC   ,TEQK
USE YOMDIM  , ONLY :   NFLEVG  ,NFPASS  ,NPROMA  ,NPROMM  ,NPROMNH  ,NPROMVC  
USE YOMPHY  , ONLY :      LGWDC   ,LNEBCO  ,LNEBR   ,LSNV    ,&
 & LSOLV   ,LO3ABC 
USE YOMCST  , ONLY :        RV     ,&
 & RCPV    ,RETV    ,RCW    ,RCS    ,RLVTT   ,&
 & RLSTT   ,RTT    ,RALPW   ,RBETW   ,RGAMW   ,&
 & RALPS   ,RBETS   ,RGAMS   ,RALPD   ,RBETD   ,&
 & RGAMD   ,RA  
USE YOMPHY2  , ONLY : TSPHY   
USE YOMCT3  , ONLY : NSTEP
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM)               :: KPCT ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM)               :: KGL1 ! Argument NOT used
INTEGER(KIND=JPIM)               :: KGL2 ! Argument NOT used
INTEGER(KIND=JPIM)               :: KSTGLO ! Argument NOT used
LOGICAL                          :: LDLADNMI ! Argument NOT used
LOGICAL                          :: LDLADVI ! Argument NOT used
LOGICAL                          :: LDLADVL ! Argument NOT used
LOGICAL                          :: LDLDIAB ! Argument NOT used
LOGICAL                          :: LDLNHSITER ! Argument NOT used
REAL(KIND=JPRB)                  :: PB1(NPROMA,NFLDSLB1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PB2(NPROMA,NFLDSLB2) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PGECLO(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(NPROMA) 
REAL(KIND=JPRB)                  :: PGESLO(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGM(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PIT0(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLT0(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: POROG(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PRCORI(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSVT0(NPROMA,NFLEVG,NFPASS) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PALPH0(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PALPH9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCAPE(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCLCC(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCLCH(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCLCL(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCLCM(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCLCT(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCLPH(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCP0(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCP9(NPROMM,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCT(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCVGQ(NPROMM,NFLEVG) 
REAL(KIND=JPRB)                  :: PDELP0(NPROMA,0:NFLEVG+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDELP9(NPROMA,0:NFLEVG+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDHSF(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIFCQ(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIFCQL(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIFCS(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIFTQ(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIFTQL(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIFTS(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)                  :: PDTPHY ! Argument NOT used
REAL(KIND=JPRB)                  :: PEVEL0(NPROMA,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFCCQL(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFCCQN(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFCHOZ(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)                  :: PFCHSP(NPROMM,NCSS) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFCLL(NPROMM,NTSSG+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFCLN(NPROMM,NTSSG+1) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFCQLNG(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFCQNG(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)                  :: PFCS(NPROMM,NTSSG+1) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFCSQL(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFCSQN(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)                  :: PFDIS(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFEVL(NPROMM,NTSSG+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFEVN(NPROMM,NTSSG+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFEVV(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFGEL(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFGELS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFHP(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFHPCL(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFHPCN(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFHPSL(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFHPSN(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFHSCL(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFHSCN(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFHSSL(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFHSSN(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFLWSP(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFONTE(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCL(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCN(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLSL(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLSN(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRMH(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRSO(NPROMM,0:NFLEVG,NTSSG+1) 
REAL(KIND=JPRB)                  :: PFRSOC(NPROMM,0:1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFRSODS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFRSOLU(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFRSOPS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFRSOPT(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRTH(NPROMM,0:NFLEVG,NTSSG+1) 
REAL(KIND=JPRB)                  :: PFRTHC(NPROMM,0:1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFRTHDS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PFTR(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGP(NPROMA,NGP) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGP1(NPROMM,NGPP) ! Argument NOT used
REAL(KIND=JPRB)                  :: PIT9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PKOZO(NPROMA,NFLEVG*NVCLIS+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLCVQ(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLNPR0(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLNPR9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLT9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMMU0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMOCON(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMU0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMU0LU(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMU0M(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNEB(NPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PPHI0(NPROMA,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PPHI9(NPROMM,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PPHIF0(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PPHIF9(NPROMM,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PPRE0(NPROMA,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PPRE0F(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PPRE9(NPROMA,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PPRE9F(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQCLS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQICE(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PQS(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQSOL(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQT9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PR0(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PR9(NPROMM,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRDELP0(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRDELP9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRH(NPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PRHCLS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRUISL(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRUISP(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRUISS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSDFI0(NPROMA,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSDVBC0(NPROMA,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSPT9(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRCU(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRCV(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRDU(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRDV(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRMU(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRMV(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRTU(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRTV(NPROMM,0:NFLEVG) 
REAL(KIND=JPRB)                  :: PSVT9(NPROMA,NFLEVG,NFPASS) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTCLS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTENDU(NPROMM,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTENDV(NPROMM,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTT9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUCLS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUGST(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUT9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUT9L(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVCASRS0F(NPROMVC,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVCASRS0H(NPROMVC,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVCLS(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVCTS0F(NPROMVC,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVCW0F(NPROMVC,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVGST(NPROMM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVORT9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVT9(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVT9L(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVVEL0(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: POROGL(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: POROGM(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PRATATH(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRATATX(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSPT0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSPT0L(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSPT0M(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PSNS0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTP0(NPROMA) 
REAL(KIND=JPRB)                  :: PTS0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PWL0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PWP0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PWPI0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PWS0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PWSI0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PALBF(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PALBSF(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PARG(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PD2(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PEMISF(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGETRL(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGZ0F(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGZ0RLF(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PHV(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PITM(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PIVEG(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLAI(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCH(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLSH(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)                  :: PTCCH(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSCCH(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PBCCH(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PBLH(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRSMIN(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSAB(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVEG0(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVRLAN(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVRLDI(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGZ0HF(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)	  ,INTENT(IN)    :: PAESEA(NPROMA)
REAL(KIND=JPRB)	  ,INTENT(IN)    :: PAELAN(NPROMA)
REAL(KIND=JPRB)	  ,INTENT(IN)    :: PAESOO(NPROMA)
REAL(KIND=JPRB)	  ,INTENT(IN)    :: PAEDES(NPROMA)
REAL(KIND=JPRB)	  ,INTENT(IN)	 :: PVO3ABC(NPROMA,3)
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDLOCK 
!    Control of parameterisations Meteo-France
!    ------------------------------------------
!    ECMWF physics switches
!    ----------------------
!    Surface fields and geographical constants
!    Diagnostics DDH
!    ---------------
!    ACCUMULATED AND INSTANTANEOUS FLUX
!    ----------------------------------

! * INPUT-TEST
!    Pointer blocks.
!    ---------------

!    Local arrays.
!    -------------

!    time 0.

!    --- PHYSICS TENDENCIES TO BE INTERPOLATED AT THE ORIGIN POINT ---

!    === COMPUTED BY GPPRE ===
! PPRE0  : (NPROMA,0:NFLEVG)    ; HALF LEVEL PRESSURE
! PPRE0F : (NPROMA,  NFLEVG)    ; FULL LEVEL PRESSURE

! PPRE9  : (NPROMA,0:NFLEVG)    ; HALF LEVEL PRESSURE
! PPRE9F : (NPROMA,  NFLEVG)    ; FULL LEVEL PRESSURE

!    ==== COMPUTED BY GPXYB ===
! PDELP0 : (NPROMA,0:NFLEVG+1)  ; PRESSURE DIFFERENCE ACROSS LAYERS
! PRDELP0: (NPROMA,  NFLEVG  )  ; THEIR INVERSE
! PLNPR0 : (NPROMA,  NFLEVG  )  ; LOGARITHM OF RATIO OF PRESSURE
! PALPH0 : (NPROMA,  NFLEVG  )  ; COEFFICIENTS OF THE HYDROSTATICS

! PDELP9 : (NPROMA,0:NFLEVG+1)  ; PRESSURE DIFFERENCE ACROSS LAYERS
! PRDELP9: (NPROMA,  NFLEVG  )  ; THEIR INVERSE
! PLNPR9 : (NPROMA,  NFLEVG  )  ; LOGARITHM OF RATIO OF PRESSURE
! PALPH9 : (NPROMA,  NFLEVG  )  ; COEFFICIENTS OF THE HYDROSTATICS

!    ==== USED IN NON HYDROSTATIC ===

!    ==== COMPUTED BY GPRCP ===
! PR0   : (NPROMA,NFLEVG)     ; R
! PCP0  : (NPROMA,NFLEVG)     ; CP

! PR9   : (NPROMA,NFLEVG)     ; R
! PCP9  : (NPROMA,NFLEVG)     ; CP

!    ==== COMPUTED BY GPGEO ===
! PPHI0  : (NPROMA,0:NFLEVG)    ; HALF LEVEL GEOPOTENTIAL HEIGHT
! PPHIF0 : (NPROMA,  NFLEVG)    ; FULL LEVEL GEOPOTENTIAL HEIGHT

! PPHI9  : (NPROMA,0:NFLEVG)    ; HALF LEVEL GEOPOTENTIAL
! PPHIF9 : (NPROMA,  NFLEVG)    ; FULL LEVEL GEOPOTENTIAL

!    ==== COMPUTED BY GPCTY ===
! PEVEL0 : (NPROMA,0:NFLEVG)    ; ETADOT DP/DETA
! PVVEL0 : (NPROMA,  NFLEVG)    ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! PSDVBC0: (NPROMA,0:NFLEVG)    ; Vertical integral of divergence with
!                       "lrubc" and with "delta m=1" contributions
!                       for (ETADOT DP/DETA), but without the
!                       physics of "delta m=1".
! PSDFI0 : (NPROMA,0:NFLEVG)    : Vertical integral of divergence with
!                       "lrubc" and with "delta m=1" contributions
!                       for (ETADOT DP/DETA), and with the
!                       physics of "delta m=1".

!    ==== SPECIFIC "LVERCOR=T" QUANTITIES ===
!    ==== COMPUTED IN GPVC... ROUTINES ===

!    ==== COMPUTED BY CPG  ===
! PMU0  : (NPROMA)      ; SOLAR ANGLE
! PMU0M  : (NPROMA)      ; SOLAR ANGLE (mean between radiation steps)
! PMMU0  : (NPROMA)      ; MEAN SOLAR ANGLE (for given day for simpl.
!                    radiation scheme)
! PCVGQ : (NPROMA,NFLEVG)    ; CONVERGENCE of humidity
! PLCVQ : (NPROMA,NFLEVG)    ; Limited physical contribution to the diagnostic
!                      of moisture convergence
!                      (remove large scale precipitations contribution)

!    TABLEAUX LOCAUX POUR LES PARAMETRISATIONS PHYSIQUES
!    LOCAL ARRAYS FOR PHYSICAL PARAMETERISATIONS
!    ------------------------------------------------------------------
!    ** POUR L IDENTIFICATION DES TABLEAUX, VOIR LES COMMENTAIRES
!    DES ROUTINES LES UTILISANT, EN PARTICULIER APLPAR **
!    ** FOR ARRAYS IDENTIFICATIONS SEE COMMENTS IN ROUTINES
!    USING THEM SPECIALLY IN APLPAR **

!    --- CHAMPS DE CONSTANTES EN ALTITUDE ---
!    --- UPPER AIR CONSTANTS FIELDS ---
!    --- CHAMPS DE CONSTANTES EN SUFACE ---
!    --- SURFACE CONSTANT FIELDS ---
!    --- FLUXES FROM PARAMETERISATIONS ---
!    --- FLUXES FROM PARAMETERISATIONS AND TENDENCIES COMP.
!    --- MISCELLANEOUS PARAMETERISATIONS, 2D ARRAYS ---
!REAL_B :: PQSAT  (NPROMA,NFLEVG)
!    --- 1D DIAGNOSTIC FIELDS, SURFACE FLUXES
!    --- 1D DIAGNOSTIC FIELDS, TOP FLUXES
!    --- 1D DIAGNOSTIC FIELDS, MOON RADIATION.
! PFRSOLU  : (NPROMM)      ; DOWNWARD LUNAR FLUX AT SURFACE.
! PMU0LU  : (NPROMM)      ; LUNAR ANGLE.
!    --- DIAGNOSTIC FIELDS STATE OF SURFACE BOUNDARY LAYER ---
!    --- DIAGNOSTIC FIELDS CLOUDINESS (Total, High, Medium, Low, Conv.)
!    --- DIAGNOSTIC FIELDS STATE OF SURFACE AIR ---
!    Surface variables necessary to compute vertical advections
!    in the case "delta m=1".
!    RADIATION COEFFICIENTS (for preliminary solution)


!-------------------------------------------------
! Add declaration of CPG arrays, absent from MF_PHYS,
! and required for the SCM (dynamical arrays).
!-------------------------------------------------

!-------------------------------------------------
! Add declaration of MF_PHYS arrays,
! named PGP() in MF_PHYS, and which
! are used here with "clear name".
! Example: snow coverage writephysio/PSNS0
! is MF_PHYS/.
!-------------------------------------------------

!-------------------------------------------------
! Local variables declarations.
!-------------------------------------------------

CHARACTER (LEN = 200) ::  CLDURH,CLFS,CLNOMP
INTEGER(KIND=JPIM) :: IULLFA,JSTEP,JLON
LOGICAL :: LLOK, LLTIME_OK
REAL(KIND=JPRB) :: ZLAT_MODELE,ZLON_MODELE,ZD,ZHOUR,ZRR,ZPI,ZREQUIRED
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ecr1d.intfb.h"
#include "ecr2df.intfb.h"
#include "ecr2dv.intfb.h"
#include "ecrpnebh.intfb.h"
#include "nomfi.intfb.h"

!    ------------------------------------------------------------------
#include "fcttrm.h"

!-------------------------------------------------
! Check arguments.
!-------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITEPHYSIO',0,ZHOOK_HANDLE)
IF(CDLOCK(1:LEN_TRIM(CDLOCK)) /= 'WRITEPHYSIO') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

! -------------------------------------------------
! Define criteria for choosing profiles.
! -------------------------------------------------

!-------------------------------------------------
! 1. Time sampling.
!-------------------------------------------------

ZHOUR=RSTATI/3600._JPRB ! time since the beginning of the prediction in hours.
IF(NSCMTS(0) == 0) THEN
  !
  ! -------------------------------------------------
  ! One time step over nfrscm.
  ! -------------------------------------------------
  !
  LLTIME_OK=MOD(NSTEP,NFRSCM) == 0
  WRITE(NULOUT,*) 'writephysio: nscmts(0) == 0: lltime_ok=',LLTIME_OK
ELSEIF(NSCMTS(0) > 0) THEN
  !
  ! -------------------------------------------------
  ! Explicit list of time steps.
  ! -------------------------------------------------
  !
  LLTIME_OK=.FALSE.
  DO JSTEP=1,NSCMTS(0)
    IF(NFRSCM*NSCMTS(JSTEP) == NSTEP) LLTIME_OK=.TRUE.
  ENDDO
  WRITE(NULOUT,*) 'writephysio: nscmts(0) > 0: NSTEP=',NSTEP,' lltime_ok=',LLTIME_OK
ELSE
  !
  ! -------------------------------------------------
  ! Explicit list of hours.
  ! -------------------------------------------------
  !
  LLTIME_OK=.FALSE.
  DO JSTEP=1,-NSCMTS(0)
    ZREQUIRED=-REAL(NFRSCM,JPRB)*NSCMTS(JSTEP) ! required time in hours.
    IF(ABS(ZHOUR-ZREQUIRED) <= TSTEP) LLTIME_OK=.TRUE.
  ENDDO
  WRITE(NULOUT,*) 'writephysio: expl list hours: lltime_ok=',LLTIME_OK
ENDIF

!-------------------------------------------------
! 2. Space sampling.
!-------------------------------------------------

! RAPPEL: en t042: 8000 pdg, en T199: 180000 pdg.

IF (LLTIME_OK) THEN
  DO JLON=KST,KEND
    !
    ! -------------------------------------------------
    ! Compute model grid-point lat/lon coordinates.
    ! -------------------------------------------------
    !
    ZLAT_MODELE=ASIN(PGEMU(JLON))
    ZPI=4._JPRB*ATAN(1.0_JPRB)
    ZLON_MODELE=MODULO(PGELAM(JLON)+ZPI,2.0_JPRB*ZPI)-ZPI
    !
    ! -------------------------------------------------
    ! Is this profile required by the user?
    ! -------------------------------------------------
    !
    LLOK=.FALSE.
    IF(NSCM_SPACE_S == 0) THEN
      !
      ! -------------------------------------------------
      ! Choose profiles close to a given location.
      ! -------------------------------------------------
      !
      ! Compute othodromic distance (in meters) between searched point and model grid-point.
      !
      ZD=COS(ZLAT_MODELE)*COS(GSCM_LAT1)*COS(ZLON_MODELE-GSCM_LON1) &
       & + SIN(ZLAT_MODELE)*SIN(GSCM_LAT1)  
      ZD=ACOS(ZD)*RA
      LLOK=ZD < GSCM_RADIUS

    ELSEIF(NSCM_SPACE_S == 1) THEN
      !
      ! -------------------------------------------------
      ! Choose profiles inside a given box (in (lon, lat)),
      ! with additional regular sampling inside that box.
      ! -------------------------------------------------
      !
      LLOK=ZLON_MODELE > GSCM_LON1 &
       & .AND. ZLON_MODELE < GSCM_LON2 &
       & .AND. ZLAT_MODELE > GSCM_LAT1 &
       & .AND. ZLAT_MODELE < GSCM_LAT2 &
       & .AND.MOD(JLON,NSCM_ADD_SAMPL) == 0  
    ELSEIF(NSCM_SPACE_S == 10) THEN
      !
      ! -------------------------------------------------
      ! Choose profiles depending on physical output.
      ! -------------------------------------------------
      !
      ! zrr=pfplcl(jlon,NFLEVG)+pfplcn(jlon,NFLEVG)+pfplsl(jlon,NFLEVG)+pfplsn(jlon,NFLEVG)
      ZRR=PFPLCL(JLON,NFLEVG)+PFPLCN(JLON,NFLEVG)
      LLOK=ZRR > 0.0_JPRB
    ELSEIF(NSCM_SPACE_S < 0) THEN
      !
      ! -------------------------------------------------
      ! Choose one profile over -NSCM_SPACE_S.
      ! -------------------------------------------------
      !
      LLOK=MOD(JLON,-NSCM_SPACE_S) == 0
    ELSE
      PRINT*,'writephysio/ERROR: NSCM_SPACE_S unexpected!...'
      PRINT*,NSCM_SPACE_S
      CALL ABOR1('writephysio/ERROR: NSCM_SPACE_S unexpected!')
    ENDIF
    IF (LLOK) THEN
      !
      ! -------------------------------------------------
      ! The grid-point is a desired profile.
      ! -------------------------------------------------
      !
!     WRITE(CLDURH,FMT='(F6.2)') ZHOUR
!     DO JC=1,6
!       IF(CLDURH(JC:JC) == ' ') CLDURH(JC:JC)='0'
!     ENDDO
!     WRITE(CLFS,FMT='(2A)') '.',CLDURH(1:6)

      WRITE(CLDURH,FMT='(I4.4)') NSTEP
      WRITE(CLFS,FMT='(2A)') '+',CLDURH(1:4)
      !
      ! -------------------------------------------------
      ! Look for a free file name.
      ! -------------------------------------------------
      !
      CALL NOMFI('Profile.',CLFS,CLNOMP)
      !
      ! -------------------------------------------------
      ! Open SCM file.
      ! -------------------------------------------------
      !
      IULLFA=NULFP15
      CALL LFAOUV(IULLFA,CLNOMP,'W')
      !
      ! -------------------------------------------------
      ! Write input to physics.
      ! Write integers from physics.
      ! -------------------------------------------------
      !
      CALL LFAECRR(IULLFA,'LONGITUDE',ZLON_MODELE,1)
      CALL LFAECRR(IULLFA,'LATITUDE',ZLAT_MODELE,1)
      CALL ECR1D(IULLFA,'PGM',PGM,JLON,NPROMA)
      CALL LFAECRR(IULLFA,'TEQK',TEQK,1)
      CALL LFAECRR(IULLFA,'TEQC',TEQC,1)
      CALL LFAECRI(IULLFA,'KINDAT',NINDAT,1)
      CALL LFAECRI(IULLFA,'KSSSSS',NSSSSS,1)
      CALL LFAECRR(IULLFA,'RSTATI',RSTATI,1)
      CALL LFAECRI(IULLFA,'NSTEP',NSTEP,1)
      CALL LFAECRI(IULLFA,'KLEV',NFLEVG,1)
      CALL LFAECRR(IULLFA,'TSPHY',TSPHY,1)
      CALL LFAECRI(IULLFA,'KVCLIV',NVCLIV,1)
      CALL LFAECRI(IULLFA,'KNEBH',NVCLIN,1)
      CALL LFAECRI(IULLFA,'KCSS',NCSS,1)
      CALL LFAECRI(IULLFA,'KSGST',NTSSG,1)
      IF(NSCM_SPACE_S == 0) THEN
        CALL LFAECRR(IULLFA,'DISTANCE',ZD,1)
      ENDIF
      !
      ! -------------------------------------------------
      ! Write fields from time 0.
      ! -------------------------------------------------
      !
      CALL ECR2DV(IULLFA,'PVORT0',PVORT0,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PDIVT0',PDIVT0,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PUT0',PUT0,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PVT0',PVT0,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PTT0',PTT0,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PQT0',PQT0,JLON,NPROMA,NFLEVG)
      CALL ECR1D (IULLFA,'PSPT0',PSPT0,JLON,NPROMA)
      !
      !
      CALL ECR2DV(IULLFA,'PTT0L',PTT0L,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PQT0L',PQT0L,JLON,NPROMA,NFLEVG)
      CALL ECR1D (IULLFA,'PSPT0L',PSPT0L,JLON,NPROMA)
      !
      !
      CALL ECR2DV(IULLFA,'PTT0M',PTT0M,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PQT0M',PQT0M,JLON,NPROMA,NFLEVG)
      CALL ECR1D (IULLFA,'PSPT0M',PSPT0M,JLON,NPROMA)
      !
      !
      CALL ECR1D(IULLFA,'PTS0',PTS0,JLON,NPROMA)
      CALL ECRPNEBH(IULLFA,'PTP0',PTP0,JLON,NPROMA,1)
      CALL ECR1D(IULLFA,'PWL0',PWL0,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PWS0',PWS0,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PWSI0',PWSI0,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PWP0',PWP0,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PWPI0',PWPI0,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PSNS0',PSNS0,JLON,NPROMA)
      !
      ! -------------------------------------------------
      ! Write constant fields.
      ! -------------------------------------------------
      !
      CALL ECR1D(IULLFA,'PRCORI',PRCORI,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PGEMU',PGEMU,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PGELAM',PGELAM,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PRATATH',PRATATH,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PRATATX',PRATATX,JLON,NPROMA)
      CALL ECR1D(IULLFA,'POROG',POROG,JLON,NPROMA)
      CALL ECR1D(IULLFA,'POROGL',POROGL,JLON,NPROMA)
      CALL ECR1D(IULLFA,'POROGM',POROGM,JLON,NPROMA)
      CALL LFAECRR(IULLFA,'VAH',VAH,NFLEVG+1)
      CALL LFAECRR(IULLFA,'VBH',VBH,NFLEVG+1)
      !
      ! -------------------------------------------------
      ! Write arrays in input to physics.
      ! -------------------------------------------------
      !
      IF (LSOLV) THEN
        CALL ECR1D(IULLFA,'PARG',PARG,JLON,NPROMA)
        CALL ECR1D(IULLFA,'PD2',PD2,JLON,NPROMA)
        CALL ECR1D(IULLFA,'PIVEG',PIVEG,JLON,NPROMA)
        CALL ECR1D(IULLFA,'PLAI',PLAI,JLON,NPROMA)
        CALL ECR1D(IULLFA,'PRSMIN',PRSMIN,JLON,NPROMA)
        IF (NVCLIV >= 8) THEN
          CALL ECR1D(IULLFA,'PGZ0HF',PGZ0HF,JLON,NPROMA)
        ENDIF
        CALL ECR1D(IULLFA,'PSAB',PSAB,JLON,NPROMA)
      ENDIF
      IF (LSOLV) THEN
        CALL ECR1D(IULLFA,'PHV',PHV,JLON,NPROMA)
      ENDIF
      CALL ECR1D(IULLFA,'PALBF',PALBF,JLON,NPROMA)
      IF (LSNV) THEN
        CALL ECR1D(IULLFA,'PALBSF',PALBSF,JLON,NPROMA)
      ENDIF
      CALL ECR1D(IULLFA,'PEMISF',PEMISF,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PGETRL',PGETRL,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PITM',PITM,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PVEG0',PVEG0,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PGZ0F',PGZ0F,JLON,NPROMA)
      IF (LSOLV) THEN
        IF (LSNV) THEN
          CALL ECR1D(IULLFA,'PGZ0RLF',PGZ0RLF,JLON,NPROMA)
        ENDIF
      ENDIF
      CALL ECR1D(IULLFA,'PVRLAN',PVRLAN,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PVRLDI',PVRLDI,JLON,NPROMA)
      IF (NVCLIA >= 4) THEN
        CALL ECR1D(IULLFA,'PAESEA',PAESEA,JLON,NPROMA)
        CALL ECR1D(IULLFA,'PAELAN',PAELAN,JLON,NPROMA)
        CALL ECR1D(IULLFA,'PAESOO',PAESOO,JLON,NPROMA)
        CALL ECR1D(IULLFA,'PAEDES',PAEDES,JLON,NPROMA)
      ENDIF
      IF (LO3ABC) THEN
        CALL ECRPNEBH(IULLFA,'PVO3ABC',PVO3ABC,JLON,NPROMA,3)
      ENDIF
      !
      ! -------------------------------------------------
      ! Write input to physics, redundant
      ! with variables that will be computed by SCM.
      ! -------------------------------------------------
      !
      CALL ECR2DV(IULLFA,'PCVGQ',PCVGQ,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PCVGQDY',PLCVQ,JLON,NPROMA,NFLEVG)
      !
      ! -------------------------------------------------
      ! Write output from physics.
      ! -------------------------------------------------
      !
      CALL ECR2DF(IULLFA,'PDIFCQ',PDIFCQ,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PDIFCS',PDIFCS,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PDIFCQL',PDIFCQL,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PDIFTQ',PDIFTQ,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PDIFTQL',PDIFTQL,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PDIFTS',PDIFTS,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFCCQL',PFCCQL,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFCCQN',PFCCQN,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFCSQL',PFCSQL,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFCSQN',PFCSQN,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFCQNG',PFCQNG,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFCQLNG',PFCQLNG,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFPLCL',PFPLCL,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFPLCN',PFPLCN,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFPLSL',PFPLSL,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFPLSN',PFPLSN,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFRSO',PFRSO,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFRTH',PFRTH,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PSTRCU',PSTRCU,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PSTRCV',PSTRCV,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PSTRDU',PSTRDU,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PSTRDV',PSTRDV,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PSTRTU',PSTRTU,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PSTRTV',PSTRTV,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PSTRMU',PSTRMU,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PSTRMV',PSTRMV,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFRMH',PFRMH,JLON,NPROMA,NFLEVG)
      CALL ECR2DF(IULLFA,'PFCHOZ',PFCHOZ,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PNEB',PNEB,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PQICE',PQICE,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PQLI',PQLI,JLON,NPROMA,NFLEVG)
!     CALL ECR2DV(IULLFA,'PQSAT',PQSAT,JLON,NPROMA,NFLEVG)
      CALL ECR2DV(IULLFA,'PRH',PRH,JLON,NPROMA,NFLEVG)

!     CALL ECR2DF(IULLFA,'PFPLSH',PFPLSH,JLON,NPROMA,NFLEVG)
!     Split of old PNEBH      
      CALL ECR2DF(IULLFA,'PFPLCH',PFPLCH,JLON,NPROMA,NFLEVG)
      IF (LNEBCO.OR.LGWDC) THEN
        CALL ECR1D(IULLFA,'PTCCH',PTCCH,JLON,NPROMA)
        CALL ECR1D(IULLFA,'PSCCH',PSCCH,JLON,NPROMA)
        CALL ECR1D(IULLFA,'PBCCH',PBCCH,JLON,NPROMA)
      ENDIF
      IF ( LNEBR ) CALL ECR1D(IULLFA,'PPBLH' ,PBLH ,JLON,NPROMA)

      CALL ECR1D(IULLFA,'PCT',PCT,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFCS',PFCS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFEVL',PFEVL,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFEVN',PFEVN,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFEVV',PFEVV,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFTR',PFTR,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFLWSP',PFLWSP,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFONTE',PFLWSP,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFGEL',PFGEL,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFGELS',PFGELS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFRSODS',PFRSODS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFRSOPS',PFRSOPS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFRSOPT',PFRSOPT,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PFRTHDS',PFRTHDS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PQS',PQS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PRUISL',PRUISL,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PRUISP',PRUISP,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PRUISS',PRUISS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PUCLS',PUCLS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PVCLS',PVCLS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PTCLS',PTCLS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PQCLS',PQCLS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PRHCLS',PRHCLS,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PCLCT',PCLCT,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PCLCH',PCLCH,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PCLCM',PCLCM,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PCLCL',PCLCL,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PCLCC',PCLCC,JLON,NPROMA)
      CALL ECR1D(IULLFA,'PMU0',PMU0,JLON,NPROMA)
      !
      ! -------------------------------------------------
      ! Close SCM file.
      ! -------------------------------------------------
      !
      CALL LFAFER(IULLFA)
    ENDIF
  ENDDO
ENDIF
IF (LHOOK) CALL DR_HOOK('WRITEPHYSIO',1,ZHOOK_HANDLE)
END
