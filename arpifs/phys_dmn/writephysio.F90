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
& PITM,PIVEG,PLAI,PFPLCH,PTCCH,PSCCH,PBCCH,PBLH,&
& PRSMIN,PSAB,PVEG0,PVRLAN,PVRLDI,PGZ0HF, &
& CDLOCK)
!
!
#include "tsmbkind.h"
!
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
!
! Method:
! Authors:  1999-03, J.M. Piriou / F. Bouyssel.
! Modifications:
!   2000-10, J.M. Piriou: use of a namelist for SCM extractions.
!   2002-03, J.M. Piriou: same arguments for writephysio as for MF_PHYS.
! --------------------------------------------------------------
!
!
!
!-------------------------------------------------
! Use for the SCM extraction.
!-------------------------------------------------
!
USE YOMLUN, ONLY: NULFP15,NULOUT
USE YOMRIP, ONLY: RSTATI, NINDAT, NSSSSS
USE YOMDYN  , ONLY : TSTEP
USE YOMSCM  , ONLY : &
& LGSCM, NFRSCM, NSCMTS, NSCM_SPACE_S &
& , GSCM_LON1, GSCM_LON2, GSCM_LAT1, GSCM_LAT2 &
& , GSCM_RADIUS, NSCM_ADD_SAMPL
!
!-------------------------------------------------
! End use for the SCM extraction.
!-------------------------------------------------
!
!
USE YOMSC2  , ONLY : NDIST   ,NDIEND  ,&
&NFLDSLB1 ,NFLDSLB2
USE YOMDPHY  , ONLY : NGP    ,NGPP    ,NCSS    ,NVCLIV  ,&
&NVCLIN  ,NVCLIA  ,NVCLIG  ,NVTEND  ,&
&NVCLIS  ,NTOZ1D  ,NTOZ2D  ,NTOZ3D  ,NTSSG
USE YOMGEM  , ONLY : VALH    ,VBH    ,TEQC    ,TEQK  ,VAH
USE YOMDIM  , ONLY : NDGSUR  ,&
&NDLSUR  ,NFLEVG  ,NFPASS  ,NPROMA  ,&
&NPROMB  ,NPROMM  ,NPROMNH  ,LVOR    ,&
&NTCMAX  ,NPROMVC  ,&
&NFGPNH
USE YOMPHY  , ONLY : LMPHYS  ,LCAPE   ,LCONDWT  ,LHUNEG, & 
&LCVRA   ,LGWD    ,LGWDC   ,LHMTO   ,LNEBCO  ,&
&LNEBN   ,LNEBR   ,LNEBT   ,LOZONE  ,LRAY    ,&
&LRAYFM  ,LRAYFM15 ,LRRMES  ,LSFHYD  ,LSNV    ,&
&LSOLV   ,LSRCON  ,LSRCONT  ,LSTRA   ,LSTRAS  ,&
&LTHERMO  ,LVDIF  
USE YOERAD  , ONLY : NAER    ,NMODE   ,NRADFR  ,NRPROMA
USE YOMRAD15 , ONLY : NAER15  ,NFLUX15  ,NMODE15  ,NRAD15  ,&
&NRADFR15 ,NRPROMA15
USE YOERDI  , ONLY : RCARDI
USE YOMRDI15 , ONLY : RCARDI15
USE YOMCST  , ONLY : RG     ,RSIGMA  ,R      ,RV     ,&
&RCPV    ,RETV    ,RCW    ,RCS    ,RLVTT   ,&
&RLSTT   ,RTT    ,RALPW   ,RBETW   ,RGAMW   ,&
&RALPS   ,RBETS   ,RGAMS   ,RALPD   ,RBETD   ,&
&RGAMD   ,RPI,RA
USE YOMPHY0  , ONLY : NPCLO1  ,NPCLO2  ,AERCS1  ,AERCS3  ,&
&AERCS5  ,GCOMOD  ,HUCOE   ,HUCOE2  ,HUTIL   ,&
&RTCAPE  ,XMINLM  ,XMAXLM
USE YOMPHY1  , ONLY : ALCRIN  ,EMCRIN  ,HSOL    ,HSOLIWR  ,&
&HSOLIT0  ,WPMX    ,WSMX
USE YOMPHY2  , ONLY : TSPHY   ,HCLP    ,HTCLS   ,HVCLS   ,LRAFTUR
USE YOMPHY3  , ONLY : QCO2    ,RII0
USE YOMTOPH  , ONLY : RMESOU  ,RMESOT  ,NTQSAT  ,NTDIFU  ,&
&NTCOEF  ,NTDRAG  ,NTCVIM  ,NTPLUI  ,NTRADI  ,&
&NTNEBU  ,NTOZON  ,NTDRME
USE YOMCFU  , ONLY : NFRRC
USE YOMSTA  , ONLY : STPHI   ,STTEM
USE YOMCT0  , ONLY : LWRTCFOU
USE YOMCT3  , ONLY : NSTEP
USE YOMSIMPHL, ONLY : LRAYSP
USE YOMRCOEF , ONLY : LRCOEF
!
!
IMPLICIT NONE
!
!
!    DUMMY INTEGER SCALARS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KSTGLO
!
!
!
!    Control of parameterisations Meteo-France
!    ------------------------------------------
!    ECMWF physics switches
!    ----------------------
!    Surface fields and geographical constants
!    Diagnostics DDH
!    ---------------
!    ACCUMULATED AND INSTANTANEOUS FLUX
!    ----------------------------------
!
REAL_B :: PB1  (NPROMA,NFLDSLB1)
REAL_B :: PB2  (NPROMA,NFLDSLB2)
REAL_B :: PRCORI (NPROMA )
REAL_B :: PGEMU  (NPROMA )
REAL_B :: PGELAM (NPROMA )
REAL_B :: PGESLO (NPROMA )
REAL_B :: PGECLO (NPROMA )
REAL_B :: PGM   (NPROMA )
REAL_B :: POROG  (NPROMA )
REAL_B :: PDIVT0(NPROMA,NFLEVG)
REAL_B :: PUT0  (NPROMA,NFLEVG)
REAL_B :: PVT0  (NPROMA,NFLEVG)
REAL_B :: PTT0  (NPROMA,NFLEVG)
REAL_B :: PQT0  (NPROMA,NFLEVG)
REAL_B :: PLT0  (NPROMA,NFLEVG)
REAL_B :: PIT0  (NPROMA,NFLEVG)
REAL_B :: PSVT0 (NPROMA,NFLEVG,NFPASS)
!
!
!
! * INPUT-TEST
CHARACTER*(*),INTENT(IN) :: CDLOCK
!
!    Pointer blocks.
!    ---------------
!
!
!    Local arrays.
!    -------------
!
!    time 0.
!
!
REAL_B :: PSPT9 (NPROMA)
!
!    --- PHYSICS TENDENCIES TO BE INTERPOLATED AT THE ORIGIN POINT ---
!
REAL_B :: ZTENDH (NPROMM,NFLEVG), ZTENDQ(NPROMM,NFLEVG)
REAL_B :: PTENDU (NPROMM,NFLEVG), PTENDV(NPROMM,NFLEVG)
REAL_B :: ZTENDQI(NPROMM,NFLEVG), ZTENDQL(NPROMM,NFLEVG)
!
REAL_B :: ZTDTS (NPROMM),ZTDTP (NPROMM,NCSS),ZTDWS (NPROMM)
REAL_B :: ZTDWP (NPROMM),ZTDWL (NPROMM),ZTDSNS(NPROMM)
REAL_B :: ZTDWPI(NPROMM),ZTDWSI(NPROMM)
REAL_B :: ZTDALBNS(NPROMA), ZTDRHONS(NPROMA)
!
REAL_B :: PUT9   (NPROMA,NFLEVG)
REAL_B :: PVT9   (NPROMA,NFLEVG)
REAL_B :: PTT9   (NPROMA,NFLEVG)
REAL_B :: PQT9   (NPROMA,NFLEVG)
REAL_B :: PLT9   (NPROMA,NFLEVG)
REAL_B :: PIT9   (NPROMA,NFLEVG)
REAL_B :: PSVT9  (NPROMA,NFLEVG,NFPASS)
REAL_B :: PVORT9(NPROMA,NFLEVG)
REAL_B :: PUT9L(NPROMA,NFLEVG)
REAL_B :: PVT9L(NPROMA,NFLEVG)
!
!    === COMPUTED BY GPPRE ===
! PPRE0  : (NPROMA,0:NFLEVG)    ; HALF LEVEL PRESSURE
! PPRE0F : (NPROMA,  NFLEVG)    ; FULL LEVEL PRESSURE
!
REAL_B :: PPRE0(NPROMA,0:NFLEVG),PPRE0F(NPROMA,NFLEVG)
!
! PPRE9  : (NPROMA,0:NFLEVG)    ; HALF LEVEL PRESSURE
! PPRE9F : (NPROMA,  NFLEVG)    ; FULL LEVEL PRESSURE
!
REAL_B :: PPRE9(NPROMA,0:NFLEVG),PPRE9F(NPROMA,NFLEVG)
!
!    ==== COMPUTED BY GPXYB ===
! PDELP0 : (NPROMA,0:NFLEVG+1)  ; PRESSURE DIFFERENCE ACROSS LAYERS
! PRDELP0: (NPROMA,  NFLEVG  )  ; THEIR INVERSE
! PLNPR0 : (NPROMA,  NFLEVG  )  ; LOGARITHM OF RATIO OF PRESSURE
! PALPH0 : (NPROMA,  NFLEVG  )  ; COEFFICIENTS OF THE HYDROSTATICS
!
REAL_B :: PDELP0(NPROMA,0:NFLEVG+1),PRDELP0(NPROMA,NFLEVG)
REAL_B :: PLNPR0(NPROMA,  NFLEVG  ),PALPH0 (NPROMA,NFLEVG)
!
! PDELP9 : (NPROMA,0:NFLEVG+1)  ; PRESSURE DIFFERENCE ACROSS LAYERS
! PRDELP9: (NPROMA,  NFLEVG  )  ; THEIR INVERSE
! PLNPR9 : (NPROMA,  NFLEVG  )  ; LOGARITHM OF RATIO OF PRESSURE
! PALPH9 : (NPROMA,  NFLEVG  )  ; COEFFICIENTS OF THE HYDROSTATICS
!
REAL_B :: PDELP9(NPROMA,0:NFLEVG+1),PRDELP9(NPROMA,NFLEVG)
REAL_B :: PLNPR9(NPROMA,  NFLEVG  ),PALPH9 (NPROMA,NFLEVG)
!
!    ==== USED IN NON HYDROSTATIC ===
!
!    ==== COMPUTED BY GPRCP ===
! PR0   : (NPROMA,NFLEVG)     ; R
! PCP0  : (NPROMA,NFLEVG)     ; CP
!
REAL_B :: PR0(NPROMA,NFLEVG),PCP0(NPROMA,NFLEVG)
!
! PR9   : (NPROMA,NFLEVG)     ; R
! PCP9  : (NPROMA,NFLEVG)     ; CP
!
REAL_B :: PR9(NPROMM,NFLEVG),PCP9(NPROMM,NFLEVG)
!
!    ==== COMPUTED BY GPGEO ===
! PPHI0  : (NPROMA,0:NFLEVG)    ; HALF LEVEL GEOPOTENTIAL HEIGHT
! PPHIF0 : (NPROMA,  NFLEVG)    ; FULL LEVEL GEOPOTENTIAL HEIGHT
!
REAL_B :: PPHI0(NPROMA,0:NFLEVG),PPHIF0(NPROMA,NFLEVG)
!
! PPHI9  : (NPROMA,0:NFLEVG)    ; HALF LEVEL GEOPOTENTIAL
! PPHIF9 : (NPROMA,  NFLEVG)    ; FULL LEVEL GEOPOTENTIAL
!
REAL_B :: PPHI9(NPROMM,0:NFLEVG),PPHIF9(NPROMM,NFLEVG)
!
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
!
REAL_B :: PEVEL0(NPROMA,0:NFLEVG)
REAL_B :: PSDVBC0(NPROMA,0:NFLEVG)
REAL_B :: PVVEL0(NPROMA,  NFLEVG)
REAL_B :: PSDFI0(NPROMA,0:NFLEVG)
!
!    ==== SPECIFIC "LVERCOR=T" QUANTITIES ===
!    ==== COMPUTED IN GPVC... ROUTINES ===
!
REAL_B :: PVCTS0F(NPROMVC,NFLEVG)    ! "Ts" on layers.
REAL_B :: PVCASRS0F(NPROMVC,NFLEVG)  ! "a/rs" on layers.
REAL_B :: PVCASRS0H(NPROMVC,0:NFLEVG) ! "a/rs" on interlayers.
REAL_B :: PVCW0F(NPROMVC,NFLEVG)    ! "W" on layers.
!
!    ==== COMPUTED BY CPG  ===
! PMU0  : (NPROMA)      ; SOLAR ANGLE
! PMU0M  : (NPROMA)      ; SOLAR ANGLE (mean between radiation steps)
! PMMU0  : (NPROMA)      ; MEAN SOLAR ANGLE (for given day for simpl.
!                    radiation scheme)
! PCVGQ : (NPROMA,NFLEVG)    ; CONVERGENCE of humidity
! PLCVQ : (NPROMA,NFLEVG)    ; Limited physical contribution to the diagnostic
!                      of moisture convergence
!                      (remove large scale precipitations contribution)
!
REAL_B :: PMU0(NPROMA),PCVGQ(NPROMM,NFLEVG),PLCVQ(NPROMA,NFLEVG)
REAL_B :: PMU0M(NPROMA)
REAL_B :: PMMU0(NPROMA)
!
!
!    TABLEAUX LOCAUX POUR LES PARAMETRISATIONS PHYSIQUES
!    LOCAL ARRAYS FOR PHYSICAL PARAMETERISATIONS
!    ------------------------------------------------------------------
!    ** POUR L IDENTIFICATION DES TABLEAUX, VOIR LES COMMENTAIRES
!    DES ROUTINES LES UTILISANT, EN PARTICULIER APLPAR **
!    ** FOR ARRAYS IDENTIFICATIONS SEE COMMENTS IN ROUTINES
!    USING THEM SPECIALLY IN APLPAR **
!
!    --- CHAMPS DE CONSTANTES EN ALTITUDE ---
!    --- UPPER AIR CONSTANTS FIELDS ---
REAL_B :: PKOZO(NPROMA,NFLEVG*NVCLIS+1)
!    --- CHAMPS DE CONSTANTES EN SUFACE ---
!    --- SURFACE CONSTANT FIELDS ---
REAL_B :: PTSSG(NPROMA,NTSSG)
!
!    --- FLUXES FROM PARAMETERISATIONS ---
REAL_B :: PDIFCQ(NPROMM,0:NFLEVG), PDIFCS(NPROMM,0:NFLEVG)
REAL_B :: PDIFCQL(NPROMM,0:NFLEVG)
REAL_B :: PDIFTQ(NPROMM,0:NFLEVG), PDIFTS(NPROMM,0:NFLEVG)
REAL_B :: PDIFTQL(NPROMM,0:NFLEVG)
REAL_B :: PFCCQN(NPROMM,0:NFLEVG), PFCCQL(NPROMM,0:NFLEVG)
REAL_B :: PFCSQN(NPROMM,0:NFLEVG), PFCSQL(NPROMM,0:NFLEVG)
REAL_B :: PFCQLNG(NPROMM,0:NFLEVG)
REAL_B :: PFCQNG(NPROMM,0:NFLEVG), PFPLCL(NPROMM,0:NFLEVG)
REAL_B :: PFPLCN(NPROMM,0:NFLEVG), PFPLSL(NPROMM,0:NFLEVG)
REAL_B :: PFPLSN(NPROMM,0:NFLEVG), PFRSO (NPROMM,0:NFLEVG,NTSSG+1)
REAL_B :: PFRTH (NPROMM,0:NFLEVG,NTSSG+1), PSTRCU(NPROMM,0:NFLEVG)
REAL_B :: PSTRCV(NPROMM,0:NFLEVG), PSTRDU(NPROMM,0:NFLEVG)
REAL_B :: PSTRDV(NPROMM,0:NFLEVG), PSTRTU(NPROMM,0:NFLEVG)
REAL_B :: PSTRTV(NPROMM,0:NFLEVG)
REAL_B :: PSTRMU(NPROMM,0:NFLEVG)
REAL_B :: PSTRMV(NPROMM,0:NFLEVG)
REAL_B :: PFRMH (NPROMM,0:NFLEVG)
REAL_B :: PFCHOZ(NPROMM,0:NFLEVG)
!
!    --- FLUXES FROM PARAMETERISATIONS AND TENDENCIES COMP.
REAL_B :: ZFP(NPROMM,0:NFLEVG),ZFEPFP(NPROMM,0:NFLEVG)
REAL_B :: PFDIS (NPROMM,0:NFLEVG), PFHP(NPROMM,0:NFLEVG)
REAL_B :: PFHPSL(NPROMM,0:NFLEVG), PFHPSN(NPROMM,0:NFLEVG)
REAL_B :: PFHPCL(NPROMM,0:NFLEVG), PFHPCN(NPROMM,0:NFLEVG)
REAL_B :: PFHSCL(NPROMM,0:NFLEVG), PFHSCN(NPROMM,0:NFLEVG)
REAL_B :: PFHSSL(NPROMM,0:NFLEVG), PFHSSN(NPROMM,0:NFLEVG)
!
!    --- MISCELLANEOUS PARAMETERISATIONS, 2D ARRAYS ---
REAL_B :: ZLSCPE (NPROMM,NFLEVG), ZLH   (NPROMM,NFLEVG)
REAL_B :: PNEB  (NPROMA,NFLEVG), PQLI  (NPROMA,NFLEVG)
REAL_B :: PQICE  (NPROMA,NFLEVG), PRH   (NPROMA,NFLEVG)
!REAL_B :: PQSAT  (NPROMA,NFLEVG)
REAL_B :: ZQW   (NPROMM,NFLEVG)
REAL_B :: ZTW   (NPROMM,NFLEVG)
REAL_B :: PFRSOC(NPROMM,0:1),PFRTHC(NPROMM,0:1)
!
!    --- 1D DIAGNOSTIC FIELDS, SURFACE FLUXES
REAL_B :: ZALB  (NPROMM), ZCD  (NPROMM), ZCDN  (NPROMM)
REAL_B :: ZCH  (NPROMM), ZEMIS (NPROMM)
REAL_B :: PFCHSP(NPROMM,NCSS), PFCLL (NPROMM,NTSSG+1)
REAL_B :: PFCLN (NPROMM,NTSSG+1), PFCS  (NPROMM,NTSSG+1)
REAL_B :: PFEVL (NPROMM,NTSSG+1), PFEVN (NPROMM,NTSSG+1)
REAL_B :: ZFEVI (NPROMM,NTSSG+1)
REAL_B :: PFEVV (NPROMM), PFLWSP(NPROMM), PFTR  (NPROMM)
REAL_B :: PFRSODS(NPROMM),PFRSOPS(NPROMM), PFRTHDS(NPROMM)
REAL_B :: PFONTE(NPROMM), ZGZ0  (NPROMM), ZGZ0H  (NPROMM) , PFGEL(NPROMM)
REAL_B :: PFGELS(NPROMM)
REAL_B :: ZNEIJ(NPROMM),  ZVEG(NPROMM)
REAL_B :: ZQSATS(NPROMA), PRUISL(NPROMM), PRUISP(NPROMM)
REAL_B :: PRUISS(NPROMM), PQS  (NPROMA), ZQS1  (NPROMM)
!
!    --- 1D DIAGNOSTIC FIELDS, TOP FLUXES
REAL_B :: PFRSOPT(NPROMM)
!
!    --- 1D DIAGNOSTIC FIELDS, MOON RADIATION.
! PFRSOLU  : (NPROMM)      ; DOWNWARD LUNAR FLUX AT SURFACE.
REAL_B :: PFRSOLU(NPROMM)
! PMU0LU  : (NPROMM)      ; LUNAR ANGLE.
REAL_B :: PMU0LU(NPROMM)
!
!    --- DIAGNOSTIC FIELDS STATE OF SURFACE BOUNDARY LAYER ---
REAL_B :: PQCLS (NPROMM), PTCLS (NPROMM)
REAL_B :: PUCLS (NPROMM), PVCLS (NPROMM)
REAL_B :: PRHCLS(NPROMM)
!
!    --- DIAGNOSTIC FIELDS CLOUDINESS (Total, High, Medium, Low, Conv.)
REAL_B :: PCLCT (NPROMA), PCLCH (NPROMM), PCLCM (NPROMM)
REAL_B :: PCLCL (NPROMM), PCLCC (NPROMM)
REAL_B :: PCAPE (NPROMM), PMOCON(NPROMM)
REAL_B :: PCLPH(NPROMM), PUGST(NPROMM), PVGST(NPROMM)
!
!    --- DIAGNOSTIC FIELDS STATE OF SURFACE AIR ---
REAL_B :: ZC1 (NPROMM),ZC2 (NPROMM),PCT(NPROMM)
REAL_B :: ZCPS(NPROMM),ZLHS(NPROMM),ZRS(NPROMM)
!
INTEGER_M :: ICLPH(NPROMA)
REAL_B :: PDHSF(NPROMA)
!
!    Surface variables necessary to compute vertical advections
!    in the case "delta m=1".
REAL_B :: PQSOL(NPROMA)
!
!    RADIATION COEFFICIENTS (for preliminary solution)
!
!
REAL_B :: PGP (NPROMA,NGP)
REAL_B :: PGP1(NPROMM,NGPP)
!
!    LOCAL INTEGER SCALARS
INTEGER_M :: IDEBOZ, IDEBOZ1, KEND,&
&IFIELDSS, IFIELDST, INHFIELDS, &
&KPCT, KST, &
&J, &
&JLEV, JROF
!
!    LOCAL LOGICAL SCALARS
LOGICAL :: LDLADVI, LDLADVL,LDLNHSITER, LDLDIAB, LDLADNMI
!
!    LOCAL REAL SCALARS
!
!-------------------------------------------------
! Add declaration of CPG arrays, absent from MF_PHYS,
! and required for the SCM (dynamical arrays).
!-------------------------------------------------
!
REAL_B :: PDTPHY
REAL_B :: POROGL (NPROMA )
REAL_B :: POROGM (NPROMA )
REAL_B :: POROGLL(NPROMNH )
REAL_B :: POROGMM(NPROMNH )
REAL_B :: POROGLM(NPROMNH )
REAL_B :: PQT0L (NPROMA,NFLEVG)
REAL_B :: PQT0M (NPROMA,NFLEVG)
REAL_B :: PRATATH(NPROMA )
REAL_B :: PRATATX(NPROMA)
REAL_B :: PSPT0 (NPROMA)
REAL_B :: PSPT0L(NPROMA)
REAL_B :: PSPT0M(NPROMA)
REAL_B :: PTT0L (NPROMA,NFLEVG)
REAL_B :: PTT0M (NPROMA,NFLEVG)
REAL_B :: PVORT0(NPROMA,NFLEVG)
!
!-------------------------------------------------
! Add declaration of MF_PHYS arrays,
! named PGP() in MF_PHYS, and which
! are used here with "clear name".
! Example: snow coverage writephysio/PSNS0
! is MF_PHYS/.
!-------------------------------------------------
!
REAL_B :: PSNS0 (NPROMA)
REAL_B :: PTP0  (NPROMA)
REAL_B :: PTS0  (NPROMA)
REAL_B :: PWL0  (NPROMA)
REAL_B :: PWP0  (NPROMA)
REAL_B :: PWPI0 (NPROMA)
REAL_B :: PWS0  (NPROMA)
REAL_B :: PWSI0 (NPROMA)
REAL_B :: PALBF (NPROMA) &
& ,PALBSF(NPROMA),PARG(NPROMA),PD2(NPROMA),PEMISF(NPROMA),PGETRL(NPROMA) &
& ,PGZ0F(NPROMA),PGZ0HF(NPROMA),PGZ0RLF(NPROMA),PHV(NPROMA) &
& ,PITM(NPROMA),PIVEG(NPROMA),PLAI(NPROMA)&
& ,PFPLCH(NPROMA,0:NFLEVG),PTCCH(NPROMA),PSCCH(NPROMA),PBCCH(NPROMA),PBLH(NPROMA) &
& ,PRSMIN(NPROMA),PSAB(NPROMA),PVEG0(NPROMA),PVRLAN(NPROMA),PVRLDI(NPROMA)
!
!
!-------------------------------------------------
! Local variables declarations.
!-------------------------------------------------
!
CHARACTER*200 CLDURH,CLFS,CLNOMP
INTEGER_M :: JC,IULLFA,JSTEP,JLON
LOGICAL LLOK, LLTIME_OK
REAL_B :: ZLAT_MODELE,ZLON_MODELE,ZD,ZHOUR,ZRR,ZCONDR,ZPI,ZREQUIRED
REAL_B :: ZDD
!
!
!    ------------------------------------------------------------------
#include "fcttrm.h"
!
!-------------------------------------------------
! Check arguments.
!-------------------------------------------------
!
IF(CDLOCK(1:LEN_TRIM(CDLOCK)) /= 'WRITEPHYSIO') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')
!
! -------------------------------------------------
! Define criteria for choosing profiles.
! -------------------------------------------------
!
!-------------------------------------------------
! 1. Time sampling.
!-------------------------------------------------
!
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
!
!
!-------------------------------------------------
! 2. Space sampling.
!-------------------------------------------------
!
! RAPPEL: en t042: 8000 pdg, en T199: 180000 pdg.
!
IF (LLTIME_OK) THEN
  DO JLON=KST,KEND
    !
    ! -------------------------------------------------
    ! Compute model grid-point lat/lon coordinates.
    ! -------------------------------------------------
    !
    ZLAT_MODELE=ASIN(PGEMU(JLON))
    ZPI=4._JPRB*ATAN(_ONE_)
    ZLON_MODELE=MODULO(PGELAM(JLON)+ZPI,_TWO_*ZPI)-ZPI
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
      LLOK=ZRR > _ZERO_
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
      !
      ! -------------------------------------------------
      ! Write input to physics, redundant
      ! with variables that will be computed by SCM.
      ! -------------------------------------------------
      !
      CALL ECR2DV(IULLFA,'PCVGQ',PCVGQ,JLON,NPROMA,NFLEVG)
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

!     Split of old PNEBH      
      CALL ECR2DF(IULLFA,'PFPLCH',PFPLCH,JLON,NPROMA,NFLEVG)
      IF (LNEBCO.OR.LGWDC) THEN
         CALL ECR1D(IULLFA,'PTCCH',PTCCH,JLON,NPROMA)
         CALL ECR1D(IULLFA,'PSCCH',PSCCH,JLON,NPROMA)
         CALL ECR1D(IULLFA,'PBCCH',PBCCH,JLON,NPROMA)
      ENDIF
      IF ( LNEBR ) CALL ECR1D(IULLFA,'PBLH' ,PBLH ,JLON,NPROMA)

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
END
