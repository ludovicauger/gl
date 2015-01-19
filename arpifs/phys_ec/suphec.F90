SUBROUTINE SUPHEC(KULOUT)

!**** *SUPHEC - INITIALISES PHYSICAL CONSTANTS OF UNCERTAIN VALUE.
!               WITHIN THE E.C.M.W.F. PHYSICS PACKAGE

!     PURPOSE.
!     --------

!          THIS ROUTINE SETS THE VALUES FOR THE PHYSICAL CONSTANTS USED
!     IN THE PARAMETERIZATION ROUTINES WHENEVER THESE VALUES ARE NOT
!     KNOWN WELL ENOUGH TO FORBID ANY TUNING OR WHENEVER THEY ARE
!     SUBJECT TO AN ARBITRARY CHOICE OF THE MODELLER. THESE CONSTANTS
!     ARE DISTRIBUTED IN COMMON DECKS *YOEXXXX* WHERE XXXX CORRESPONDS
!     TO THE INDIVIDUAL PHYSICAL PARAMETRIZATION

!**   INTERFACE.
!     ----------

!          *SUPHEC* IS CALLED FROM *SUPHY*

!     METHOD.
!     -------

!          NONE.

!     EXTERNALS.
!     ----------

!          *SUECRAD*, *SUCUMF*, *SUCUMF2*,*SUVDFS*, *SUSURF*
!          *SUECRAD15*, *SUCLOP15*
!          *SUGWD*, *SUGWWMS*, *SUCLD*, *SUCOND*, *SUPHLI*, *SUMETHOX*
!          *SU_AERW*

!     REFERENCE.
!     ----------

!          SEE PHYSICAL ROUTINES FOR AN EXACT DEFINITION OF THE CONSTANTS.

!     AUTHOR.
!     -------
!      J.-J. MORCRETTE  E.C.M.W.F.    91/06/15  ADAPTATION TO I.F.S.

!     MODIFICATIONS
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      P.Viterbo     24-May-2004 surf library
!      P.Viterbo     03-Dec-2004 Include user-defined RTHRFRTI
!      M.Ko"hler     03-Dec-2004 cp,moist=cp,dry
!      P.Viterbo     10-Jun-2005 Externalise surf
!      R. El Khatib & J-F Estrade  20-Jan-2005 Default PRSUN for FMR15
!      D.Salmond     22-Nov-2005 Mods for coarser/finer physics
!      P. Lopez      21-Aug-2006 Added call to SUCUMF2 (new linearized convec)
!      JJMorcrette   20060525    MODIS albedo
!      G. Balsamo    20070115    New Hydrology (Van Genuchten + Orog. runoff)
!      G. Balsamo    20080407    Lake model (FLAKE)
!      P. Bechtold   04-Oct-2008 Added call to SUGWWMS
!      G. Balsamo    20081013    Switch for snow liquid water
!      S. Boussetta/G.Balsamo      May 2009   (Add switch for variable LAI: LELAIV)
!      R. El Khatib  05-Aug-2009 protect call to su_aerw
!      R. Forbes     Oct 2010   Set up constants for 550nm optical depth diag
!      S. Boussetta  20101112   Add switch for CTESSEL interactive LAI: RLAIINT
!      P. Bechtold   11-Mar-2011 Changed wrong definition not value of RHOH2O
!      G. Balsamo    June 2011  Add swith for LEAGS (modularity of CO2&Evap)
!      P. Bechtold   26-03-2012 Add RCORIOI RPLRG for small planet
!      J. Hague      21-08-2013 Remove YSP_SBD and Compute ICCS
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDPHY  , ONLY : YRDPHY
USE YOELW    , ONLY : NSIL, TSTAND, XP
USE YOESW    , ONLY : RSUN
USE YOMSW15  , ONLY : RSUN15
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMVERT  , ONLY : YRVAB
USE YOMCST   , ONLY : RD, RV, RCPD, RLVTT, RLSTT, RLMLT, RTT
USE YOETHF   , ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5IES, &
 & RVTMP2, RHOH2O, R5ALVCP, R5ALSCP, RALVDCP, RALSDCP, RALFDCP, &
 & RTWAT, RTBER, RTBERCU, RTICE, RTICECU, RTWAT_RTICE_R, RTWAT_RTICECU_R, &
 & RKOOP1, RKOOP2 
USE YOMPHY   , ONLY : YRPHY
USE YOERAD   , ONLY : NSW, NTSW, LCCNL, LCCNO, LEMODAL, RCCNSEA, RCCNLND
USE YOE_TILE_PROP, ONLY : RUSTRTI, RVSTRTI, RAHFSTI, REVAPTI, RTSKTI
USE YOEPHY   , ONLY : LEPHYS, RTHRFRTI, LEOCWA, LEOCCO, LEOCSA, LEOCLA, &
 & LEVGEN, LESSRO, LEFLAKE, LEOCML, LOCMLTKE, LELAIV, LESN09, LECTESSEL, &
 & LEAGS, RLAIINT
USE YOEVDF   , ONLY : NVTYPES
!J USE YOMCT0   , ONLY : LSCMEC, LROUGH, REXTZ0M, REXTZ0H, 
   USE YOMCT0   , ONLY : LSCMEC, LROUGH, REXTZ0M, REXTZ0H, LECMWF, LR2D
USE YOM_PHYS_GRID, ONLY : PHYS_GRID
USE YOMCOAPHY, ONLY : NPHYINT
USE YOMDYNCORE,ONLY : RCORIOI, RPLRG
!J USE SURFACE_FIELDS_MIX, ONLY : YSP_SBD

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
#include "susurf.h"
#include "surf_inq.h"

#include "gphpre.intfb.h"
#include "sucld.intfb.h"
#include "sucldp.intfb.h"
#include "suclopn.intfb.h"
#include "suclop15.intfb.h"
#include "su_clop550.intfb.h"
#include "sucond.intfb.h"
#include "sucumf.intfb.h"
#include "sucumf2.intfb.h"
#include "suecrad.intfb.h"
#include "suecrad15.intfb.h"
#include "sugwd.intfb.h"
#include "sugwwms.intfb.h"
#include "sumethox.intfb.h"
#include "suphli.intfb.h"
#include "suvdf.intfb.h"
#include "suvdfs.intfb.h"
#include "suwcou.intfb.h"
#include "su_aerw.intfb.h"

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZPRES(0:YRDIMV%NFLEVG),ZPRESF(YRDIMV%NFLEVG), ZETA(YRDIMV%NFLEVG),ZETAH(0:YRDIMV%NFLEVG)
!J--
  INTEGER(KIND=JPIM) :: ICSS

INTEGER(KIND=JPIM) :: JK,ISMAX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*         0.2    DEFINING DERIVED CONSTANTS FROM UNIVERSAL CONSTANTS
!                 ---------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUPHEC',0,ZHOOK_HANDLE)
ASSOCIATE(NTILES=>YRDPHY%NTILES, NCOM=>YRDPHY%NCOM, LTPROF=>YRDPHY%LTPROF, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, &
 & LRAYFM15=>YRPHY%LRAYFM15, LRAY=>YRPHY%LRAY)
CALL GSTATS(1811,0)
!RVTMP2=RCPV/RCPD-1.0_JPRB   !use cp,moist
RVTMP2=0.0_JPRB              !neglect cp,moist
RHOH2O=1000.0_JPRB
R2ES=611.21_JPRB*RD/RV
R3LES=17.502_JPRB
R3IES=22.587_JPRB
R4LES=32.19_JPRB
R4IES=-0.7_JPRB
R5LES=R3LES*(RTT-R4LES)
R5IES=R3IES*(RTT-R4IES)
R5ALVCP=R5LES*RLVTT/RCPD
R5ALSCP=R5IES*RLSTT/RCPD
RALVDCP=RLVTT/RCPD
RALSDCP=RLSTT/RCPD
RALFDCP=RLMLT/RCPD
RTWAT=RTT
RTBER=RTT-5._JPRB
RTBERCU=RTT-5.0_JPRB
RTICE=RTT-23._JPRB
RTICECU=RTT-23._JPRB

RTWAT_RTICE_R=1.0_JPRB/(RTWAT-RTICE)
RTWAT_RTICECU_R=1.0_JPRB/(RTWAT-RTICECU)
IF(NPHYINT == 0) THEN
  ISMAX=NSMAX
ELSE
  ISMAX=PHYS_GRID%NSMAX
ENDIF

RKOOP1=2.583_JPRB
RKOOP2=0.48116E-2_JPRB

!     ------------------------------------------------------------------
!*         0.5    DEFINE STANDARD ATMOSPHERE VERTICAL CONFIGURATION
!                 -------------------------------------------------

ZPRES(NFLEVG)=YRVAB%VP00

CALL GPHPRE(1,NFLEVG,1,1,YRVAB,ZPRES,PRESF=ZPRESF)

DO JK=0,NFLEVG
  ZETAH(JK)= ZPRES(JK)/ZPRES(NFLEVG)
ENDDO
DO JK=1,NFLEVG
  ZETA(JK)= ZPRESF(JK)/ZPRES(NFLEVG)
ENDDO

!     ------------------------------------------------------------------

!*         1.     SETTING CONSTANTS FOR DIAGNOSTIC CLOUD SCHEME
!                 ---------------------------------------------

CALL SUCLD ( NFLEVG , ZETA )

!     ------------------------------------------------------------------

!*         2.     SETTING CONSTANTS FOR LARGE-SCALE CONDENSATION SCHEME
!                 -----------------------------------------------------

CALL SUCOND ( KULOUT )

!     ------------------------------------------------------------------

!*         3.     SETTING CONSTANTS FOR CONVECTION SCHEME
!                 ---------------------------------------

CALL SUCUMF(ISMAX)

!     ------------------------------------------------------------------

!*         3.     SETTING CONSTANTS FOR NEW LINEARIZED CONVECTION SCHEME
!                 ------------------------------------------------------

CALL SUCUMF2(ISMAX)

!     ------------------------------------------------------------------
!*         4a.     SETTING CONSTANTS FOR GRAVITY WAVE DRAG SCHEME
!                 ----------------------------------------------

CALL SUGWD (KULOUT, NFLEVG, YRVAB%VAH, YRVAB%VBH )

!*         4b.   SETTING CONSTANTS FOR WARNER-MCINTYRE-SCINOCCA NON-OROGRAPHIC GW SCHEME
!                -----------------------------------------------------------------------

CALL SUGWWMS(ISMAX)

!     ------------------------------------------------------------------

!*         5.     SETTING CONSTANTS FOR VERTICAL DIFFUSION
!                 ----------------------------------------

CALL SUVDFS

CALL SUVDF

!cccc CALL SUVDFD ( NABLPFR, ABLPLL ) cccccccccccccccccccccccccccccccccc

!     ------------------------------------------------------------------

!*         6.     SETTING CONSTANTS FOR RADIATION SCHEME
!                 --------------------------------------

CALL GSTATS(1811,2)
IF (LRAYFM15) THEN
  CALL SUECRAD15 (KULOUT, NFLEVG, ZETAH )
ELSE
  CALL SUECRAD (KULOUT, NFLEVG, ZETAH )
ENDIF
CALL GSTATS(1811,3)

!     ------------------------------------------------------------------
!*         7.     SETTING CONSTANTS FOR SURFACE SCHEME
!                 ------------------------------------
!J---Start---
! - set number of reservoirs: ICSS
ICSS = 0
IF( .NOT. LR2D) THEN
  IF (LECMWF) THEN
    ICSS=4
  ELSE
    IF (LTPROF) THEN
      ICSS=3
    ELSE
      ICSS=1
    ENDIF
  ENDIF
ENDIF
!J---End---


IF (LRAYFM15) THEN
!J CALL SUSURF(KSW=NSW,KCSS=YSP_SBD%NLEVS,KSIL=NSIL,KCOM=NCOM,KTILES=NTILES,&
   CALL SUSURF(KSW=NSW,KCSS=ICSS,KSIL=NSIL,KCOM=NCOM,KTILES=NTILES,&
    & KTSW=NTSW,&
    & LD_LEFLAKE=LEFLAKE,LD_LEOCML=LEOCML,LD_LOCMLTKE=LOCMLTKE,& 
    & LD_LLCCNL=LCCNL,LD_LLCCNO=LCCNO,LD_LEVGEN=LEVGEN,LD_LESSRO=LESSRO,&
    & LD_LELAIV=LELAIV,LD_LECTESSEL=LECTESSEL,LD_LEAGS=LEAGS,LD_LESN09=LESN09,&
    & LD_LEOCWA=LEOCWA,LD_LEOCCO=LEOCCO,LD_LEOCSA=LEOCSA,LD_LEOCLA=LEOCLA,LD_LLE4ALB=LEMODAL,&
    & LD_LSCMEC=LSCMEC,LD_LROUGH=LROUGH,PEXTZ0M=REXTZ0M,PEXTZ0H=REXTZ0H,&
    & PTHRFRTI=RTHRFRTI,PTSTAND=TSTAND,PXP=XP,PRCCNSEA=RCCNSEA,PRCCNLND=RCCNLND,&
    & PRLAIINT=RLAIINT,PRSUN=RSUN15,PRCORIOI=RCORIOI,PRPLRG=RPLRG)
ELSEIF (.NOT.LRAY) THEN
!J CALL SUSURF(KSW=NSW,KCSS=YSP_SBD%NLEVS,KSIL=NSIL,KCOM=NCOM,KTILES=NTILES,&
   CALL SUSURF(KSW=NSW,KCSS=ICSS,KSIL=NSIL,KCOM=NCOM,KTILES=NTILES,&
    & KTSW=NTSW,&
    & LD_LEFLAKE=LEFLAKE,LD_LEOCML=LEOCML,LD_LOCMLTKE=LOCMLTKE,& 
    & LD_LLCCNL=LCCNL,LD_LLCCNO=LCCNO,LD_LEVGEN=LEVGEN,LD_LESSRO=LESSRO,&
    & LD_LELAIV=LELAIV,LD_LECTESSEL=LECTESSEL,LD_LEAGS=LEAGS,LD_LESN09=LESN09,&
    & LD_LEOCWA=LEOCWA,LD_LEOCCO=LEOCCO,LD_LEOCSA=LEOCSA,LD_LEOCLA=LEOCLA,LD_LLE4ALB=LEMODAL,&
    & LD_LSCMEC=LSCMEC,LD_LROUGH=LROUGH,PEXTZ0M=REXTZ0M,PEXTZ0H=REXTZ0H,&
    & PTHRFRTI=RTHRFRTI,PTSTAND=TSTAND,PXP=XP,PRCCNSEA=RCCNSEA,PRCCNLND=RCCNLND,&
    & PRLAIINT=RLAIINT,PRSUN=RSUN,PRCORIOI=RCORIOI,PRPLRG=RPLRG)
ENDIF


CALL SURF_INQ(KNVTYPES=NVTYPES)


!          7.1    Allocate working arrays
IF(NPHYINT == 0)THEN
  ALLOCATE(RUSTRTI(NPROMA,NTILES,NGPBLKS))
  ALLOCATE(RVSTRTI(NPROMA,NTILES,NGPBLKS))
  ALLOCATE(RAHFSTI(NPROMA,NTILES,NGPBLKS))
  ALLOCATE(REVAPTI(NPROMA,NTILES,NGPBLKS))
  ALLOCATE(RTSKTI (NPROMA,NTILES,NGPBLKS))
ELSE
  ALLOCATE(RUSTRTI(PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
  ALLOCATE(RVSTRTI(PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
  ALLOCATE(RAHFSTI(PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
  ALLOCATE(REVAPTI(PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
  ALLOCATE(RTSKTI (PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
ENDIF
RUSTRTI(:,:,:) = 0.0_JPRB
RVSTRTI(:,:,:) = 0.0_JPRB
RAHFSTI(:,:,:) = 0.0_JPRB
REVAPTI(:,:,:) = 0.0_JPRB
RTSKTI (:,:,:) = 0.0_JPRB
CALL GSTATS(1811,1)

!     ------------------------------------------------------------------

!*         8.     SETTING CONSTANTS FOR CLOUD OPTICAL PROPERTIES
!                 ----------------------------------------------

IF (LRAYFM15) THEN
  CALL SUCLOP15
ELSEIF (.NOT.LRAY) THEN
  CALL SUCLOPN(NTSW,NSW,NFLEVG)
ENDIF

! Set up constants for 550nm optical depth diagnostic  
CALL SU_CLOP550

!     ------------------------------------------------------------------

!*         9.     SETTING CONSTANTS FOR PROGNOSTIC CLOUD SCHEME
!                 ----------------------------------------------

CALL SUCLDP

!     ------------------------------------------------------------------

!*        10.     SETTING CONSTANTS FOR WAVE COUPLING
!                 -----------------------------------

CALL SUWCOU

!     ------------------------------------------------------------------
!*         11.   SETTING CONSTANTS FOR LINEARIZED PHYSICS
!                ----------------------------------------

CALL SUPHLI

!     ------------------------------------------------------------------
!*         12.   SETTING CONSTANTS FOR METHANE OXIDATION
!                ---------------------------------------

CALL SUMETHOX

!     ------------------------------------------------------------------
!*         13.   SETTING CONSTANTS FOR PROGNOSTIC AEROSOLS
!                -----------------------------------------

! Expensive subroutine fur Fullpos 927:
IF (LEPHYS) CALL SU_AERW

!     ------------------------------------------------------------------

WRITE(UNIT=KULOUT,FMT='('' SUPHEC IS OVER '')')

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUPHEC',1,ZHOOK_HANDLE)
END SUBROUTINE SUPHEC
