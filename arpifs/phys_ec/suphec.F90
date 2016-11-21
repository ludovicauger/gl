SUBROUTINE SUPHEC(YDGEOMETRY,KULOUT)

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
!      K. Yessad (July 2014): Move some variables.
!      F. Vana & M. Kharoutdinov 09-Feb-2015: Consistency check for CRM sub-model top.
!      R. El Khatib 27-Apr-2015 Systematic call to the surface
!      E. Dutra 11-Oct-2016 : Add NCSNEC to SUSURF CALL (preparation for snow multi-layer)
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDPHY  , ONLY : YRDPHY
USE YOELW    , ONLY : NSIL, TSTAND, XP
USE YOESW    , ONLY : RSUN
USE YOMSW15  , ONLY : RSUN15
USE YOMCST   , ONLY : RD, RV, RCPD, RLVTT, RLSTT, RLMLT, RTT
USE YOETHF   , ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5IES,&
 & RVTMP2, RHOH2O, R5ALVCP, R5ALSCP, RALVDCP, RALSDCP, RALFDCP,&
 & RTWAT, RTBER, RTBERCU, RTICE, RTICECU, RTWAT_RTICE_R, RTWAT_RTICECU_R,&
 & RKOOP1, RKOOP2 
USE YOMPHY   , ONLY : YRPHY
USE YOERAD   , ONLY : YRERAD
USE YOE_TILE_PROP, ONLY : YRTILEPROP
USE YOEPHY   , ONLY : YREPHY
USE YOEVDF   , ONLY : NVTYPES
USE YOMMP0   , ONLY : LSCMEC
USE YOMCT0   , ONLY : LROUGH, REXTZ0M, REXTZ0H, LECMWF, LR2D
USE YOM_PHYS_GRID, ONLY : PHYS_GRID
USE YOMCOAPHY, ONLY : YRCOAPHY
USE YOMDYNCORE,ONLY : RCORIOI, RPLRG
USE YOMMCC    ,ONLY : YRMCC
USE CRMDIMS  , ONLY : CRM_NZ
USE YOMVERT  , ONLY : VP00

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!     ------------------------------------------------------------------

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

REAL(KIND=JPRB) :: ZPRES(0:YDGEOMETRY%YRDIMV%NFLEVG),ZPRESF(YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZETA(YDGEOMETRY%YRDIMV%NFLEVG),ZETAH(0:YDGEOMETRY%YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: JK,IGRID, ISMAX, ILEV, ITOL, JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUPHEC',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDSTA=>YDGEOMETRY%YRSTA,  &
 & YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDSTADLR=>YDGEOMETRY%YRSTADLR,  &
 & YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDVSPLIP=>YDGEOMETRY%YRVSPLIP,  &
 & YDVSLETA=>YDGEOMETRY%YRVSLETA, &
  & YDHSLMER=>YDGEOMETRY%YRHSLMER, YDCSGEOM=>YDGEOMETRY%YRCSGEOM, YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,  &
  & YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NPHYINT=>YRCOAPHY%NPHYINT, &
 & NDGLG=>YDDIM%NDGLG, NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NSMAX=>YDDIM%NSMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LTPROF=>YRDPHY%LTPROF, NCOM=>YRDPHY%NCOM, NCSS=>YRDPHY%NCSS, &
 & NTILES=>YRDPHY%NTILES, NCSNEC=>YRDPHY%NCSNEC,&
 & LEAGS=>YREPHY%LEAGS, LECTESSEL=>YREPHY%LECTESSEL, LEFLAKE=>YREPHY%LEFLAKE, &
 & LELAIV=>YREPHY%LELAIV, LEOCCO=>YREPHY%LEOCCO, LEOCLA=>YREPHY%LEOCLA, &
 & LEOCML=>YREPHY%LEOCML, LEOCSA=>YREPHY%LEOCSA, LEOCWA=>YREPHY%LEOCWA, &
 & LEPHYS=>YREPHY%LEPHYS, LESN09=>YREPHY%LESN09, LESSRO=>YREPHY%LESSRO, LESNML => YREPHY%LESNML,&
 & LEVGEN=>YREPHY%LEVGEN, LOCMLTKE=>YREPHY%LOCMLTKE, RLAIINT=>YREPHY%RLAIINT, &
 & RTHRFRTI=>YREPHY%RTHRFRTI, YSURF=>YREPHY%YSURF, &
 & LCCNL=>YRERAD%LCCNL, LCCNO=>YRERAD%LCCNO, LEMODAL=>YRERAD%LEMODAL, &
 & NSW=>YRERAD%NSW, NTSW=>YRERAD%NTSW, RCCNLND=>YRERAD%RCCNLND, &
 & RCCNSEA=>YRERAD%RCCNSEA, &
 & RCIMIN=>YREPHY%RCIMIN,LMCCDYNSEAICE=>YRMCC%LMCCDYNSEAICE,&
 & LNEMO1WAY=>YRMCC%LNEMO1WAY, &
 & LRAY=>YRPHY%LRAY, LRAYFM15=>YRPHY%LRAYFM15)
!     ------------------------------------------------------------------

!*         0.2    DEFINING DERIVED CONSTANTS FROM UNIVERSAL CONSTANTS
!                 ---------------------------------------------------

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
  IGRID=NDGLG
ELSE
  ISMAX=PHYS_GRID%NSMAX
  IGRID=PHYS_GRID%NDGLG
ENDIF

RKOOP1=2.583_JPRB
RKOOP2=0.48116E-2_JPRB

!     ------------------------------------------------------------------
!*         0.5    DEFINE STANDARD ATMOSPHERE VERTICAL CONFIGURATION
!                 -------------------------------------------------

ZPRES(NFLEVG)=VP00

CALL GPHPRE(1,NFLEVG,1,1,YDVAB,ZPRES,PRESF=ZPRESF)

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

CALL SUCUMF(YDSTA,YDDIMV,IGRID)

!     ------------------------------------------------------------------

!*         3.     SETTING CONSTANTS FOR NEW LINEARIZED CONVECTION SCHEME
!                 ------------------------------------------------------

CALL SUCUMF2(YDSTA,YDDIMV,IGRID)

!     ------------------------------------------------------------------
!*         4a.     SETTING CONSTANTS FOR GRAVITY WAVE DRAG SCHEME
!                 ----------------------------------------------

CALL SUGWD(YDSTA,KULOUT, NFLEVG, YDVAB%VAH, YDVAB%VBH )

!*         4b.   SETTING CONSTANTS FOR WARNER-MCINTYRE-SCINOCCA NON-OROGRAPHIC GW SCHEME
!                -----------------------------------------------------------------------

CALL SUGWWMS(YDSTA,YDDIMV,IGRID)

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
  CALL SUECRAD15(YDGEOMETRY,KULOUT, NFLEVG, ZETAH )
ELSE
  CALL SUECRAD(YDGEOMETRY,KULOUT, NFLEVG, ZETAH )
ENDIF
CALL GSTATS(1811,3)

!     ------------------------------------------------------------------
!*         7.     SETTING CONSTANTS FOR SURFACE SCHEME
!                 ------------------------------------

! Check minimum ice fraction and set appropiate values if not set.
IF (RCIMIN<0.0_JPRB) THEN
  IF (LMCCDYNSEAICE.AND.(.NOT.LNEMO1WAY)) THEN
    RCIMIN=0.005_JPRB
  ELSE 
    RCIMIN=0.02_JPRB
  ENDIF
ENDIF
WRITE(KULOUT,'(A,F7.4)')&
   & 'SUPHEC: Minimum ice fraction is ', RCIMIN

IF (LRAYFM15) THEN
   CALL SUSURF(KSW=NSW,KCSS=NCSS,KCSNEC=NCSNEC,KSIL=NSIL,KCOM=NCOM,KTILES=NTILES,&
    & KTSW=NTSW,&
    & LD_LEFLAKE=LEFLAKE,LD_LEOCML=LEOCML,LD_LOCMLTKE=LOCMLTKE,&
    & LD_LLCCNL=LCCNL,LD_LLCCNO=LCCNO,LD_LEVGEN=LEVGEN,LD_LESSRO=LESSRO,&
    & LD_LELAIV=LELAIV,LD_LECTESSEL=LECTESSEL,LD_LEAGS=LEAGS,LD_LESN09=LESN09,LD_LESNML=LESNML,&
    & LD_LEOCWA=LEOCWA,LD_LEOCCO=LEOCCO,LD_LEOCSA=LEOCSA,LD_LEOCLA=LEOCLA,LD_LLE4ALB=LEMODAL,&
    & LD_LSCMEC=LSCMEC,LD_LROUGH=LROUGH,PEXTZ0M=REXTZ0M,PEXTZ0H=REXTZ0H,&
    & PTHRFRTI=RTHRFRTI,PTSTAND=TSTAND,PXP=XP,PRCCNSEA=RCCNSEA,PRCCNLND=RCCNLND,&
    & PRLAIINT=RLAIINT,PRSUN=RSUN15,PRCORIOI=RCORIOI,PRPLRG=RPLRG,YDSURF=YSURF,&
    & PRCIMIN=RCIMIN)

  CALL SURF_INQ(YSURF,KNVTYPES=NVTYPES)
ELSE
   CALL SUSURF(KSW=NSW,KCSS=NCSS,KCSNEC=NCSNEC,KSIL=NSIL,KCOM=NCOM,KTILES=NTILES,&
    & KTSW=NTSW,&
    & LD_LEFLAKE=LEFLAKE,LD_LEOCML=LEOCML,LD_LOCMLTKE=LOCMLTKE,&
    & LD_LLCCNL=LCCNL,LD_LLCCNO=LCCNO,LD_LEVGEN=LEVGEN,LD_LESSRO=LESSRO,&
    & LD_LELAIV=LELAIV,LD_LECTESSEL=LECTESSEL,LD_LEAGS=LEAGS,LD_LESN09=LESN09,LD_LESNML=LESNML,&
    & LD_LEOCWA=LEOCWA,LD_LEOCCO=LEOCCO,LD_LEOCSA=LEOCSA,LD_LEOCLA=LEOCLA,LD_LLE4ALB=LEMODAL,&
    & LD_LSCMEC=LSCMEC,LD_LROUGH=LROUGH,PEXTZ0M=REXTZ0M,PEXTZ0H=REXTZ0H,&
    & PTHRFRTI=RTHRFRTI,PTSTAND=TSTAND,PXP=XP,PRCCNSEA=RCCNSEA,PRCCNLND=RCCNLND,&
    & PRLAIINT=RLAIINT,PRSUN=RSUN,PRCORIOI=RCORIOI,PRPLRG=RPLRG,YDSURF=YSURF,&
    & PRCIMIN=RCIMIN)

  CALL SURF_INQ(YSURF,KNVTYPES=NVTYPES)
ENDIF


!          7.1    Allocate working arrays
IF(NPHYINT == 0)THEN
  ALLOCATE(YRTILEPROP%RUSTRTI(NPROMA,NTILES,NGPBLKS))
  ALLOCATE(YRTILEPROP%RVSTRTI(NPROMA,NTILES,NGPBLKS))
  ALLOCATE(YRTILEPROP%RAHFSTI(NPROMA,NTILES,NGPBLKS))
  ALLOCATE(YRTILEPROP%REVAPTI(NPROMA,NTILES,NGPBLKS))
  ALLOCATE(YRTILEPROP%RTSKTI (NPROMA,NTILES,NGPBLKS))
ELSE
  ALLOCATE(YRTILEPROP%RUSTRTI(PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
  ALLOCATE(YRTILEPROP%RVSTRTI(PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
  ALLOCATE(YRTILEPROP%RAHFSTI(PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
  ALLOCATE(YRTILEPROP%REVAPTI(PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
  ALLOCATE(YRTILEPROP%RTSKTI (PHYS_GRID%NPROMA,NTILES,PHYS_GRID%NGPBLKS))
ENDIF
YRTILEPROP%RUSTRTI(:,:,:) = 0.0_JPRB
YRTILEPROP%RVSTRTI(:,:,:) = 0.0_JPRB
YRTILEPROP%RAHFSTI(:,:,:) = 0.0_JPRB
YRTILEPROP%REVAPTI(:,:,:) = 0.0_JPRB
YRTILEPROP%RTSKTI (:,:,:) = 0.0_JPRB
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

CALL SUCLDP(YDSTA,YDDIMV)

!     ------------------------------------------------------------------

!*        10.     SETTING CONSTANTS FOR WAVE COUPLING
!                 -----------------------------------

CALL SUWCOU

!     ------------------------------------------------------------------
!*         11.   SETTING CONSTANTS FOR LINEARIZED PHYSICS
!                ----------------------------------------

CALL SUPHLI(YDSTA,YDDIMV)

!     ------------------------------------------------------------------
!*         12.   SETTING CONSTANTS FOR METHANE OXIDATION
!                ---------------------------------------

CALL SUMETHOX

!     ------------------------------------------------------------------
!*         13.   SETTING CONSTANTS FOR PROGNOSTIC AEROSOLS
!                -----------------------------------------

! Expensive subroutine fur Fullpos 927:
IF (LEPHYS) CALL SU_AERW(YDGSGEOM_NB,YDGEM)


!     ------------------------------------------------------------------
!*         14.  CONSISTENCY CHECK FOR SP-CRM SCHEME
!

IF (YREPHY%LSPCRM) THEN
  ! Set up the top for the SP computation (it should be bellow 10 hPa)
  ILEV=YDDIMV%NFLEVG
  ITOL=MAX(1,INT(YDDIMV%NFLEVG/20))  ! Tolerance for SP-CRM top
  DO JLEV=1,YDDIMV%NFLEVG
    IF (YDSTA%STPRE(JLEV) > 1000._JPRB) ILEV=MIN(ILEV,JLEV)
  ENDDO
  WRITE(KULOUT,'(1X,A,I3,A)')&
   & ' Upper bound for CRM computation ideally to be at ',YDDIMV%NFLEVG-ILEV+1,&
   & 'th level above the ground.'
  WRITE(KULOUT,'(1X,A,I3,A,I3,A)')&
   & ' The default upper bound is ',CRM_NZ,'  Tolerance is: ',ITOL,&
   & ' levels.'
  IF (ABS(CRM_NZ-YDDIMV%NFLEVG+ILEV-1) > ITOL ) THEN
    WRITE(KULOUT,'(1X,A,A)') ' The super-parametrization top ',&
   &  'is not consistent with model vertical geometry.'
    WRITE(KULOUT,'(1X,A,A)') ' Please change crm_nz in crmdims module!'
    CALL ABOR1('SUPHEC ERROR: SP-SCM geometry inconsistent with IFS')
  ENDIF
ENDIF
!     ------------------------------------------------------------------

WRITE(UNIT=KULOUT,FMT='('' SUPHEC IS OVER '')')

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUPHEC',1,ZHOOK_HANDLE)
END SUBROUTINE SUPHEC
