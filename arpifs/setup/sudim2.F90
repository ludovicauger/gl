SUBROUTINE SUDIM2

!**** *SUDIM2* - Setting up of the dimensioning of the model

!     Purpose.
!     --------
!           Initialization of YOMDIM, and some prints
!**   Interface.
!     ----------
!        *CALL* *SUDIM2*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

! Modifications
! -------------
!   Modified by M. Hamrud    : 01-03-25 Split SUDIM in SUDIM1 and SUDIM2
!   R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!   D.Salmond (15-10-01) FULLIMP mods
!   J.Vivoda (03-2002) PC schemes for NH dynamics
!   Modified by C. Moussy   : 02-09-06 set NG2D9=3 for 2TL tendency coupling
!   Modified by P.Smolikova  : 02-09-30 option NVDVAR=4 for d4 in NH
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   Modified 09-2002 K. YESSAD: some cleanings and bug corrections in part 5.
!   Modified by JM Audoin : 02-11-29 reset NG2D9=3*IFD2DD 2TL tendency coupling
!   Modified 03-01-31 P.Smolikova : variable d4 in 2tl PC NH
!   Modified 03-06-26 G.Mozdzynski : set NDGSUR=2 unconditionally when LELAM=F
!   C. Fischer 03-04-01 : Added NS1D for aladin consistency
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   06-Jul-2004 K. Yessad  Calculation of NFGPNH has moved in susc2b.
!   R. El Khatib : 04-08-05 call suedim for aladin instead of ellips
!   Modified 01-2005 M.Janiskova : NFGNEWC for stat.cloud scheme
!   Modified by C. Temperton : 04-01-21 Fix for SWE
!   Y.Tremolet    27-Jul-2004 Model error setup
!   R.Engelen     20-Jul-2005 Add greenhouse gases
!   20-Feb-2005 J. Vivoda     GWADV scheme for PC_FULL (d3,d4)
!   M. Drusch     22-Jan-2007 introduce nconf 302
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpolations in NH+LGWADV.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Sep 2008): prune conf 951.
!   K. Yessad (Aug 2009): prune conf 912, externalise conf 911.
!   K. Yessad (Jan 2010): remove useless variables.
!   K. Yessad (Jan 2011): remove NPROMT.
!   R. El Khatib 10-Aug-2011 NIOLEVG management
!   K. YESSAD (Nov 2011): move (NFLSUL,NFLSA,NFLEN) calc. from SUDIM2 to SUDIM1.
!      R. El Khatib : 01-Mar-2012 Cleaning
!   D. Degrauwe  (Feb 2012): Alternative extension zone (E')
!   D. Degrauwe (Feb 2012): allow uneven number of longitudes in LAM grid (NDSUR1=3)
!   R. El Khatib 16-Mar-2012 NPROMA9, NPROMNH9, NPROMVC9, NPROMM9
! End Modifications
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NDGSUR   ,&
 & NDGSAG   ,NDGENG   ,NDLON    ,NDSUR1   ,NDLSUR   ,NDLSM    ,&
 & NFLEVL   ,NFLEVLMX ,NFLEVG   ,NFTHER   ,NFAUX    ,NF3D     ,&
 & NFD2D    ,NFC2D    ,NPROMA   ,NFLSUR   ,NPPM     ,&
 & NPROMB   ,NPROMC   ,NPROMM   ,NVARMAX  ,NMSMAX   ,&
 & NSMAX    ,NSEFRE   ,NSPECG   ,NSPEC2G  ,NS3D     ,&
 & NS2D     ,NS1D     ,NSAUX    ,NCMAX    ,NTCMAX   ,NTMAX    ,&
 & NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NXMAX    ,NXPECG   ,&
 & NRLEVX   ,NPROMNH  ,LVOR     ,LADER    ,LUVDER   ,LSPT     ,&
 & NPROMA9  ,NPROMNH9 ,NPROMVC9 ,NPROMM9  ,&
 & NPROMVC  ,NPROMDLW ,NPROMDLR ,NPROMDLR2,NPROMDLG ,NIOLEVG
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : NCONF    ,NPRTRV   ,LSLAG    ,NSTOP     ,&
 & LNHDYN   ,LELAM    ,LRUBC    ,LVERCOR  ,LR3D     ,LR2D     ,&
 & LFPART2  ,LTWOTL
USE YOMPHY   , ONLY : LMPHYS   
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY   
USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSURF   ,NPSP
USE YOMSIMPHL, ONLY : LSIMPH
USE YOMRCOEF , ONLY : LRCOEF   ,NG3SR    ,NGMTR    ,NLATWR   ,NLATRD   ,&
 & NPCKFSR  ,NPCKFTHR , NEXPBSR ,NEXPBTHR  
USE YOMCVER  , ONLY : LVSPLIP
USE YOM_YGFL , ONLY : YGFL
USE YOMDYNA  , ONLY : LNHX     ,LRWSDLW  ,LRWSDLR  ,LRWSDLR2 ,LRWSDLG

USE YEMDIM, ONLY : NNOEXTZL, NNOEXTZG
USE YOMFPD, ONLY : NFPNOEXTZL, NFPNOEXTZG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IAL1, IAL2, IDLSUR, IFD2DD, IFD2DU, &
 & ILEVPP, IPRUSED, IREST, IWIND, JJ, JROCB

LOGICAL :: LLAEQB,  LLGRID
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suedim.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDIM2',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1. DEFINE SOME SWITCHES.
!        --------------------------

!     IWIND=0 allows to suppress the wind from the model working arrays
IWIND =1
IF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) THEN
  IWIND =0
ENDIF
!     KEEP TRACK OF THE NAMELIST WILL "NPROMA=NPROMB" BEFORE ADAPTING NPROMA
LLAEQB=(NPROMA == NPROMB)

IF(LR3D .OR. ANY(SPREAD(NCONF,1,2) == (/701,901/))) THEN  
  IFD2DD=1
  IF(LRUBC) THEN
    IFD2DU=1
  ELSE
    IFD2DU=0
  ENDIF
ELSEIF(LR2D) THEN  
  IFD2DD=1
  IFD2DU=0
ELSEIF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) THEN
  IFD2DD=0
  IFD2DU=0
ENDIF

!     ------------------------------------------------------------------
!*       2. Initialize collocation grid dimensioning.
!           -----------------------------------------

!*       2.1 CHECK FOR ALIASING.

IAL1=3*NSMAX+2-(2*NDGLG-1)
IAL2=3*NSMAX+2-(NDLON-1)
IF(IAL1 > 0.OR.IAL2 > 0)THEN
  WRITE(UNIT=NULOUT,FMT='('' ******* ALIASING IN THE STRETCHED ''&
   & ,'' COORDINATE MODEL ******** '')')  
ENDIF
IF(IAL1 > 2.OR.IAL2 > 2)THEN
  WRITE(UNIT=NULOUT,FMT='('' ******* ALIASING IN THE UNIFORM   ''&
   & ,'' COORDINATE MODEL ******** '')')  
ENDIF

!*       2.2 Initialize collocation grid dimensioning.

NDGNH =(NDGLG+1)/2
IF (LELAM) THEN
  NDGSUR=0
ELSE
! number of extra-latitudes needed for SL, OBS, FULL-POS 
! and RADIATION interpolations
  NDGSUR=2
ENDIF
NDGSAG=1-NDGSUR
NDGENG=NDGLG+NDGSUR
IF (.NOT.LELAM) THEN
  NDGUNG = NDGSAG
  NDGUXG = NDGENG
  NDLUNG = 1
  NDLUXG = NDLON
ENDIF
IF (LELAM) THEN
  IDLSUR=MAX(NDLON,2*NMSMAX+1)
ELSE
  IDLSUR=MAX(NDLON,2*NSMAX+1)
ENDIF
NDSUR1=3!-MOD(NDLON,2)
NDLSUR=IDLSUR+NDSUR1
IF (NPROMC  /=  0) THEN
  NPROMC=NPROMC+1-MOD(NPROMC,2)
ENDIF
IF(LMPHYS.OR.(LEPHYS.AND..NOT.LAGPHY)) THEN
  NPROMM=NPROMA
ELSE
  NPROMM=1
ENDIF
IF(LSIMPH) THEN
  NPROMM=NPROMA
ENDIF
IF(LNHDYN) THEN
  NPROMNH=NPROMA
ELSE
  NPROMNH=1
ENDIF
IF(LVERCOR) THEN
  NPROMVC=NPROMA
ELSE
  NPROMVC=1
ENDIF
IF(LRWSDLW) THEN
  NPROMDLW=NPROMA
ELSE
  NPROMDLW=1
ENDIF
IF(LRWSDLR) THEN
  NPROMDLR=NPROMA
ELSE
  NPROMDLR=1
ENDIF
IF(LRWSDLR2) THEN
  NPROMDLR2=NPROMA
ELSE
  NPROMDLR2=1
ENDIF
IF(LRWSDLG) THEN
  NPROMDLG=NPROMA
ELSE
  NPROMDLG=1
ENDIF

IF (LTWOTL.OR.(.NOT.LSLAG)) THEN
  NPROMVC9=1
ELSE
  NPROMVC9=NPROMVC
ENDIF
IF (LTWOTL) THEN
  NPROMA9=1
  NPROMM9=1
  NPROMNH9=1
ELSE
  NPROMA9=NPROMA
  NPROMM9=NPROMM
  NPROMNH9=NPROMNH
ENDIF

NDLSM=NDLSUR-1
!     RESTORE THE NAMELIST WILL "NPROMA=NPROMB"
IF(LLAEQB)NPROMB=NPROMA

WRITE(NULOUT,'('' COLLOCATION GRID DIMENSIONING '')')
WRITE(UNIT=NULOUT,FMT='('' NDGLG ='',I6,'' NDGNH ='',I6,&
 & '' NDGSUR='',I6,'' NDGSAG ='',I6,'' NDGENG ='',I6,/,&
 & '' NDLON ='',I6,'' NDSUR1='',I6,'' NDLSUR='',I6,'' NDLSM ='',I6,/,&
 & '' NDGUNG ='',I6,'' NDGUXG ='',I6,'' NDLUNG ='',I6,'' NDLUXG ='',I6,/,&
 & '' NPROMA='',I6,'' NPROMM='',I6,'' NPROMNH='',I6,/,&
 & '' NPROMB='',I6,'' NPROMC='',I6,'' NPROMVC='',I6 &
 & )')&
 & NDGLG ,NDGNH ,NDGSUR,NDGSAG,NDGENG,NDLON ,NDSUR1,NDLSUR,NDLSM,&
 & NDGUNG,NDGUXG,NDLUNG,NDLUXG,NPROMA,NPROMM,&
 & NPROMNH,NPROMB,NPROMC,NPROMVC  
WRITE(UNIT=NULOUT,FMT='('' NPROMDLW ='',I6,'' NPROMDLR ='',I6,&
 & '' NPROMDLR2 ='',I6,'' NPROMDLG ='',I6)')&
 & NPROMDLW,NPROMDLR,NPROMDLR2,NPROMDLG
WRITE(UNIT=NULOUT,FMT='('' NPROMA9 ='',I6,'' NPROMM9 ='',I6,'' NPROMNH9 ='',I6, &
 & '' NPROMVC9 ='',I6)') NPROMA9,NPROMM9,NPROMNH9,NPROMVC9

!*       2.3 check that Eulerian scheme is not being used on linear grid

IF( .NOT.LELAM )THEN
  LLGRID=NSMAX > (NDLON+3)/3
ELSE
  LLGRID=NSMAX > (NDGLG -1)/3 .OR. NMSMAX > (NDLON -1)/3
ENDIF

! k.y.: do not put an abort here, only a warning!
!       It is highly recommended to avoid the use of an Eulerian scheme
!       on linear grids, because of aliasing, but such a possibility
!       must be kept at least for informatical validation.
!       Such a recommandation is valid for all configurations using
!       an advection scheme, not only for configuration 1.
IF ((NCONF == 1.OR.NCONF == 302).AND.LLGRID.AND..NOT.LSLAG.AND.NSTOP > 0) THEN
  WRITE(NULOUT,*) 'WARNING IN SUDIM2:SL SHOULD BE USED ON LINEAR GRID'
ENDIF

!     ------------------------------------------------------------------
!*       3. Initialize the number of fields in model
!           ----------------------------------------

NFTHER=0
IF(LSPT)  NFTHER=NFTHER+1
IF(LNHDYN) THEN
  NFTHER=NFTHER+2
  ! Add X term among NFTHER
  IF(LNHX) NFTHER=NFTHER+1
ENDIF

NF3D  =2*IWIND+NFTHER+YGFL%NUMSPFLDS

IF(.NOT.LADER)THEN
  LVOR=.FALSE.
  LUVDER=.FALSE.
ENDIF

! ------------------------------------------------------------------

!     Determine number of local levels for Fourier and Legendre calculations
!     This is based on the supplied NFLEVG and NPRTRV

IPRUSED=MIN(NFLEVG+1,NPRTRV)
ILEVPP=NFLEVG/NPRTRV
IREST=NFLEVG-ILEVPP*NPRTRV

DO JROCB=1,NPRTRV
  IF(JROCB <= IREST) THEN
    NUMLL(JROCB)=ILEVPP+1
  ELSE
    NUMLL(JROCB)=ILEVPP
  ENDIF
ENDDO
NUMLL(IPRUSED+1:NPRTRV+1)=0

!     Define local definitions for this processor set

NFLEVL=NUMLL(MYSETV)
NFLEVLMX=NUMLL(1)
IF(LVSPLIP.AND.NFLEVL /= NFLEVG) CALL ABOR1&
 & (' ABORT IN SUDIM2: NFLEVL /= NFLEVG => GLOBAL VERTICAL SPLINE&
 & INTERPOLATION NOT POSSIBLE! Set LVSPLIP=.F. in suct0.')  

DO JROCB=1,IPRUSED
  NPSURF(JROCB)=0
ENDDO
NPSURF(IPRUSED)=1
NPSP=NPSURF(MYSETV)
!!li  NFLSUR =NFLEVL+1-MOD(NFLEVL,2)
!!li  Fix until IFS works if NFLSUR>NFLEVL
NFLSUR=NFLEVL

NFD2D=IFD2DD+IFD2DU

!     Some printings

WRITE(NULOUT,'('' NUMBER OF FIELDS '')')
WRITE(UNIT=NULOUT,FMT='('' NFLEVL ='',I6,&
 & '' NPSP='',I6,'' NFTHER='',I6,&
 & '' NFAUX ='',I6,'' NF3D  ='',I6,&
 & '' NFD2D ='',I6,'' NFC2D ='',I6)')&
 & NFLEVL,NPSP,NFTHER,NFAUX,NF3D,NFD2D ,NFC2D  
WRITE(UNIT=NULOUT,FMT='('' NFLSUR ='',I6,'' NPPM = '',I6)') NFLSUR,NPPM
WRITE(UNIT=NULOUT,FMT='('' NRLEVX='',I10, '' NIOLEVG = '',I10)') NRLEVX, NIOLEVG

!     ------------------------------------------------------------------
!*       5. Initialize grid point array dimensioning.
!           ----------------------------------------

!*       5.4      SPECIFIC VARIABLES FOR TRANSMISSION COEFFICIENTS.

IF (LRCOEF) THEN
  NG3SR=17
  NGMTR=1
ELSE
  NG3SR=0
  NGMTR=0
ENDIF

NLATWR=0
NLATRD=0
NPCKFSR=1
NPCKFTHR=1
NEXPBSR=6
NEXPBTHR=6

!*       5.5      PRINTINGS.

WRITE(NULOUT,'('' GRID POINT ARRAY DIMENSIONING '')')
WRITE(UNIT=NULOUT,FMT='(&
 & '' LVOR  ='',L2,'' LADER ='',L2,&
 & '' LUVDER='',L2)')&
 & LVOR  ,LADER, LUVDER  
WRITE(UNIT=NULOUT,FMT='('' NG3SR = '',I6,'' NGMTR = '',I6)') NG3SR,NGMTR

!     ------------------------------------------------------------------
!*       6. Initialize Laplace space dimensioning.
!           --------------------------------------

NS3D  =NF3D
NS2D  =NFD2D+NFC2D
NS1D  =2
NSAUX=NFAUX
NXPECG=(NXMAX+1)*(NXMAX+2)/2

!     Local view versions of NSPEC, NSPEC2, .. are defined in sump.F
!     Calculation of NSEFRE in the case of ALADIN and ARPEGE

IF (LELAM) THEN
  CALL SUEDIM(NSEFRE,NSPECG)
  IF (LFPART2) THEN
    NNOEXTZG=NFPNOEXTZG
    NNOEXTZL=NFPNOEXTZL
  ENDIF
  ! daand: fix for run with E'-zone, in which case the C+I+E-zone may be odd.
  ! I know this is quite dirty, but NNOEXTZG and NNOEXTZL are not known yet when NDLSUR is calculated.
  IF (NNOEXTZG>0.OR.NNOEXTZL>0) THEN
    IDLSUR=NDLON
    NDSUR1=3
    NDLSUR=IDLSUR+NDSUR1
  ENDIF
ELSE
  NSEFRE=(NSMAX+1)*(NSMAX+1)
  NSPECG=(NSMAX+1)*(NSMAX+2)/2
ENDIF
NSPEC2G=NSPECG*2

WRITE(NULOUT,'('' LAPLACE SPACE DIMENSIONING '')')
WRITE(NULOUT,'('' NSMAX ='',I6,'' NMSMAX='',I6,&
 & '' NSEFRE='',I8,'' NSPECG ='',I6,&
 & '' NSPEC2G='',I8,'' NS3D  ='',I6,&
 & '' NS2D  ='',I6,'' NS1D  ='',I6,&
 & '' NSAUX ='',I6)')&
 & NSMAX ,NMSMAX,NSEFRE,NSPECG,NSPEC2G,NS3D,NS2D,NS1D,NSAUX  
WRITE(NULOUT,'('' NVARMAX ='',I6)') NVARMAX
WRITE(NULOUT,'('' NTCMAX ='',I6)') NTCMAX
WRITE(NULOUT,'('' NCMAX ='',I6,&
 & '' NXMAX ='',I6,'' NXPECG='',I6,'' NTMAX ='',I6)')&
 & NCMAX ,NXMAX ,NXPECG ,NTMAX  
WRITE(NULOUT,'('' NPSURF '')')
WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(NPSURF(JJ),JJ=1,NPRTRV)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDIM2',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIM2
