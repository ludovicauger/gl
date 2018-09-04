SUBROUTINE SUQLIMSAT(YDGEOMETRY,YDGFL,YDSP,YDMODEL)

!**** *SUQLIMSAT*  - reads in the TL trajectory of the model
!                  from ARPEGE/GRIB files.

!     Purpose.
!     --------
!        Read in the trajectory

!**   Interface.
!     ----------
!        *CALL* *SUQLIMSAT

!        Explicit arguments :     none
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See RDTRA documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Jean-Noel Thepaut  *ECMWF*   96-02-23

!     Modifications.
!     --------------
!     D.Salmond      : 15-10-01  FULLIMP mods
!     Y.Tremolet     : 02-05-21  Form increment before adding to FG.
!     E. Holm        : 03-04-14  New humidity analysis removes SUGPQLIM
!                                and replaces it with nonlinear inverse
!                                transform from control variables to
!                                increments in SYMTRANSIN (only q so far).
!     M.Hamrud       : 03-08-01  GFL introduction
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     E. Holm        : 04-01-26  Ozone nonlinear analysis version included in SYMTRANSIN.
!     G. Desroziers  : 04-02-18 restore possibility to read low res an and bg separately
!     JJMorcrette 20070226 prognostic aerosols
!     G. Radnoti     : 06-11-28 for model errors: increment as dummy
!     E. Holm        : 07-06-04 Remove zeroing and tapering off of increments at model top
!     E. Holm        : 08-06-09 For conserving interpolation, calculate
!                               global gridpoint ps on each processor in GRID_PSGLOBAL.
!     E. Holm        : 09-06-23 Add back scaling down of model top increments (NLEV_REDINC>0)
!     E. Holm        : 08-11-12 Add background reading (for symtransin) and
!                               clean GEMS contributions 
!     B. Chapnik     : 22-Sep-2008 Introduction of LELAM case
!     F. Bouyssel    : 10-Nov-2009 Remove incremental approach for GP fields
!     P. Marguinaud & R. El Khatib 23-May-2011 option LSUSPQLIM
!     G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!     Y.Bouteloup  (7-10-2013) : Convective variables 
!     A. Inness      : 28-Mar-2012 Changes for CHEM fields
!     T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     O. Marsden     (Aug  2016) Remove use of SPA3, replaced with new YDSP argument
!     S. Remy        : 17 Sep 2016 Changes for aerosols
!     -------------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOMGFL             , ONLY : TGFL
USE TYPE_MODEL         , ONLY : MODEL
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMLUN             , ONLY : NULOUT
USE YOMCT0             , ONLY : LSPRT, LELAM
USE YOMVAR             , ONLY : LSUSPQLIM
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD
USE YOMLCZ 

!   ---------------------------------------------------------------------------
IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL)          ,INTENT(INOUT) :: YDGFL
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSP
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL

REAL(KIND=JPRB), POINTER :: ZSQOLD(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPQ(:,:)

INTEGER(KIND=JPIM) :: ILEVIG, ILEVIG1, ILEVIL1, JGFL, ILEVG, JF, IM, IN
INTEGER(KIND=JPIM) :: JLEV, JSTGLO, ICEND, IBL, JL, JK, JLAT, ILEV0
LOGICAL            :: LLEVIL1, LLSPRT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "spnorm.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "sugpqlim.intfb.h"
#include "suspqlim_part1.intfb.h"
#include "suspqlim_part2.intfb.h"
#include "specrt.intfb.h"
#include "especrt.intfb.h"
#include "sueqlimsat.intfb.h" 


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUQLIMSAT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
  & YDMP=>YDGEOMETRY%YRMP, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, &
  & YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY,YGFL=>YDMODEL%YRML_GCONF%YGFL,YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM0=>YGFL%NDIM0, &
 & NUMFLDS=>YGFL%NUMFLDS, YCHEM=>YGFL%YCHEM, YCOMP=>YGFL%YCOMP, YDAL=>YGFL%YDAL, &
 & YDOM=>YGFL%YDOM, YI=>YGFL%YI, YICONV=>YGFL%YICONV, YL=>YGFL%YL, &
 & YLCONV=>YGFL%YLCONV, YO3=>YGFL%YO3, YQ=>YGFL%YQ, YR=>YGFL%YR, &
 & YRCONV=>YGFL%YRCONV, YS=>YGFL%YS, YSCONV=>YGFL%YSCONV, YTKE=>YGFL%YTKE, &
 & YUAL=>YGFL%YUAL, YUOM=>YGFL%YUOM, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL, NSPEC2=>YDDIM%NSPEC2, &
 & NS2D=>YDDIMF%NS2D, NS3D=>YDDIMF%NS3D, &
 & NSMAX=>YDDIM%NSMAX,NMSMAX=>YDDIM%NMSMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG, &
 & GFL=>YDGFL%GFL, &
 & NPSP=>YDMP%NPSP, NPTRLL=>YDMP%NPTRLL, NBSETLEV=>YDMP%NBSETLEV, &
 & LCONDWT=>YDPHY%LCONDWT, &
 & LREASUR=>YDPHY%LREASUR, &
 & YRLEP=>YDGEOMETRY%YRELAP, YRLAP=>YDGEOMETRY%YRLAP)


IF (LSUSPQLIM .OR. YQ%LGP) THEN

  WRITE(NULOUT,*) ' SUQLIMSAT: NORMS OF FIELDS BEFORE ADJUSTMENT :'
  CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSP)
  CALL GPNORM_GFL(YDGEOMETRY,YDGFL)

  IF (LSUSPQLIM.AND..NOT.YQ%LGP) THEN

    !*    COMPUTE THE CRITICAL LEVEL TO APPLY Q CORRECTION

    ILEVIG=0
    CALL SUSPQLIM_PART1(YDGEOMETRY,100000._JPRB, 10000._JPRB, ILEVIG,&
                       & ILEVIG1, ILEVIL1, LLEVIL1, ZSQOLD, YDSP)

  ENDIF


  !*    1.2   Convert FG-HR TV to T if necessary.

  IF (LSPRT) THEN
    IF (LELAM) THEN
      CALL ESPECRT(YDGEOMETRY,YDGFL,YGFL,1,YDSP)
    ELSE
      CALL SPECRT(YDGEOMETRY,YDGFL,YGFL,1,YDSP)
    ENDIF
  ENDIF
  LLSPRT=LSPRT
  LSPRT=.FALSE.

!     ------------------------------------------------------------------
!*    5.    Adjust Grid-Point specific humidity if LGPQ
!*          otherwise spectral Q.
!           -------------------------------------------

  IF (YQ%LGP) THEN
    IF (LELAM) THEN
      CALL SUEQLIMSAT(YDGEOMETRY,YDGFL,YDPHY,YDMODEL%YRML_GCONF,YDSP)
    ELSE
      CALL SUGPQLIM(YDGEOMETRY,YDGFL,YGFL,YDSP)
    ENDIF
  ELSEIF (LSUSPQLIM) THEN
    CALL SUSPQLIM_PART2(YDGEOMETRY,YDPHY,ILEVIG,ILEVIG1,ILEVIL1,LLEVIL1,ZSQOLD,YDSP)
  ENDIF

!*    5.3   Convert to RT from T, if necessary.

  LSPRT = LLSPRT
  IF (LSPRT) THEN
    IF (LELAM) THEN
      CALL ESPECRT(YDGEOMETRY,YDGFL,YGFL,0,YDSP)
    ELSE
      CALL SPECRT(YDGEOMETRY,YDGFL,YGFL,0,YDSP)
    ENDIF
  ENDIF

  WRITE(NULOUT,*) ' SUQLIMSAT: NORMS OF FIELDS AFTER ADJUSTMENT :'
  CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSP)
  CALL GPNORM_GFL(YDGEOMETRY,YDGFL)

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUQLIMSAT',1,ZHOOK_HANDLE)
END SUBROUTINE SUQLIMSAT
