SUBROUTINE RDFPINC(YDGEOMETRY,YDGFL,YDSURF,YDSP,YDCFU,YDXFU,YDMODEL)

!**** *RDFPINC*  - reads in the TL trajectory of the model
!                  from ARPEGE/GRIB files.

!     Purpose.
!     --------
!        Read in the trajectory

!**   Interface.
!     ----------
!        *CALL* *RDFPINC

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
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL             , ONLY : TGFL
USE YOMCFU             , ONLY : TCFU
USE YOMXFU             , ONLY : TXFU
USE TYPE_MODEL         , ONLY : MODEL
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMLUN             , ONLY : NULOUT,NULNAM
USE YOMCT0             , ONLY : LSPRT, LCANARI, NINTERPINCR, LECMWF,LELAM
USE YOM_YGFL           , ONLY : JPAERO
USE YOMMP0             , ONLY : MYSETV
USE YOMCMA             , ONLY : NRESUPD  
USE YOMVAR             , ONLY : NUPTRA, L3DFGAT, LREABVEC, LSUSPQLIM
USE YOMJG              , ONLY : JB_STRUCT
USE YOM_GRIB_CODES     , ONLY : NGRBQ, NGRBO3, NGRBAERLG, NGRBAERSM, &
 &                              NGRBAERMR01, NGRBAERMR02, NGRBAERMR03, NGRBAERMR04, NGRBAERMR05, NGRBAERMR06,&
 &                              NGRBAERMR07, NGRBAERMR08, NGRBAERMR09, NGRBAERMR10, NGRBAERMR11,&
 &                              NGRBAERMR13, NGRBAERMR14, NGRBAERMR15, NGRBAERMR16, NGRBAERMR17, NGRBAERMR18,&
 &                              NGRBGHG
USE YOMSP_PTRS         , ONLY : MSPTR_T,  MSPTR_SP
USE YOM_GRID_BICONSERV , ONLY : RGPPRS_HR, RGPPRS_LR
USE YOMCST             , ONLY : RPI
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD
!USE YOMLAP, ONLY: YRLAP
!USE YEMLAP, ONLY: YRLEP
USE YOMLCZ 

!   ---------------------------------------------------------------------------
IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL)          ,INTENT(INOUT) :: YDGFL
TYPE(TSURF)         ,INTENT(INOUT) :: YDSURF
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSP
TYPE(TCFU)          ,INTENT(INOUT) :: YDCFU
TYPE(TXFU)          ,INTENT(INOUT) :: YDXFU
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL

REAL(KIND=JPRB) :: ZPA35(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS3D),&
 &                 ZPA25(YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS2D)
REAL(KIND=JPRB) :: ZPA37(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS3D),&
 &                 ZPA27(YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS2D)
REAL(KIND=JPRB) :: ZGFL5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM0,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZGFL7(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM0,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB), ALLOCATABLE :: ZAERO(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAERINC(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAER(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAEROFR(:,:,:,:)
! BEN For DUAL CV formulation
REAL(KIND=JPRB), ALLOCATABLE :: ZAEROSM(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAEROLG(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAERINCSM(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAERINCLG(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAERSM(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAERLG(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAEROFRSM(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAEROFRLG(:,:,:,:)

REAL(KIND=JPRB), POINTER :: ZSQOLD(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZAPA3(:,:,:), ZAPA2(:,:), ZAGFL(:,:,:,:)

INTEGER(KIND=JPIM) :: ILEVIG, ILEVIG1, ILEVIL1
INTEGER(KIND=JPIM) :: JGFL, ILEVG
INTEGER(KIND=JPIM), ALLOCATABLE :: IGRBAER(:)
LOGICAL            :: LLEVIL1
INTEGER(KIND=JPIM) :: JLEV, JSTGLO, ICEND, IBL, JAER, JL, JK
! BEN For DUAL CV formulation
INTEGER(KIND=JPIM), ALLOCATABLE :: IGRBAERSM(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IGRBAERLG(:)

REAL(KIND=JPRB) :: ZLATAERO
LOGICAL :: LLAER_ZERO_INC
INTEGER(KIND=JPIM) ::  JLAT, ILEV0

LOGICAL :: LLCOR,  LLREASUR, LLSPRT
INTEGER(KIND=JPIM) :: INREQIN(YDMODEL%YRML_GCONF%YGFL%NUMFLDS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: JF, IM, JNM, IN, IKSTAR 
INTEGER(KIND=JPIM) :: KWTRMIN,KWTRMAX 
REAL(KIND=JPRB), ALLOCATABLE :: ZSPQ(:,:)

#include "gpnorm_gfl.intfb.h"
#include "gpnorm3.intfb.h"
#include "grid_psglobal.intfb.h"
#include "specrt.intfb.h"
#include "spnorm.intfb.h"
#include "sugpqlim.intfb.h"
#include "suinif.intfb.h"
#include "suspqlim_part1.intfb.h"
#include "suspqlim_part2.intfb.h"
#include "symtransin.intfb.h"

#include "especrt.intfb.h"
#include "fkstar.func.h" 
#include "sueqlimsat.intfb.h" 
#include "namlcz.nam.h" 
#include "einv_trans.h" 
#include "edir_trans.h" 
#include "posnam.intfb.h"


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDFPINC',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
  & YDMP=>YDGEOMETRY%YRMP, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, &
  & YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY,YGFL=>YDMODEL%YRML_GCONF%YGFL,YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(NACTAERO=>YGFL%NACTAERO, NDIM=>YGFL%NDIM, NDIM0=>YGFL%NDIM0, &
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
!*    1.    OLD SPECTRAL ARRAY (FG-HR)
!           --------------------------

WRITE(NULOUT,*) ' RDFPINC: NORMS OF HIGH-RES FG'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSP)
CALL GPNORM_GFL(YDGEOMETRY,YDGFL)

LLCOR=.NOT.YQ%LGP .AND..NOT.LECMWF.AND..NOT.(LCANARI.AND.NRESUPD>1)
LLCOR=LLCOR.AND.LSUSPQLIM

IF (LLCOR) THEN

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

IF (NUPTRA>0 .OR. LREABVEC) THEN

!*    1.3   Save FG-HR

  ZPA35(:,:,:)=YDSP%SP3D(:,:,:)
  IF(NPSP == 1) ZPA25(:,:)=YDSP%SP2D(:,:)
  
!*    1.4   FOR CONSERVING INTERPOLATION, CREATE GLOBAL
!*          GRIDPOINT FG-HR SURFACE PRESSURE ON EACH PROCESSOR.

  IF (NINTERPINCR==3) THEN
    IF (.NOT.ALLOCATED(RGPPRS_HR)) ALLOCATE(RGPPRS_HR(NGPTOTG))
    CALL GRID_PSGLOBAL(YDGEOMETRY,ZPA25(1,MSPTR_SP))
  ENDIF

!*    1.5   SAVE GRID-POINT GFL (FG-HR)

  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LGP) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)=&
         & GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) 
      ENDDO
    ENDIF
  ENDDO

!*    1.6 SAVE AEROSOL MIXING RATIOS/FRACTIONS SEPARATELY

IF(NACTAERO > 0) THEN

  IF(JB_STRUCT%JB_DATA%NAEROCV == 2) THEN

! BEN For DUAL CV formulation

    ALLOCATE(IGRBAERSM(JPAERO))
    ALLOCATE(IGRBAERLG(JPAERO))
    ALLOCATE(ZAEROSM(NPROMA,NFLEVG,NACTAERO,NGPBLKS))
    ALLOCATE(ZAEROLG(NPROMA,NFLEVG,NACTAERO,NGPBLKS))
    ALLOCATE(ZTAERINCSM(NPROMA,NFLEVG,NGPBLKS))
    ALLOCATE(ZTAERINCLG(NPROMA,NFLEVG,NGPBLKS))
    ALLOCATE(ZTAERSM(NPROMA,NFLEVG,NGPBLKS))
    ALLOCATE(ZTAERLG(NPROMA,NFLEVG,NGPBLKS))
    ALLOCATE(ZAEROFRSM(NPROMA,NFLEVG,NACTAERO,NGPBLKS))
    ALLOCATE(ZAEROFRLG(NPROMA,NFLEVG,NACTAERO,NGPBLKS))


    IGRBAERSM(1:18) = (/NGRBAERMR01, 999, 999, NGRBAERMR04, 999, 999,&
       & NGRBAERMR07, NGRBAERMR08, NGRBAERMR09,&
       & NGRBAERMR10, NGRBAERMR11, 999, NGRBAERMR13,999,NGRBAERMR15, &
       & NGRBAERMR16, NGRBAERMR17, NGRBAERMR18/)
! BEN activate these lines to use coarse mode mixing ratio instead of total
    IGRBAERLG(1:18) = (/999,NGRBAERMR02, NGRBAERMR03,999,&
       & NGRBAERMR05, NGRBAERMR06, 999,999,999,999,999,999,999, NGRBAERMR14,&
       & 999, 999, 999, 999/)

    ZAEROSM  (:,:,:,:) = 0.0_JPRB
    ZTAERSM  (:,:,:)   = 0.0_JPRB
    ZAEROFRSM(:,:,:,:) = 0.0_JPRB

    ZAEROLG  (:,:,:,:) = 0.0_JPRB
    ZTAERLG  (:,:,:)   = 0.0_JPRB
    ZAEROFRLG(:,:,:,:) = 0.0_JPRB

    DO JGFL=1,NUMFLDS
      DO JAER=1,NACTAERO
        IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == IGRBAERSM(JAER) ) THEN
          DO JSTGLO=1,NGPTOT,NPROMA
            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            IBL=(JSTGLO-1)/NPROMA+1
            ZAEROSM(1:ICEND,1:NFLEVG,JAER,IBL) =&
                                & ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
            ZTAERSM(1:ICEND,1:NFLEVG,IBL) = ZTAERSM(1:ICEND,1:NFLEVG,IBL)&
                               & +ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
          ENDDO
         ENDIF
         IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == IGRBAERLG(JAER)) THEN
          DO JSTGLO=1,NGPTOT,NPROMA
            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            IBL=(JSTGLO-1)/NPROMA+1
            ZAEROLG(1:ICEND,1:NFLEVG,JAER,IBL) =&
                                & ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
            ZTAERLG(1:ICEND,1:NFLEVG,IBL) = ZTAERLG(1:ICEND,1:NFLEVG,IBL)&
                               & +ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
          ENDDO
        ENDIF
      ENDDO
    ENDDO

    DO JAER=1,NACTAERO
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JK=1,NFLEVG
          DO JL=1,ICEND
            IF(ZTAERSM(JL,JK,IBL) > 0.0_JPRB ) THEN
              ZAEROFRSM(JL,JK,JAER,IBL) = ZAEROSM(JL,JK,JAER,IBL)/ZTAERSM(JL,JK,IBL)
            ENDIF
            IF(ZTAERLG(JL,JK,IBL) > 0.0_JPRB ) THEN
              ZAEROFRLG(JL,JK,JAER,IBL) = ZAEROLG(JL,JK,JAER,IBL)/ZTAERLG(JL,JK,IBL)
            ENDIF
          ENDDO
        ENDDO
      ENDDO
    ENDDO

   ELSE

      ALLOCATE(IGRBAER(JPAERO))
      ALLOCATE(ZAERO(NPROMA,NFLEVG,NACTAERO,NGPBLKS))
      ALLOCATE(ZTAERINC(NPROMA,NFLEVG,NGPBLKS))
      ALLOCATE(ZTAER(NPROMA,NFLEVG,NGPBLKS))
      ALLOCATE(ZAEROFR(NPROMA,NFLEVG,NACTAERO,NGPBLKS))

      IGRBAER(1:19) = (/NGRBAERMR01, NGRBAERMR02, NGRBAERMR03, NGRBAERMR04,&
    & NGRBAERMR05, NGRBAERMR06, NGRBAERMR07, NGRBAERMR08, NGRBAERMR09,&
    & NGRBAERMR10, NGRBAERMR11,         999, NGRBAERMR13, NGRBAERMR14,&
    & NGRBAERMR15, NGRBAERMR16, NGRBAERMR17, NGRBAERMR18, NGRBAERLG/)
      ZAERO  (:,:,:,:) = 0.0_JPRB
      ZTAER  (:,:,:)   = 0.0_JPRB
      ZAEROFR(:,:,:,:) = 0.0_JPRB
      DO JGFL=1,NUMFLDS
        DO JAER=1,NACTAERO
          IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == IGRBAER(JAER) ) THEN
            DO JSTGLO=1,NGPTOT,NPROMA
              ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
              IBL=(JSTGLO-1)/NPROMA+1
              ZAERO(1:ICEND,1:NFLEVG,JAER,IBL) =&
                                & ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
              ZTAER(1:ICEND,1:NFLEVG,IBL) = ZTAER(1:ICEND,1:NFLEVG,IBL)&
                               & +ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
            ENDDO
          ENDIF
        ENDDO
      ENDDO
      DO JAER=1,NACTAERO
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          DO JK=1,NFLEVG
            DO JL=1,ICEND
              IF(ZTAER(JL,JK,IBL) > 0.0_JPRB ) THEN
                ZAEROFR(JL,JK,JAER,IBL) = ZAERO(JL,JK,JAER,IBL)/ZTAER(JL,JK,IBL)
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDDO

  ENDIF ! On DUAL CV formulation
ENDIF !On aerosols 

!*    2.    READ HIGH RES BACKGROUND (for symtransin)
!           ------------------------

! Surface fields not needed and not read
  LLREASUR=LREASUR
  LREASUR=.FALSE.
  IF(LECMWF) THEN
    DO JGFL=1,NUMFLDS
!     Add needed gridpoint fields here
      IF(YCOMP(JGFL)%LGP) THEN
        INREQIN(JGFL)=YCOMP(JGFL)%NREQIN
        IF (   YCOMP(JGFL)%IGRBCODE == NGRBQ       .OR.&
           & YCOMP(JGFL)%IGRBCODE == NGRBO3      .OR.&
           & ANY(YCOMP(JGFL)%IGRBCODE == NGRBGHG(:)) .OR.&
           & ANY(YCOMP(JGFL)%IGRBCODE == YCHEM(:)%IGRBCODE .AND. YCHEM(:)%LASSIM) .OR.&
           & YCOMP(JGFL)%IGRBCODE == NGRBAERLG&
           & ) THEN
          YCOMP(JGFL)%NREQIN=1
        ELSE
          YCOMP(JGFL)%NREQIN=0
        ENDIF
      ENDIF
    ENDDO
    CALL SUINIF(YDGEOMETRY,YDGFL,YDSURF,YDSP,YDCFU,YDXFU,YDMODEL,12)
    ZPA37(:,:,:)=YDSP%SP3D(:,:,:)
    IF (NPSP == 1) ZPA27(:,:)=YDSP%SP2D(:,:)
    DO JGFL=1,NUMFLDS
      IF(YCOMP(JGFL)%LGP) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          ZGFL7(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)=&
           & GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) 
        ENDDO
      ENDIF
    ENDDO
  ENDIF   


!*    3.    READ LOW RES INCREMENT
!           ----------------------

!*    3.1   We're only going to read upper-air fields, LR-INC.
!           Not cloud fields. Only total aerosol mixing ratio.

  IF (.NOT. LCONDWT .OR. .NOT. LCANARI .OR. L3DFGAT) THEN
    DO JGFL=1,NUMFLDS
      IF(YCOMP(JGFL)%LGP) THEN
        INREQIN(JGFL)=YCOMP(JGFL)%NREQIN
        IF (   YCOMP(JGFL)%IGRBCODE == NGRBQ       .OR.&
           & YCOMP(JGFL)%IGRBCODE == NGRBO3      .OR.&
           & ANY(YCOMP(JGFL)%IGRBCODE == NGRBGHG(:)) .OR.&
           & ANY(YCOMP(JGFL)%IGRBCODE == YCHEM(:)%IGRBCODE .AND. YCHEM(:)%LASSIM) .OR.&
           & YCOMP(JGFL)%IGRBCODE == NGRBAERLG&
           & ) THEN
          YCOMP(JGFL)%NREQIN=1
        ELSE
          YCOMP(JGFL)%NREQIN=0
        ENDIF
      ENDIF
    ENDDO
  ENDIF

!*    3.2   READ ARPEGE OR GRIB DATA (INCR. IF LECMWF=.T., AN IF LECMWF=.F.), 
!           T not RT.

  CALL SUINIF(YDGEOMETRY,YDGFL,YDSURF,YDSP,YDCFU,YDXFU,YDMODEL,7)
  IF (ALLOCATED(RGPPRS_HR)) DEALLOCATE(RGPPRS_HR)
  IF (ALLOCATED(RGPPRS_LR)) DEALLOCATE(RGPPRS_LR)

  IF(.NOT.LECMWF) THEN

!*    3.3   SAVE ARPEGE LOW RES ANALYSIS

    ALLOCATE(ZAPA3(NFLSUR,NSPEC2,NS3D))
    ALLOCATE(ZAPA2(NSPEC2,NS2D))
    ALLOCATE(ZAGFL(NPROMA,NFLEVG,NDIM0,NGPBLKS))

    ZAPA3(:,:,:)=YDSP%SP3D(:,:,:)
    IF (NPSP == 1) ZAPA2(:,:)=YDSP%SP2D(:,:)

    DO JGFL=1,NUMFLDS
      IF(YCOMP(JGFL)%LGP) THEN
        ZAGFL(1:NPROMA,1:NFLEVG,YCOMP(JGFL)%MP,1:NGPBLKS)=&
         & GFL(1:NPROMA,1:NFLEVG,YCOMP(JGFL)%MP,1:NGPBLKS)
      ENDIF
    ENDDO

!*    3.4   READ ARPEGE LOW RES BACKROUND

    CALL SUINIF(YDGEOMETRY,YDGFL,YDSURF,YDSP,YDCFU,YDXFU,YDMODEL,6)

!*    3.5   COMPUTE LOW RES INCREMENT

    YDSP%SP3D(:,:,:) = ZAPA3(:,:,:) - YDSP%SP3D(:,:,:)
    IF (NPSP == 1) YDSP%SP2D(:,:) = ZAPA2(:,:) - YDSP%SP2D(:,:)

    IF (LELAM) THEN
     ! Clear Vertical divergence and pressure departure                                                                                                                        
     IF ( ASSOCIATED(YDSP%SPD) .AND. ASSOCIATED(YDSP%SVD) ) THEN
      YDSP%SPD(:,:) = 0.0_JPRB
      YDSP%SVD(:,:) = 0.0_JPRB
     ENDIF
    ! - spectral truncation                                                                                                                                                    

     ! Default values (no truncation)                                                                                                                                           
     KWTRMIN=10000
     KWTRMAX=10000
     NWTRMIN0=10000
     NWTRMAX0=10000
     LSPTRLC0=.FALSE.

     CALL POSNAM(NULNAM,'NAMLCZ')
     READ(NULNAM,NAMLCZ)

     KWTRMIN=NWTRMIN0
     KWTRMAX=NWTRMAX0

     WRITE(NULOUT,*) 'Before potential truncation',LSPTRLC0

     IF (LSPTRLC0) THEN

      WRITE(NULOUT,*) 'Write out from truncation for 4D-Var'
      WRITE(NULOUT,*) 'NSMAX,NMSMAX,NSPEC2',NSMAX,NMSMAX,NSPEC2
      WRITE(NULOUT,*) 'KWTRMIN,KWTRMAX',KWTRMIN,KWTRMAX

      DO JF=1,NS3D
       DO JNM=1,NSPEC2
        IM=YRLEP%MVALUE(JNM)
        IN=YRLAP%NVALUE(JNM)
        IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
        IF (IKSTAR>=KWTRMIN .AND. IKSTAR<=KWTRMAX) THEN
!         SPA3(:,JNM,JF) = 0.0_JPRB
         YDSP%SP3D(:,JNM,JF)=0.0_JPRB
        ENDIF
       ENDDO
      ENDDO
      IF (NPSP == 1) THEN
       DO JF=1,NS2D
        DO JNM=1,NSPEC2
         IM=YRLEP%MVALUE(JNM)
         IN=YRLAP%NVALUE(JNM)
         IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
         IF (IKSTAR>=KWTRMIN .AND. IKSTAR<=KWTRMAX) THEN
!          SPA2(JNM,JF) = 0.0_JPRB
         YDSP%SP2D(JNM,JF)=0.0_JPRB
         ENDIF
        ENDDO
       ENDDO
      ENDIF

     ENDIF
    ENDIF

    
    DO JGFL=1,NUMFLDS
        IF(YCOMP(JGFL)%MP == YQ%MP .OR. YCOMP(JGFL)%MP == YO3%MP&
    & .OR. YCOMP(JGFL)%MP == YL%MP .OR. YCOMP(JGFL)%MP == YI%MP&
    & .OR. YCOMP(JGFL)%MP == YR%MP .OR. YCOMP(JGFL)%MP == YS%MP&
    & .OR. YCOMP(JGFL)%MP == YTKE%MP&
    & .OR. YCOMP(JGFL)%MP == YUAL%MP .OR. YCOMP(JGFL)%MP == YDAL%MP&
    & .OR. YCOMP(JGFL)%MP == YUOM%MP .OR. YCOMP(JGFL)%MP == YDOM%MP&
    & .OR. YCOMP(JGFL)%MP == YLCONV%MP .OR. YCOMP(JGFL)%MP == YICONV%MP&
    & .OR. YCOMP(JGFL)%MP == YRCONV%MP .OR. YCOMP(JGFL)%MP == YSCONV%MP&
   & ) THEN

        IF(YCOMP(JGFL)%LGP) THEN

          DO JSTGLO=1,NGPTOT,NPROMA

            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            IBL=(JSTGLO-1)/NPROMA+1

            GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)=&
             & ZAGFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)-&
             & ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)  

          ENDDO

        ENDIF

      ENDIF
    ENDDO
      
    DEALLOCATE(ZAPA3)
    DEALLOCATE(ZAPA2)
    DEALLOCATE(ZAGFL)

    IF (LELAM) THEN

     !     - spectral truncation                                                                                                                                                
     WRITE(NULOUT,*) 'Before potential truncation q',LSPTRLC0
     IF (LSPTRLC0) THEN
      IF (YQ%LGP) THEN

       ! Transform q from gp to spectral space                                                                                                                                  
       ALLOCATE (ZSPQ(NFLEVL,NSPEC2))
       CALL EDIR_TRANS(PSPSCALAR=ZSPQ,&
       & KPROMA=NPROMA,KRESOL=NRESOL,KVSETSC=NBSETLEV,PGP=GFL(:,:,YQ%MP,:))

       ! Spectral smoothenINg of q IN spectral space                                                                                                                            

       DO JNM=1,NSPEC2
        IM=YRLEP%MVALUE(JNM)
        IN=YRLAP%NVALUE(JNM)
        IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
        IF (IKSTAR>=KWTRMIN .AND. IKSTAR<=KWTRMAX) THEN
         ZSPQ(:,JNM) = 0.0_JPRB
        ENDIF
       ENDDO

       ! Transform truncated field back to gridpoINt space                                                                                                                      

       CALL EINV_TRANS(PSPSCALAR=ZSPQ,KVSETSC=NBSETLEV,KPROMA=NPROMA,KRESOL=NRESOL,&
       & PGP=GFL(:,:,YQ%MP,:))

      ENDIF
      DEALLOCATE (ZSPQ)
     ENDIF
    ENDIF
    
  ENDIF

!*    3.6   SPECIAL PRE-PROCESSING OF INCREMENTS

!     3.6.1  Scale down increments near model top before adding to FG-HR  

  IF(LECMWF.AND.JB_STRUCT%CONFIG%NLEV_REDINC > 0 ) THEN
    ILEV0=NPTRLL(MYSETV) - 1
    DO JLEV=1,NFLEVL
      ILEVG=ILEV0+JLEV
      IF(ILEVG <= JB_STRUCT%CONFIG%NLEV_REDINC) THEN
        YDSP%SP3D(JLEV,:,:)=YDSP%SP3D(JLEV,:,:)*JB_STRUCT%JB_DATA%REDINC(ILEVG)
      ENDIF
    ENDDO
    DO JGFL=1,NUMFLDS
      IF(YCOMP(JGFL)%LGP) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,JB_STRUCT%CONFIG%NLEV_REDINC
            GFL(1:ICEND,JLEV,YCOMP(JGFL)%MP,IBL)=&
             & GFL(1:ICEND,JLEV,YCOMP(JGFL)%MP,IBL)*&
             & JB_STRUCT%JB_DATA%REDINC(JLEV)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ENDIF

!     3.6.2 Zero GEMS ozone (GO3) increments in the top 5 model levels

  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == 210203) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        GFL(1:ICEND,1:5,YCOMP(JGFL)%MP,IBL)= 0.0_JPRB
      ENDDO
    ENDIF
  ENDDO

!     3.6.3 Save increments in total aerosol mixing ratio to a specific array
!           Optionally zero out total aerosol increments above ZLATAERO

  LLAER_ZERO_INC = .FALSE. ! Set to true to zero out increments above ZLATAERO
  ZLATAERO= 60._JPRB*RPI/180._JPRB ! 60 degrees

IF(NACTAERO > 0) THEN
 IF(JB_STRUCT%JB_DATA%NAEROCV ==2) THEN

  ZTAERINCSM(:,:,:) = 0.0_JPRB
  ZTAERINCLG(:,:,:) = 0.0_JPRB
  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == NGRBAERLG) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        IF(LLAER_ZERO_INC) THEN
          DO JL=1,ICEND
            JLAT=JSTGLO - 1 + JL
            IF(ABS(YDGSGEOM_NB%GELAT(JLAT)) > ZLATAERO) THEN
             GFL(JL,1:NFLEVG,YCOMP(JGFL)%MP,IBL) = 0.0_JPRB
            ENDIF
          ENDDO
        ENDIF
        ZTAERINCLG(1:ICEND,1:NFLEVG,IBL)=&
           & GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
      ENDDO
     ENDIF
     IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == NGRBAERSM) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        IF(LLAER_ZERO_INC) THEN
          DO JL=1,ICEND
            JLAT=JSTGLO - 1 + JL
            IF(ABS(YDGSGEOM_NB%GELAT(JLAT)) > ZLATAERO) THEN
             GFL(JL,1:NFLEVG,YCOMP(JGFL)%MP,IBL) = 0.0_JPRB
            ENDIF
          ENDDO
        ENDIF
        ZTAERINCSM(1:ICEND,1:NFLEVG,IBL)=&
           & GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
      ENDDO

    ENDIF
  ENDDO

ELSE

  ZTAERINC(:,:,:) = 0.0_JPRB
  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == NGRBAERLG) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        IF(LLAER_ZERO_INC) THEN
          DO JL=1,ICEND
            JLAT=JSTGLO - 1 + JL
            IF(ABS(YDGSGEOM_NB%GELAT(JLAT)) > ZLATAERO) THEN
             GFL(JL,1:NFLEVG,YCOMP(JGFL)%MP,IBL) = 0.0_JPRB
            ENDIF
          ENDDO
        ENDIF
        ZTAERINC(1:ICEND,1:NFLEVG,IBL)=&
           & GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
      ENDDO
    ENDIF
  ENDDO

 ENDIF !BEN on DUAL CV
ENDIF

!*    3.7   NORMS

  WRITE(NULOUT,*) ' RDFPINC: NORMS OF LOW-RES INC'
  CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSP)
  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LGP.AND.(YCOMP(JGFL)%NREQIN==1)) THEN
      CALL GPNORM3(YDGEOMETRY,GFL,NDIM,JGFL,YCOMP(JGFL)%CNAME)
    ENDIF
  ENDDO

!*    4.    ADD LOW RES INCR AND HIGH RES FG
!           --------------------------------


!*    4.1   Add INC-LR to FG-HR
!*          For humidity, use nonlinear inversion of the
!*          control variable

  YDSP%SP3D(:,:,:) = YDSP%SP3D(:,:,:) + ZPA35(:,:,:)
  IF (NPSP == 1) YDSP%SP2D(:,:) = YDSP%SP2D(:,:) + ZPA25(:,:)

  DO JGFL=1,NUMFLDS

    IF(YCOMP(JGFL)%LGP) THEN
      IF(YCOMP(JGFL)%NREQIN==1) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) =&
             & GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)&
             & +ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
          IF(YCOMP(JGFL)%IGRBCODE == NGRBAERLG) THEN
            GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) =&
               & MAX(0.0_JPRB, GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL))
          ENDIF
          IF(ANY(YCOMP(JGFL)%IGRBCODE == YCHEM(:)%IGRBCODE .AND. YCHEM(:)%LASSIM)) THEN
            GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) = &
               & MAX(1.E-14_JPRB, GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL))
          ENDIF
        ENDDO
      ELSE
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)=&
             & ZGFL5(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)
        ENDDO
      ENDIF
    ENDIF
  ENDDO

!*    4.2   SPECIAL POST-PROCESSING OF ANALYSIS

IF(NACTAERO > 0) THEN
 IF(JB_STRUCT%JB_DATA%NAEROCV ==2) THEN

!     4.2.1a Redistribute increments in total aerosol mixing ratio into increment
!           in aerosol mixing ratio according to ZAEROFRSM and ZAEROFRLG saved earlier.

  DO JGFL=1,NUMFLDS
    DO JAER=1,NACTAERO
      IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == IGRBAERSM(JAER)) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) =&
            & GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)&
            & +ZAEROFRSM(1:ICEND,1:NFLEVG,JAER,IBL)*ZTAERINCSM(1:ICEND,1:NFLEVG,IBL)
          GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) =&
            & MAX(0.0_JPRB, GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL))
         ENDDO
       ENDIF
       IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == IGRBAERLG(JAER)) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) =&
            & GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)&
            & +ZAEROFRLG(1:ICEND,1:NFLEVG,JAER,IBL)*ZTAERINCLG(1:ICEND,1:NFLEVG,IBL)
          GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) =&
            & MAX(0.0_JPRB, GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL))
        ENDDO
      ENDIF
    ENDDO
  ENDDO

 ELSE

!     4.2.1b Redistribute increments in total aerosol mixing ratio into increment
!           in aerosol mixing ratio according to ZAEROFR saved earlier.
  
  DO JGFL=1,NUMFLDS
    DO JAER=1,NACTAERO
      IF(YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == IGRBAER(JAER)) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) =&
            & GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL)&
            & +ZAEROFR(1:ICEND,1:NFLEVG,JAER,IBL)*ZTAERINC(1:ICEND,1:NFLEVG,IBL)
          GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) =&
            & MAX(0.0_JPRB, GFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL))
        ENDDO
      ENDIF
    ENDDO
  ENDDO

 ENDIF ! BEN - DUAL CV
ENDIF

! BEN - deallocate aerosol arrays

IF(NACTAERO > 0) THEN
  IF(JB_STRUCT%JB_DATA%NAEROCV == 2) THEN
    DEALLOCATE(IGRBAERSM)
    DEALLOCATE(IGRBAERLG)
    DEALLOCATE(ZAEROSM)
    DEALLOCATE(ZAEROLG)
    DEALLOCATE(ZTAERINCSM)
    DEALLOCATE(ZTAERINCLG)
    DEALLOCATE(ZTAERSM)
    DEALLOCATE(ZTAERLG)
    DEALLOCATE(ZAEROFRSM)
    DEALLOCATE(ZAEROFRLG)
  ELSE
    DEALLOCATE(IGRBAER)
    DEALLOCATE(ZAERO)
    DEALLOCATE(ZTAERINC)
    DEALLOCATE(ZTAER)
    DEALLOCATE(ZAEROFR)
  ENDIF !BEN - DUAL CV
ENDIF
!     4.2.2 Nonlinear inverse transform of humidity (and optionally ozone)

  IF (YQ%LGP) THEN
    IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM .OR.&
      & JB_STRUCT%CONFIG%LJB_NONLINEAR_CVO3) THEN
      WRITE(NULOUT,*) ' RDFPINC: NORMS BEFORE NONLINEAR CVHUM/O3'
      CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSP)
      CALL GPNORM_GFL(YDGEOMETRY,YDGFL)
      IF (.NOT. LECMWF) THEN
!       MF need to provide HR BG here, for now use FG
        ZPA37(:,:,MSPTR_T)=ZPA35(:,:,MSPTR_T)
        ZPA27(:, MSPTR_SP)=ZPA25(:, MSPTR_SP)
        ZGFL7(:,:,:,:)=ZGFL5(:,:,:,:)
      ENDIF
      CALL SYMTRANSIN(YDGEOMETRY,YGFL,ZPA35(1,1,MSPTR_T),ZGFL5,ZPA25(1,MSPTR_SP),&
                    & ZPA37(1,1,MSPTR_T),ZGFL7,ZPA27(1,MSPTR_SP),YDSP,&
                    & GFL,JB_STRUCT)
    ENDIF
  ENDIF

!*    4.3   End of LR-INC read. Re-set temporary switches.

  IF (.NOT. LCONDWT .OR. .NOT. LCANARI .OR. L3DFGAT) THEN
    DO JGFL=1,NUMFLDS
      IF(YCOMP(JGFL)%LGP) THEN
        YCOMP(JGFL)%NREQIN=INREQIN(JGFL)
      ENDIF
    ENDDO
  ENDIF
  LREASUR=LLREASUR

ENDIF   ! NUPTRA

!     ------------------------------------------------------------------
!*    5.    Adjust Grid-Point specific humidity if LGPQ
!*          otherwise spectral Q.
!           -------------------------------------------

IF (.NOT. JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM) THEN
  IF (YQ%LGP) THEN
    IF (LELAM) THEN
      CALL SUEQLIMSAT(YDGEOMETRY,YDGFL,YDPHY,YDMODEL%YRML_GCONF,YDSP)
    ELSE
      CALL SUGPQLIM(YDGEOMETRY,YDGFL,YGFL,YDSP)
    ENDIF
  ELSEIF (LLCOR) THEN
    CALL SUSPQLIM_PART2(YDGEOMETRY,YDPHY,ILEVIG,ILEVIG1,ILEVIL1,LLEVIL1,ZSQOLD,YDSP)
  ENDIF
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

!     ------------------------------------------------------------------
!*    6.    Finished
!           --------

WRITE(NULOUT,*) ' RDFPINC: NORMS OF HIGH-RES AN'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSP)
CALL GPNORM_GFL(YDGEOMETRY,YDGFL)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RDFPINC',1,ZHOOK_HANDLE)
END SUBROUTINE RDFPINC
