SUBROUTINE COBSAD(YDGEOMETRY,YDGMV,YDSURF,YGFL,KSTART,KPROF,YDSL,KSTGLO,KBL,&
!LLL & PGMV,PGMVS,PGFL,PSD_VD,&
 & PGMV,PGMVS,PGFL,PSD_VD,PSD_VN,&
 & YDGOM)

!**** *COBSAD* - Extracts adjoints from observation space (GOM) and sums them into
!                into the model fields.

!     Interface.
!     ----------
!        *CALL* *COBSAD(...)

!        Explicit arguments :
!        --------------------
!         KSTART  : first element of arrays where computations are performed  (IN)
!         KPROF   : depth of work                                             (IN)
!         YDSL    : SL_STRUCT definition                                      (INOUT)
!         KSTGLO  : global offset into nproma buffer                          (IN)
!         KBL     : block number                                              (IN)
!         PGMV    : GMV variables                                             (INOUT)
!         PGMVS   : GMVS variables                                            (INOUT)
!         PGFL    : GFL variables                                             (INOUT)
!         PSD_VD  : Vdiag diagonstic surface variables                        (INOUT)          
!LLL        
!         PSD_VN  : Accumulated precipitation variables                       (INOUT) 
!LLL         

!     Author.
!     -------
!        Mats Hamrud and Drasko Vasiljevic  *ECMWF*
!      Original   : 92-03-31

!     Modifications.
!     --------------
!     C. Fischer   03-06-03 : add kprofe for LAM/Jo gridpoint scan
!     M.Hamrud    03-08-01 : GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!     K. Yessad (Jan 2010): revised code (first draft)
!     H. Hersbach(Dec 2009): Introduce perturbations in surface fields (neutral wind).
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!     J.Hague     21-Mar-2011 YDGOM Derived type added
!     J.Hague     12-Aug-2011 YOBB1 part of YDGOM
!     W. Bell     17-Nov-2011 initialise cloud vars at start (nstep == nstop)
!     A.Geer      20-Dec-2011 Called before and after physics, to get diagnostic fields
!     J.Hague     02-May-2012 Updated for new_gom
!     A.Inness    09-Jan-2013 Introduce CHEM fields
!     T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     A.Geer      06-Aug-2013 Called only once now, after the physics
!     Ph. Lopez   24-May-2017 Moved accumulated precipitation from model to GOM.
!    -------------------------------------------------------------------

USE YOM_YGFL           , ONLY : TYPE_GFLD, JPPHYS
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE GOM_MOD            , ONLY : TYPE_GOM, GID, GOM_MODEL_GET, GOM_PRE_ON
USE EINT_MOD           , ONLY : SL_STRUCT

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    , INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        , INTENT(INOUT) :: YDGMV
TYPE(TSURF)       , INTENT(INOUT) :: YDSURF
TYPE(TYPE_GFLD)   , INTENT(INOUT) :: YGFL
INTEGER(KIND=JPIM), INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM), INTENT(IN)    :: KPROF 
TYPE(SL_STRUCT)   , INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM), INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM), INTENT(IN)    :: KBL
REAL(KIND=JPRB)   , INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV) 
REAL(KIND=JPRB)   , INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS) 
REAL(KIND=JPRB)   , INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   , INTENT(INOUT) :: PSD_VD(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VDD%NDIM)
!LLL
REAL(KIND=JPRB)   , INTENT(INOUT) :: PSD_VN(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VND%NDIM)
!LLL
TYPE(TYPE_GOM)    , INTENT(INOUT) :: YDGOM

!    -------------------------------------------------------------------
INTEGER(KIND=JPIM) :: ISLCORE(KPROF)
INTEGER(KIND=JPIM) :: IEND, IST, JROF,IROF, I3D
INTEGER(KIND=JPIM) :: IMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COBSAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KBL))
ASSOCIATE(NAERO=>YGFL%NAERO, NCHEM=>YGFL%NCHEM, NDIM=>YGFL%NDIM, &
 & NGHG=>YGFL%NGHG, YA=>YGFL%YA, YAERO=>YGFL%YAERO, YCHEM=>YGFL%YCHEM, &
 & YGHG=>YGFL%YGHG, YI=>YGFL%YI, YL=>YGFL%YL, YO3=>YGFL%YO3, YPHYS=>YGFL%YPHYS, &
 & YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
!LLL & YSD_VD=>YDSURF%YSD_VD, YSD_VDD=>YDSURF%YSD_VDD)
 & YSD_VD=>YDSURF%YSD_VD, YSD_VDD=>YDSURF%YSD_VDD, YSD_VN=>YDSURF%YSD_VN)
!    -------------------------------------------------------------------

!*       1.    SET-UP.
!              ------

IST   = KSTART
IEND  = KPROF

DO JROF=IST,IEND
  IROF=YDSL%NSLCORE(KSTGLO+JROF-1)
  ISLCORE(JROF)=IROF
ENDDO

!    -------------------------------------------------------------------
!*   GOM Interface to global model arrays (GOM**5).
!    -------------------------------------------------------------------

DO JROF=IST,IEND

  IROF=ISLCORE(JROF)

!*       3.1.1 GMV

    IF (GOM_PRE_ON(YDGOM,GID%U))&
      & CALL GOM_MODEL_GET(YDGOM, IROF, GID%U, PGMV(JROF,:,YT0%MU),YDGSGEOM%GM(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%V))&
      & CALL GOM_MODEL_GET(YDGOM, IROF, GID%V, PGMV(JROF,:,YT0%MV),YDGSGEOM%GM(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%T))   CALL GOM_MODEL_GET(YDGOM, IROF, GID%T,  PGMV(JROF,:,YT0%MT),1.0_JPRB)

!*       3.1.2 GFL

    IF (GOM_PRE_ON(YDGOM,GID%Q))  CALL GOM_MODEL_GET(YDGOM, IROF, GID%Q,  PGFL(JROF,:,YQ%MP),1.0_JPRB)
    IF (GOM_PRE_ON(YDGOM,GID%O3)) CALL GOM_MODEL_GET(YDGOM, IROF, GID%O3, PGFL(JROF,:,YO3%MP),1.0_JPRB)
    IF (GOM_PRE_ON(YDGOM,GID%L))  CALL GOM_MODEL_GET(YDGOM, IROF, GID%L,  PGFL(JROF,:,YL%MP),1.0_JPRB)
    IF (GOM_PRE_ON(YDGOM,GID%I))  CALL GOM_MODEL_GET(YDGOM, IROF, GID%I,  PGFL(JROF,:,YI%MP),1.0_JPRB)
    IF (GOM_PRE_ON(YDGOM,GID%A))  CALL GOM_MODEL_GET(YDGOM, IROF, GID%A,  PGFL(JROF,:,YA%MP),1.0_JPRB)

    IF (GOM_PRE_ON(YDGOM,GID%GHG)) THEN
      I3D=0
      DO IMP=1,NGHG
        IF(YGHG(IMP)%LACTIVE) THEN
          I3D=I3D+1
          CALL GOM_MODEL_GET(YDGOM, IROF, GID%GHG, I3D, PGFL(JROF,:,YGHG(IMP)%MP),1.0_JPRB)
        ENDIF
      ENDDO
    ENDIF
    IF (GOM_PRE_ON(YDGOM,GID%AERO)) THEN
      I3D=0
      DO IMP=1,NAERO
        IF(YAERO(IMP)%LACTIVE) THEN
          I3D=I3D+1
          CALL GOM_MODEL_GET(YDGOM, IROF, GID%AERO, I3D, PGFL(JROF,:,YAERO(IMP)%MP),1.0_JPRB)
        ENDIF
      ENDDO
    ENDIF
    IF (GOM_PRE_ON(YDGOM,GID%CHEM_ASSIM)) THEN
      I3D=0
      DO IMP=1,NCHEM
        IF(YCHEM(IMP)%LACTIVE .AND. YCHEM(IMP)%LASSIM) THEN
          I3D=I3D+1
          CALL GOM_MODEL_GET(YDGOM, IROF, GID%CHEM_ASSIM, I3D, PGFL(JROF,:,YCHEM(IMP)%MP),1.0_JPRB)
        ENDIF
      ENDDO
    ENDIF

!*       3.1.3 GMVS (SURFACE PRESSURE)

    IF (GOM_PRE_ON(YDGOM,GID%UL))&
      & CALL GOM_MODEL_GET(YDGOM, IROF, GID%UL, PGMV(JROF,NFLEVG,YT0%MU),YDGSGEOM%GM(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%VL))&
       & CALL GOM_MODEL_GET(YDGOM, IROF, GID%VL, PGMV(JROF,NFLEVG,YT0%MV),YDGSGEOM%GM(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%TL)) CALL GOM_MODEL_GET(YDGOM, IROF, GID%TL, PGMV(JROF,NFLEVG,YT0%MT),1.0_JPRB)
    IF (GOM_PRE_ON(YDGOM,GID%QL)) CALL GOM_MODEL_GET(YDGOM, IROF, GID%QL, PGFL(JROF,NFLEVG,YQ%MP),1.0_JPRB)
    IF (GOM_PRE_ON(YDGOM,GID%SP)) CALL GOM_MODEL_GET(YDGOM, IROF, GID%SP, PGMVS(JROF,YT0%MSP),1.0_JPRB)

!*       3.1.4 PHYSICAL AND CONSTANT FIELDS
! AD not yet coded.

!*       3.1.5 DIFFERENT GROUPS OF SURFACE VARIABLES

! * Surface variables (group VD=VDIAG):

    IF (GOM_PRE_ON(YDGOM,GID%VD_10NU))&
        & CALL GOM_MODEL_GET(YDGOM, IROF, GID%VD_10NU, PSD_VD(JROF,YSD_VD%Y10NU%MP),1.0_JPRB)
    IF (GOM_PRE_ON(YDGOM,GID%VD_10NV))&
        & CALL GOM_MODEL_GET(YDGOM, IROF, GID%VD_10NV, PSD_VD(JROF,YSD_VD%Y10NV%MP),1.0_JPRB)


! AD not yet coded for other groups.

!*       3.1.6 MODEL ERRORS FIELDS
! AD not yet coded.

    ! Get diagnostic fields (only possible AFTER the grid point model has run)
    IF (GOM_PRE_ON(YDGOM,GID%PHYS)) THEN
      DO IMP=1,JPPHYS
        CALL GOM_MODEL_GET(YDGOM, IROF, GID%PHYS, IMP, PGFL(JROF,:,YPHYS(IMP)%MP),1.0_JPRB)
      ENDDO
    ENDIF

!LLL
    ! Get accumulated precipitation (only possible AFTER the grid point model has run)
    IF (GOM_PRE_ON(YDGOM,GID%PREC_ACCUM)) THEN
      PSD_VN(JROF,YSD_VN%YACCPR5%MP)=0.0_JPRB
      CALL GOM_MODEL_GET(YDGOM, IROF, GID%PREC_ACCUM, PSD_VN(JROF,YSD_VN%YACCPR5%MP),1.0_JPRB)
    ENDIF
!LLL

ENDDO

!    -------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COBSAD',1,ZHOOK_HANDLE)
END SUBROUTINE COBSAD
