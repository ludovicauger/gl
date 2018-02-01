SUBROUTINE COBS(YDGEOMETRY,YDGMV,YDSURF,YGFL,YDPHY,KSTART,KPROF,KDIMGMV,YDSL,KSTGLO,KBL,&
 & PGMV,PGMVS,PGFL,&
 & YDGOM,LDGP_DONE,LDUPD_DONE,&
 & PSP_SB,PSP_SG,PSP_RR,PSP_CL,PSP_X2,PSP_CI,&
!LLL & PSD_VF,PSD_VV,PSD_VD,PSD_WS,PSD_VX,&
 & PSD_VF,PSD_VV,PSD_VD,PSD_WS,PSD_VX,PSD_VN,&
 & PESIG)

!**** *COBS* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS
!
! Defines the mapping between model variables (e.g. GFL, GMV, surface...) and
! observation-space "GOM" variables. Provides both direct and TL.

!     Interface.
!     ---------
!        *CALL* *COBS(...)

!        Explicit arguments.
!        ------------------
!         KSTART  : first element of arrays where computations are performed  (IN)
!         KPROF   : depth of work                                             (IN)
!         KDIMGMV : Number of GMV variables                                   (IN)
!         YDSL    : SL_STRUCT definition                                      (INOUT)
!         KSTGLO  : global offset into nproma buffer                          (IN)
!         KBL     : block number                                              (IN)
!         PESIG   : contains model errors                                     (IN)
!         PGMV    : GMV variables                                             (IN)
!         PGMVS   : GMVS variables                                            (IN)
!         PGFL    : GFL variables                                             (IN)
!         PSP_SB  : Soilb prognostic surface variables                        (IN)
!         PSP_SG  : Snowg prognostic surface variables                        (IN)
!         PSP_RR  : Resvr prognostic surface variables                        (IN)
!         PSP_CL  : Cls prognostic surface variables                          (IN)
!         PSP_X2  : Xtrp2 prognostic surface variables                        (IN)
!         PSP_CI  : Canari prognostic surface variables                       (IN)
!         PSD_VF  : Varsf diagnostic surface variables                        (IN)
!         PSD_VV  : Vcliv diagnostic surface variables                        (IN)
!         PSD_VD  : Vdiag diagnostic surface variables                        (IN)
!         PSD_WS  : Waves diagnostic surface variables                        (IN)
!         PSD_VX  : Vclix diagnostic surface variables                        (IN)
!LLL        
!         PSD_VN  : Accumulated precipitation variables                       (IN) 
!LLL         
!         PB1     : fields buffer for horiz interpolation at obs points       (OUT)
!         LDGP_DONE: Indicates whether the GP_MODEL has run in this timestep   (IN)

!     Author.
!     ------
!        Mats Hamrud and Drasko Vasiljevic  *ECMWF*
!      Original   : 92-03-31

!     Modifications.
!     -------------
!     R. El Khatib : 01-08-07 Pruning options
!     C. Fischer   03-06-03 : add kprofe for LAM/Jo gridpoint scan
!     M.Hamrud     03-08-01 : GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        M.Hamrud      01-Jul-2006 Revised surface fields
!        H.Hersbach    04-Jul-2008 add ocean current plus wave Charnock
!     K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!     K. Yessad (Jan 2010): revised code (first draft)
!     H.Hersbach    04-Dec-2009 add 10-m neutral wind
!     H.Hersbach    04-Dec-2009 replace climate with forecast surf. roughness
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     J.Hague       21-Mar-2011 YDGOM Derived type added
!     J.Hague       12-Aug-2011 YDOBB1 arguement added
!     J.Hague       20-Sep-2011 Call to COBSALL moved from SCAN2MTL to SCAN2M
!     A.Geer        20-Dec-2011 Called before and after physics, to get diagnostic fields
!     A.Geer        22-Mar-2012 GOM rewrite
!     A.Inness      09-Jan-2013 Introduce CHEM fields
!     T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     A.Geer        06-Aug-2013 Called only once now, after GP_MODEL
!     Ph. Lopez     24-May-2017 Moved accumulated precipitation from model to GOM.
!    -------------------------------------------------------------------

USE YOM_YGFL           , ONLY : TYPE_GFLD, JPPHYS
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LCANARI  
USE YOMPHY             , ONLY : TPHY
USE GOM_MOD            , ONLY : TYPE_GOM, GID, GOM_MODEL_SET, GOM_PRE_ON
USE QALBAR             , ONLY : NRESECR
USE EINT_MOD           , ONLY : SL_STRUCT
USE YOMVRTL            , ONLY : LOBSTL 
USE YOMANCS            , ONLY : RMDI

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    , INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        , INTENT(INOUT) :: YDGMV
TYPE(TSURF)       , INTENT(INOUT) :: YDSURF
TYPE(TPHY)        , INTENT(INOUT) :: YDPHY
TYPE(TYPE_GFLD)   , INTENT(IN)    :: YGFL
INTEGER(KIND=JPIM), INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM), INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM), INTENT(IN)    :: KDIMGMV 
TYPE(SL_STRUCT)   , INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM), INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM), INTENT(IN)    :: KBL 
REAL(KIND=JPRB)   , INTENT(IN)    :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,KDIMGMV)
REAL(KIND=JPRB)   , INTENT(IN)    :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS) 
REAL(KIND=JPRB)   , INTENT(IN)    :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM) 
TYPE(TYPE_GOM)    , INTENT(INOUT) :: YDGOM
LOGICAL           , INTENT(IN)    :: LDUPD_DONE
LOGICAL           , INTENT(IN)    :: LDGP_DONE
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSP_SB(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSP_SBD%NLEVS,YDSURF%YSP_SBD%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSP_SG(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSP_SGD%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSP_RR(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSP_RRD%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSP_CL(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSP_CLD%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSP_X2(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSP_X2D%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSP_CI(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSP_CID%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSD_VF(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VFD%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSD_VV(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VVD%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSD_VD(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VDD%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSD_WS(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_WSD%NDIM)
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSD_VX(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VXD%NDIM)
!LLL
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PSD_VN(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VND%NDIM)
!LLL
REAL(KIND=JPRB)   , INTENT(IN), OPTIONAL :: PESIG(2*YDGEOMETRY%YRDIMV%NFLEVG+5,YDGEOMETRY%YRDIM%NPROMA) 

!    -------------------------------------------------------------------
LOGICAL :: LL5

REAL(KIND=JPRB) :: ZUPD
INTEGER(KIND=JPIM) :: ISLCORE(KPROF)
INTEGER(KIND=JPIM) :: IEND,IPCT,IST,JROF,IROF
INTEGER(KIND=JPIM) :: IMP, I3D
LOGICAL            :: LLCANARI_ERR,LLCANARI_RESECR
REAL(KIND=JPRB)    :: ZRMDI(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COBS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KBL),YDOROG=>YDGEOMETRY%YROROG(KBL))
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & YT0=>YDGMV%YT0, &
 & YI=>YGFL%YI, YAERO=>YGFL%YAERO, YL=>YGFL%YL, &
 & YGHG=>YGFL%YGHG, YA=>YGFL%YA, NCHEM=>YGFL%NCHEM, YO3=>YGFL%YO3, YG=>YGFL%YG, &
 & NAERO=>YGFL%NAERO, YPHYS=>YGFL%YPHYS, NGHG=>YGFL%NGHG, YCHEM=>YGFL%YCHEM, &
 & YQ=>YGFL%YQ, YS=>YGFL%YS, YR=>YGFL%YR, &
 & YSP_SBD=>YDSURF%YSP_SBD, YSD_VXD=>YDSURF%YSD_VXD, YSD_VDD=>YDSURF%YSD_VDD, &
 & YSP_RR=>YDSURF%YSP_RR, YSP_CL=>YDSURF%YSP_CL, YSP_CLD=>YDSURF%YSP_CLD, &
 & YSD_VFD=>YDSURF%YSD_VFD, YSP_CI=>YDSURF%YSP_CI, YSD_WSD=>YDSURF%YSD_WSD, &
 & YSD_VV=>YDSURF%YSD_VV, YDUPD=>YDSURF%YDUPD, YSD_VX=>YDSURF%YSD_VX, &
 & YSP_X2D=>YDSURF%YSP_X2D, YSD_VF=>YDSURF%YSD_VF, YSD_VD=>YDSURF%YSD_VD, &
 & YSP_SG=>YDSURF%YSP_SG, YSP_SB=>YDSURF%YSP_SB, YSP_SGD=>YDSURF%YSP_SGD, &
 & YSP_RRD=>YDSURF%YSP_RRD, YSP_CID=>YDSURF%YSP_CID, YSP_X2=>YDSURF%YSP_X2, &
!LLL & YSD_WS=>YDSURF%YSD_WS, YSD_VVD=>YDSURF%YSD_VVD, &
 & YSD_WS=>YDSURF%YSD_WS, YSD_VVD=>YDSURF%YSD_VVD, YSD_VN=>YDSURF%YSD_VN, &
!LLL
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LFGEL=>YDPHY%LFGEL, NDIM=>YGFL%NDIM, NDIMGMVS=>YDGMV%NDIMGMVS)
!    -------------------------------------------------------------------

!*       1.    SET-UP.
!              ------
LLCANARI_ERR=LCANARI.AND.PRESENT(PESIG)
LLCANARI_RESECR=LCANARI .AND. NRESECR==2
LL5=.NOT.(LCANARI.OR. .NOT.LOBSTL)  ! true when filling YGOM5 (i.e. in minimisation)

ZRMDI(:) = RMDI
IPCT  = 1
IST   = KSTART
IEND  = KPROF

DO JROF=IST,IEND
  IROF=YDSL%NSLCORE(KSTGLO+JROF-1)
  ISLCORE(JROF)=IROF
ENDDO

! Copy from model variables into the GOM pre-interpolation buffer (GOM**5)
! We rely on GOM%LINTERP being set correctly in sugoms.F90 to prevent access 
! to uninitialised, unallocated or not "present" model data here (e.g. possible 
! segmentation faults). 
DO JROF=IST,IEND
  IROF=ISLCORE(JROF)

    !*       3.1.1 GMV
    IF (GOM_PRE_ON(YDGOM,GID%U))&
         & CALL GOM_MODEL_SET(YDGOM, IROF, GID%U, PGMV(JROF,:,YT0%MU)*YDGSGEOM%GM(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%V))&
         & CALL GOM_MODEL_SET(YDGOM, IROF, GID%V, PGMV(JROF,:,YT0%MV)*YDGSGEOM%GM(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%T))   CALL GOM_MODEL_SET(YDGOM, IROF, GID%T, PGMV(JROF,:,YT0%MT))

    !* 3.1.2 GFL
    IF (GOM_PRE_ON(YDGOM,GID%Q))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%Q,  PGFL(JROF,:,YQ%MP))
    IF (GOM_PRE_ON(YDGOM,GID%O3)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%O3, PGFL(JROF,:,YO3%MP))
    IF (GOM_PRE_ON(YDGOM,GID%L))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%L,  PGFL(JROF,:,YL%MP))
    IF (GOM_PRE_ON(YDGOM,GID%I))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%I,  PGFL(JROF,:,YI%MP))
    IF (GOM_PRE_ON(YDGOM,GID%R))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%R,  PGFL(JROF,:,YR%MP))
    IF (GOM_PRE_ON(YDGOM,GID%S))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%S,  PGFL(JROF,:,YS%MP))
    IF (GOM_PRE_ON(YDGOM,GID%G))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%G,  PGFL(JROF,:,YG%MP))
    IF (GOM_PRE_ON(YDGOM,GID%A))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%A,  PGFL(JROF,:,YA%MP))

    ! Lowest model levels for where full profile would be a waste
    IF (GOM_PRE_ON(YDGOM,GID%UL))&
         & CALL GOM_MODEL_SET(YDGOM, IROF, GID%UL, PGMV(JROF,NFLEVG,YT0%MU)*YDGSGEOM%GM(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%VL))&
         & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VL, PGMV(JROF,NFLEVG,YT0%MV)*YDGSGEOM%GM(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%TL)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%TL, PGMV(JROF,NFLEVG,YT0%MT))
    IF (GOM_PRE_ON(YDGOM,GID%QL)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%QL, PGFL(JROF,NFLEVG,YQ%MP))

    IF (GOM_PRE_ON(YDGOM,GID%GHG)) THEN
      I3D=0
      DO IMP=1,NGHG
        IF(YGHG(IMP)%LACTIVE) THEN
          I3D=I3D+1
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%GHG, I3D, PGFL(JROF,:,YGHG(IMP)%MP)) 
          ENDIF
      ENDDO
    ENDIF
    IF (GOM_PRE_ON(YDGOM,GID%AERO)) THEN
      I3D=0
      DO IMP=1,NAERO 
        IF(YAERO(IMP)%LACTIVE) THEN
          I3D=I3D+1
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%AERO, I3D, PGFL(JROF,:,YAERO(IMP)%MP)) 
        ENDIF
      ENDDO
    ENDIF
    IF (GOM_PRE_ON(YDGOM,GID%CHEM_ASSIM)) THEN
      I3D=0
      DO IMP=1,NCHEM
        IF(YCHEM(IMP)%LACTIVE.AND.YCHEM(IMP)%LASSIM) THEN
          I3D=I3D+1
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%CHEM_ASSIM, I3D, PGFL(JROF,:,YCHEM(IMP)%MP)) 
        ENDIF
      ENDDO
    ENDIF

    !*       3.1.3 GMVS (SURFACE PRESSURE)
    IF (GOM_PRE_ON(YDGOM,GID%SP)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%SP, PGMVS(JROF,YT0%MSP))

    IF (GOM_PRE_ON(YDGOM,GID%OROG))   CALL GOM_MODEL_SET(YDGOM, IROF, GID%OROG,   YDOROG%OROG(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%CORI))   CALL GOM_MODEL_SET(YDGOM, IROF, GID%CORI,   YDGSGEOM%RCORI(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%GNORDL)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%GNORDL, YDGSGEOM%GNORDL(JROF))
    IF (GOM_PRE_ON(YDGOM,GID%GNORDM)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%GNORDM, YDGSGEOM%GNORDM(JROF))

    ! * Surface variables (group SB=SOILB):
    IF (GOM_PRE_ON(YDGOM,GID%SB_Q)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%SB_Q, PSP_SB(JROF,1,YSP_SB%YQ%MP))

    ! * Surface variables (group SG=SNOWG):
    IF (GOM_PRE_ON(YDGOM,GID%SG_F)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%SG_F, PSP_SG(JROF,YSP_SG%YF%MP))

    ! * Surface variables (group RR=RESVR):
    IF (GOM_PRE_ON(YDGOM,GID%RR_T))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%RR_T,  PSP_RR(JROF,YSP_RR%YT%MP))
    IF (GOM_PRE_ON(YDGOM,GID%RR_W))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%RR_W,  PSP_RR(JROF,YSP_RR%YW%MP))
    IF (GOM_PRE_ON(YDGOM,GID%RR_IC)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%RR_IC, PSP_RR(JROF,YSP_RR%YIC%MP))

    !* Canari special skin temperature to be interpolated from ocean points only
    IF (GOM_PRE_ON(YDGOM,GID%RR_T_OCEAN))  CALL GOM_MODEL_SET(YDGOM, IROF, GID%RR_T_OCEAN, PSP_RR(JROF,YSP_RR%YT%MP))

    IF(.NOT.LL5) THEN

      ! * Surface variables (group CL=CLS):
      IF (GOM_PRE_ON(YDGOM,GID%CL_TCLS)) THEN
        IF (.NOT.LLCANARI_RESECR) THEN
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_TCLS, PSP_CL(JROF,YSP_CL%YTCLS%MP))
        ELSE
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_TCLS, PSP_CI(JROF,YSP_CI%YCI(4)%MP))
        ENDIF
      ENDIF

      IF (GOM_PRE_ON(YDGOM,GID%CL_HUCLS)) THEN
        IF (.NOT.LLCANARI_RESECR) THEN
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_HUCLS, PSP_CL(JROF,YSP_CL%YHUCLS%MP))
        ELSE
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_HUCLS, PSP_CI(JROF,YSP_CI%YCI(5)%MP))
        ENDIF
      ENDIF

      IF (GOM_PRE_ON(YDGOM,GID%CL_UCLS)) THEN
        IF (.NOT.LLCANARI_RESECR) THEN
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_UCLS, &
           & PSP_CL(JROF,YSP_CL%YUCLS%MP)*YDGSGEOM%GM(JROF))
        ELSE
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_UCLS, &
           & PSP_CI(JROF,YSP_CI%YCI(6)%MP)*YDGSGEOM%GM(JROF))
        ENDIF
      ENDIF

      IF (GOM_PRE_ON(YDGOM,GID%CL_VCLS)) THEN
        IF (.NOT.LLCANARI_RESECR) THEN
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_VCLS, &
           & PSP_CL(JROF,YSP_CL%YVCLS%MP)*YDGSGEOM%GM(JROF))
        ELSE
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_VCLS, &
           & PSP_CI(JROF,YSP_CI%YCI(7)%MP)*YDGSGEOM%GM(JROF))
        ENDIF
      ENDIF

      IF (GOM_PRE_ON(YDGOM,GID%CL_NUCLS)) THEN
        CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_NUCLS, &
         & PSP_CL(JROF,YSP_CL%YNUCLS%MP)*YDGSGEOM%GM(JROF))
      ENDIF

      IF (GOM_PRE_ON(YDGOM,GID%CL_NVCLS)) THEN
        CALL GOM_MODEL_SET(YDGOM, IROF, GID%CL_NVCLS, &
         & PSP_CL(JROF,YSP_CL%YNVCLS%MP)*YDGSGEOM%GM(JROF))
      ENDIF

      ! * Surface variables (group X2=XTRP2):
      IF (GOM_PRE_ON(YDGOM,GID%X2_PRWA)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%X2_PRWA,&
                     & PSP_X2(JROF,YSP_X2%YX2(1)%MP) + PSP_X2(JROF,YSP_X2%YX2(2)%MP))
      IF (GOM_PRE_ON(YDGOM,GID%X2_PRSN)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%X2_PRSN,&
                     & PSP_X2(JROF,YSP_X2%YX2(3)%MP) + PSP_X2(JROF,YSP_X2%YX2(4)%MP))

    ENDIF

    ! * Surface variables (group VF=VARSF):
    IF (GOM_PRE_ON(YDGOM,GID%VF_Z0F))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_Z0F, PSD_VF(JROF,YSD_VF%YZ0F%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_ALBF))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_ALBF, PSD_VF(JROF,YSD_VF%YALBF%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_EMISF))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_EMISF, PSD_VF(JROF,YSD_VF%YEMISF%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_LSM))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_LSM, PSD_VF(JROF,YSD_VF%YLSM%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_VEG))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_VEG, PSD_VF(JROF,YSD_VF%YVEG%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_CVL))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_CVL, PSD_VF(JROF,YSD_VF%YCVL%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_CVH))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_CVH, PSD_VF(JROF,YSD_VF%YCVH%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_TVL))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_TVL, PSD_VF(JROF,YSD_VF%YTVL%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_TVH))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_TVH, PSD_VF(JROF,YSD_VF%YTVH%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_CI))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_CI, PSD_VF(JROF,YSD_VF%YCI%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_UCUR))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_UCUR, PSD_VF(JROF,YSD_VF%YUCUR%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VF_VCUR))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_VCUR, PSD_VF(JROF,YSD_VF%YVCUR%MP))
!LLL
    IF (GOM_PRE_ON(YDGOM,GID%VF_SDFOR))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VF_SDFOR, PSD_VF(JROF,YSD_VF%YSDFOR%MP))
!LLL

    ! * Surface variables (group VV=VCLIV):
    IF (GOM_PRE_ON(YDGOM,GID%VV_ARG))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VV_ARG, PSD_VV(JROF,YSD_VV%YARG%MP))

    IF (GOM_PRE_ON(YDGOM,GID%VV_SAB)) THEN
      IF (LFGEL) THEN
        CALL GOM_MODEL_SET(YDGOM, IROF, GID%VV_SAB, PSP_RR(JROF,YSP_RR%YRR(4)%MP))
      ELSE
        CALL GOM_MODEL_SET(YDGOM, IROF, GID%VV_SAB, PSD_VV(JROF,YSD_VV%YSAB%MP))
      ENDIF
    ENDIF
    IF (GOM_PRE_ON(YDGOM,GID%VV_HV))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VV_HV, PSD_VV(JROF,YSD_VV%YHV%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VV_Z0H))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VV_Z0H, PSD_VV(JROF,YSD_VV%YZ0H%MP))

    ! * Surface variables (group WS=WAVES-IFS):
    IF (GOM_PRE_ON(YDGOM,GID%WS_CHAR))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%WS_CHAR, PSD_WS(JROF,YSD_WS%YCHAR%MP))

    ! * Surface variables (group VD=VDIAG):
    IF (LDUPD_DONE) THEN
      ZUPD=1.0_JPRB
    ELSE
      ZUPD=0.0_JPRB
    ENDIF
    IF (GOM_PRE_ON(YDGOM,GID%VD_UPD))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VD_UPD, ZUPD)
    IF (GOM_PRE_ON(YDGOM,GID%VD_10NU))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VD_10NU, PSD_VD(JROF,YSD_VD%Y10NU%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VD_10NV))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VD_10NV, PSD_VD(JROF,YSD_VD%Y10NV%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VD_Z0F))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VD_Z0F, PSD_VD(JROF,YSD_VD%YZ0F%MP))
!LLL
    IF (GOM_PRE_ON(YDGOM,GID%VD_2T))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VD_2T, PSD_VD(JROF,YSD_VD%Y2T%MP))
!LLL

    ! * Surface variables (group VX=VCLIX):
    IF (GOM_PRE_ON(YDGOM,GID%VX_ORO))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VX_ORO, PSD_VX(JROF,YSD_VX%YORO%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VX_TSC))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VX_TSC, PSD_VX(JROF,YSD_VX%YTSC%MP))
    IF (GOM_PRE_ON(YDGOM,GID%VX_SNO))&
        & CALL GOM_MODEL_SET(YDGOM, IROF, GID%VX_SNO, PSD_VX(JROF,YSD_VX%YSNO%MP))

    IF(LLCANARI_ERR) THEN
      IF (GOM_PRE_ON(YDGOM,GID%EZ)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%EZ, PESIG(1:NFLEVG,JROF))
      IF (GOM_PRE_ON(YDGOM,GID%EH)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%EH, PESIG(NFLEVG+1:2*NFLEVG,JROF))
      IF (GOM_PRE_ON(YDGOM,GID%EST)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%EST, PESIG(2*NFLEVG+1,JROF))
      IF (GOM_PRE_ON(YDGOM,GID%ESN)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%ESN, PESIG(2*NFLEVG+2,JROF))
      IF (GOM_PRE_ON(YDGOM,GID%ET2)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%ET2, PESIG(2*NFLEVG+3,JROF))
      IF (GOM_PRE_ON(YDGOM,GID%EH2)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%EH2, PESIG(2*NFLEVG+4,JROF))
      IF (GOM_PRE_ON(YDGOM,GID%EV1)) CALL GOM_MODEL_SET(YDGOM, IROF, GID%EV1, PESIG(2*NFLEVG+5,JROF))
    ENDIF

    ! Get diagnostic fields (only possible AFTER the grid point model has run)
    IF (GOM_PRE_ON(YDGOM,GID%PHYS)) THEN
      DO IMP=1,JPPHYS 
        IF (LDGP_DONE) THEN
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%PHYS, IMP, PGFL(JROF,:,YPHYS(IMP)%MP)) 
        ELSE
          ! Signal to the observation operator that no TL/AD is valid because the model has not run
          CALL GOM_MODEL_SET(YDGOM, IROF, GID%PHYS, IMP, ZRMDI)
        ENDIF
      ENDDO
    ENDIF

!LLL
    ! Get accumulated precipitation (obtained before grid point model has run)
    IF (GOM_PRE_ON(YDGOM,GID%PREC_ACCUM)) THEN
      CALL GOM_MODEL_SET(YDGOM, IROF, GID%PREC_ACCUM, PSD_VN(JROF,YSD_VN%YACCPR5%MP))
    ENDIF
!LLL

ENDDO

!    -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COBS',1,ZHOOK_HANDLE)
END SUBROUTINE COBS
