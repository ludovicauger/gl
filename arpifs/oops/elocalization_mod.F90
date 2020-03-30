MODULE ELOCALIZATION_MOD

    USE PARKIND1        , ONLY : JPIM, JPRB
    USE YOMCT0          , ONLY : LELAM
    USE YOMHOOK         , ONLY : LHOOK, DR_HOOK
    USE YOMLUN          , ONLY : NULOUT
    USE FIELDS_MOD      , ONLY : FIELDS
    USE YOMCST          , ONLY : RA, RPI
    USE YOMMP0          , ONLY : MYSETV,MYSETW,MYSETN,NPRCIDS,MYPROC,MYSETB,NPRTRW,NPRTRV,NPROC
    USE GEOMETRY_MOD    , ONLY : GEOMETRY
    USE MPL_MODULE
    USE MPL_BROADCAST_MOD
    USE RECURSIVE_FILTER_MOD
    USE DIWRGRID_MOD    , ONLY : DIWRGRID_SEND, DIWRGRID_RECV
    USE DISGRID_MOD     , ONLY : DISGRID_SEND, DISGRID_RECV
    USE TPM_TRANS       ,ONLY  : LDIVGP, LGPNORM, LSCDERS, LUVDER, LVORGP
    USE TRGTOL_MOD      ,ONLY  : TRGTOL
    USE TRLTOG_MOD      ,ONLY  : TRLTOG
    USE LOCALIZATION_DATA_MOD

    PUBLIC :: EHORIZONTAL_LOC_SP, ELOCALIZATION_MULT_GP
    PUBLIC :: ELOCALIZATION_SQRT_MULT_GP_AD, ELOCALIZATION_SQRT_MULT_GP

CONTAINS

    !------------------------------------------------------------------------------------------
    !**** *ELOCALIZATION_MULT_GP*
    !
    !     Purpose.
    !     --------
    !     GRID POINT LOCALIZATION, VERSION HV

    !     Interface. CALL ELOCALIZATION_MULT_GP(...)
    !     ----------

    !     Author :
    !     --------
    !     Yann Michel, Dec. 2014

    !     Modifications :
    !     ---------------
    !      Y. Michel, May 2015. Consider Ps as first level of T
    !      Y. Michel, Nov 2016. New version (passes, loop order,...)
    !      Y. Michel, Mars 2017.  Treat 2D variable separate or together with 3D
    !      Y. Michel, Avril 2017. Flow-dependent localization
    !     ------------------------------------------------------------------

    SUBROUTINE ELOCALIZATION_MULT_GP(SELF, PGP3D, PGP2D)

        IMPLICIT NONE
        !* Arguments
        TYPE(DEF_LOC)      , INTENT(IN)    :: SELF
        REAL(KIND=JPRB)    , INTENT(INOUT) :: PGP3D(:,:,:,:)
        REAL(KIND=JPRB)    , INTENT(INOUT) :: PGP2D(:,:,:)
        !* Variables
        INTEGER(KIND=JPIM)                 :: JBL,JROF,JPASSES,JLEV,JLEVELS
        REAL(KIND=JPRB), ALLOCATABLE       :: ZGP1DIN(:)
        REAL(KIND=JPRB), ALLOCATABLE       :: ZGP1DOUT(:)
        REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
        !* ------------------------------------------------------------

        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_MULT_GP',0,ZHOOK_HANDLE)

        ASSOCIATE (NFLEVG=>SELF%GEOM%YRDIMV%NFLEVG,NGPBLKS=>SELF%GEOM%YRDIM%NGPBLKS, &
            & NPROMA=>SELF%GEOM%YRDIM%NPROMA )

            !* Setup number of vertical levels
            IF (SELF%L_VERT_LOC_PS) THEN
                JLEVELS=NFLEVG+1
            ELSE
                JLEVELS=NFLEVG
            ENDIF
            ALLOCATE(ZGP1DIN(JLEVELS))
            ALLOCATE(ZGP1DOUT(JLEVELS))

            !* ------------------------------------------------------------
            ! ADJOINT DEFORMATION + VERTICAL RECURSIVE FILTERS
            !* ------------------------------------------------------------
            DO JBL=1,NGPBLKS
                DO JROF=1,NPROMA
                    ZGP1DIN(1:NFLEVG)=PGP3D(JROF,1:NFLEVG,1,JBL)
                    IF (SELF%L_VERT_LOC_PS) ZGP1DIN(NFLEVG+1)=PGP2D(JROF,1,JBL)
                    CALL INTERPCUBIC1DAD(SELF%DEFV(:,JROF,JBL),ZGP1DIN,ZGP1DOUT)
                    ZGP1DIN(:)=ZGP1DOUT(:)
                    DO JPASSES=1,SELF%INPASSESV
                        CALL APPLYRECF1D(ZGP1DIN,ZGP1DOUT,SELF%ALPHAV(:,JROF,JBL), &
                            &   SELF%MATGV(:,:,JROF,JBL))
                        ZGP1DIN(:)=ZGP1DOUT(:)
                    ENDDO
                    PGP3D(JROF,1:NFLEVG,1,JBL)=ZGP1DOUT(1:NFLEVG)
                    IF (SELF%L_VERT_LOC_PS) PGP2D(JROF,1,JBL)=ZGP1DOUT(NFLEVG+1)
                ENDDO
            ENDDO
            !* ------------------------------------------------------------
            ! HORIZONTAL LOCALIZATION WITH 2D RECURSIVE FILTERS
            !* ------------------------------------------------------------
            !* new version with grid horizontal decomposition/transpositions
            CALL EHORIZONTAL_LOC_GP(SELF,PGP3D,PGP2D)
            !* former 'SLAB' version (decomposition per vertical level)
            !        CALL EHORIZONTAL_LOC_GP_SLAB(SELF,PGP3D,PGP2D)
            !* ------------------------------------------------------------
                        ! VERTICAL RECURSIVE FILTERS  + DEFORMATION
            !* ------------------------------------------------------------
            DO JBL=1,NGPBLKS
                DO JROF=1,NPROMA
                    ZGP1DIN(1:NFLEVG)=PGP3D(JROF,1:NFLEVG,1,JBL)
                    IF (SELF%L_VERT_LOC_PS) ZGP1DIN(NFLEVG+1)=PGP2D(JROF,1,JBL)
                    DO JPASSES=1,SELF%INPASSESV
                        CALL APPLYRECF1D(ZGP1DIN,ZGP1DOUT,SELF%ALPHAV(:,JROF,JBL), &
                            &   SELF%MATGV(:,:,JROF,JBL))
                        ZGP1DIN(:)=ZGP1DOUT(:)
                    ENDDO
                    CALL INTERPCUBIC1D(SELF%DEFV(:,JROF,JBL),ZGP1DIN,ZGP1DOUT)
                    PGP3D(JROF,1:NFLEVG,1,JBL)=ZGP1DOUT(1:NFLEVG)
                    IF (SELF%L_VERT_LOC_PS) PGP2D(JROF,1,JBL)=ZGP1DOUT(NFLEVG+1)
                ENDDO
            ENDDO
            !* ------------------------------------------------------------
            ! APPROXIMATE ANALYTICAL NORMALIZATION
            !* ------------------------------------------------------------
            !* horizontal
            DO JLEV=1,NFLEVG
                PGP3D(:,JLEV,1,:)=PGP3D(:,JLEV,1,:)*2.0*RPI*SELF%HLENGTHS(JLEV)**2
            ENDDO
            PGP2D=PGP2D*2.0*RPI*SELF%HLENGTHS(NFLEVG+1)**2
            !* vertical
            PGP3D=PGP3D*SQRT(2.0*RPI)*SQRT(2.0_JPRB)*SELF%VLENGTH
            IF (SELF%L_VERT_LOC_PS) PGP2D=PGP2D*SQRT(2.0*RPI)*SQRT(2.0_JPRB)*SELF%VLENGTH
            !* ------------------------------------------------------------
            DEALLOCATE(ZGP1DIN)
            DEALLOCATE(ZGP1DOUT)

        END ASSOCIATE
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_MULT_GP',1,ZHOOK_HANDLE)
      !* ------------------------------------------------------------

    END SUBROUTINE ELOCALIZATION_MULT_GP

    !------------------------------------------------------------------------------------------
    !**** *ELOCALIZATION_SQRT_MULT_GP_AD*
    !
    !     Purpose.
    !     --------
    !     GRID POINT LOCALIZATION

    !     Interface. CALL ELOCALIZATION_SQRT_MULT_GP_AD(...)
    !     ----------

    !     SQRT version of  ELOCALIZATION_MULT_GP
    !
    !     Author :
    !     --------
    !     JF Caron, Feb. 2017

    !     Modifications :
    !     ---------------
    !      T. Montmerle, october 2017 : cy43 phasing
    !     ------------------------------------------------------------------

    SUBROUTINE ELOCALIZATION_SQRT_MULT_GP_AD(SELF, PGP3D, PGP2D, KSI)

        USE KSI_VAR_MOD
        IMPLICIT NONE
        !* Arguments
        TYPE(DEF_LOC)      , INTENT(IN)    :: SELF
        REAL(KIND=JPRB)    , INTENT(IN)    :: PGP3D(:,:,:,:)
        REAL(KIND=JPRB)    , INTENT(IN)    :: PGP2D(:,:,:)
        TYPE(KSI_VAR)      , INTENT(INOUT) :: KSI
        !* Variables
        INTEGER(KIND=JPIM)                 :: JBL,JROF,JPASSES,JLEV
        REAL(KIND=JPRB), ALLOCATABLE       :: ZGP1DIN(:)
        REAL(KIND=JPRB), ALLOCATABLE       :: ZGP1DOUT(:)
        REAL(KIND=JPRB)                    :: ZHOOK_HANDLE

        REAL(KIND=JPRB)    , allocatable   :: PGP3D_TEMP(:,:,:,:)
        REAL(KIND=JPRB)    , allocatable   :: PGP2D_TEMP(:,:,:)
        !* ------------------------------------------------------------

        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SQRT_MULT_GP_AD',0,ZHOOK_HANDLE)

        ASSOCIATE (NFLEVG=>SELF%GEOM%YRDIMV%NFLEVG,NGPBLKS=>SELF%GEOM%YRDIM%NGPBLKS, &
            & NPROMA=>SELF%GEOM%YRDIM%NPROMA)

            WRITE(NULOUT,*) "====> ELOCALIZATION_SQRT_MULT_GP_AD: Apply localization"

            !* Setup number of vertical levels
            IF (SELF%L_VERT_LOC_PS) THEN
                JLEV=NFLEVG+1
            ELSE
                JLEV=NFLEVG
            ENDIF
            ALLOCATE(ZGP1DIN(JLEV))
            ALLOCATE(ZGP1DOUT(JLEV))

            ALLOCATE(PGP3D_TEMP(NPROMA,NFLEVG,1,NGPBLKS))
            ALLOCATE(PGP2D_TEMP(NPROMA,1,NGPBLKS))
            !* ------------------------------------------------------------
            ! APPROXIMATE ANALYTICAL NORMALIZATION (SQRT)
            !* ------------------------------------------------------------
            !* horizontal
            DO JLEV=1,NFLEVG
                PGP3D_TEMP(:,JLEV,1,:)=PGP3D(:,JLEV,1,:)*SQRT(2.0*RPI*SELF%HLENGTHS(JLEV)**2)
            ENDDO
            PGP2D_TEMP=PGP2D*SQRT(2.0*RPI*SELF%HLENGTHS(NFLEVG+1)**2)
            !* vertical
            PGP3D_TEMP=PGP3D_TEMP*SQRT(SQRT(2.0*RPI)*SQRT(2.0_JPRB)*SELF%VLENGTH)
            IF (SELF%L_VERT_LOC_PS) &
                & PGP2D_TEMP=PGP2D_TEMP*SQRT(SQRT(2.0*RPI)*SQRT(2.0_JPRB)*SELF%VLENGTH)

            !* ------------------------------------------------------------
            ! ADJOINT DEFORMATION + VERTICAL RECURSIVE FILTERS
            !* ------------------------------------------------------------
            DO JBL=1,NGPBLKS
                DO JROF=1,NPROMA
                    ZGP1DIN(1:NFLEVG)=PGP3D_TEMP(JROF,1:NFLEVG,1,JBL)
                    IF (SELF%L_VERT_LOC_PS) ZGP1DIN(NFLEVG+1)=PGP2D_TEMP(JROF,1,JBL)
                    CALL INTERPCUBIC1DAD(SELF%DEFV(:,JROF,JBL),ZGP1DIN,ZGP1DOUT)
                    ZGP1DIN(:)=ZGP1DOUT(:)
                    DO JPASSES=1,SELF%INPASSESV
                        CALL APPLYRECF1D(ZGP1DIN,ZGP1DOUT,SELF%ALPHAV(:,JROF,JBL), &
                              &  SELF%MATGV(:,:,JROF,JBL))
                        ZGP1DIN(:)=ZGP1DOUT(:)
                    ENDDO
                    PGP3D_TEMP(JROF,1:NFLEVG,1,JBL)=ZGP1DOUT(1:NFLEVG)
                    IF (SELF%L_VERT_LOC_PS) PGP2D_TEMP(JROF,1,JBL)=ZGP1DOUT(NFLEVG+1)
                ENDDO
            ENDDO
            !* ------------------------------------------------------------
            ! HORIZONTAL LOCALIZATION WITH 2D RECURSIVE FILTERS
            !* ------------------------------------------------------------
            CALL EHORIZONTAL_LOC_GP(SELF,PGP3D_TEMP,PGP2D_TEMP,LSQRT=.true.)

            KSI%PGP3D = KSI%PGP3D + PGP3D_TEMP
            KSI%PGP2D = KSI%PGP2D + PGP2D_TEMP

            DEALLOCATE(PGP3D_TEMP)
            DEALLOCATE(PGP2D_TEMP)
            DEALLOCATE(ZGP1DIN)
            DEALLOCATE(ZGP1DOUT)

        END ASSOCIATE
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SQRT_MULT_GP_AD',1,ZHOOK_HANDLE)
      !* ------------------------------------------------------------

    END SUBROUTINE ELOCALIZATION_SQRT_MULT_GP_AD
    !------------------------------------------------------------------------------------------
    !**** *ELOCALIZATION_SQRT_MULT_GP*
    !
    !     Purpose.
    !     --------
    !     GRID POINT LOCALIZATION

    !     Interface. CALL ELOCALIZATION_SQRT_MULT_GP(...)
    !     ----------

    !     SQRT version of  ELOCALIZATION_MULT_GP
    !
    !     Author :
    !     --------
    !     JF Caron, Feb. 2017

    !     Modifications :
    !     ---------------
    !      T. Montmerle, october 2017 : cy43 phasing
    !     ------------------------------------------------------------------

    SUBROUTINE ELOCALIZATION_SQRT_MULT_GP(SELF, KSI, PGP3D, PGP2D)

        USE KSI_VAR_MOD
        IMPLICIT NONE
        !* Arguments
        TYPE(DEF_LOC)      , INTENT(IN)    :: SELF
        TYPE(KSI_VAR)      , INTENT(IN)    :: KSI
        REAL(KIND=JPRB)    , INTENT(INOUT),ALLOCATABLE :: PGP3D(:,:,:,:)
        REAL(KIND=JPRB)    , INTENT(INOUT),ALLOCATABLE :: PGP2D(:,:,:)
        !* Variables
        INTEGER(KIND=JPIM)                 :: JBL,JROF,JPASSES,JLEV
        REAL(KIND=JPRB), ALLOCATABLE       :: ZGP1DIN(:)
        REAL(KIND=JPRB), ALLOCATABLE       :: ZGP1DOUT(:)
        REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
        !* ------------------------------------------------------------

        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SQRT_MULT_GP',0,ZHOOK_HANDLE)

        ASSOCIATE (NFLEVG=>SELF%GEOM%YRDIMV%NFLEVG,NGPBLKS=>SELF%GEOM%YRDIM%NGPBLKS, &
            & NPROMA=>SELF%GEOM%YRDIM%NPROMA )

            !* Setup number of vertical levels
            IF (SELF%L_VERT_LOC_PS) THEN
                JLEV=NFLEVG+1
            ELSE
                JLEV=NFLEVG
            ENDIF
            ALLOCATE(ZGP1DIN(JLEV))
            ALLOCATE(ZGP1DOUT(JLEV))

            ALLOCATE(PGP3D(NPROMA,NFLEVG,1,NGPBLKS))
            ALLOCATE(PGP2D(NPROMA,1,NGPBLKS))
            PGP3D = 0.0_JPRB
            PGP2D = 0.0_JPRB

            ! KSI must not be modified in SDL mode, create a copy before applying the localizations.
            PGP3D=KSI%PGP3D
            PGP2D=KSI%PGP2D

            !* ------------------------------------------------------------
            ! HORIZONTAL LOCALIZATION WITH 2D RECURSIVE FILTERS
            !* ------------------------------------------------------------
            CALL EHORIZONTAL_LOC_GP(SELF,PGP3D,PGP2D,LSQRT=.true.)
            !* ------------------------------------------------------------
            ! VERTICAL RECURSIVE FILTERS  + DEFORMATION
            !* ------------------------------------------------------------
            DO JBL=1,NGPBLKS
                DO JROF=1,NPROMA
                    ZGP1DIN(1:NFLEVG)=PGP3D(JROF,1:NFLEVG,1,JBL)
                    IF (SELF%L_VERT_LOC_PS) ZGP1DIN(NFLEVG+1)=PGP2D(JROF,1,JBL)
                    DO JPASSES=1,SELF%INPASSESV
                        CALL APPLYRECF1D(ZGP1DIN,ZGP1DOUT,SELF%ALPHAV(:,JROF,JBL), &
                            &   SELF%MATGV(:,:,JROF,JBL))
                        ZGP1DIN(:)=ZGP1DOUT(:)
                    ENDDO
                    CALL INTERPCUBIC1D(SELF%DEFV(:,JROF,JBL),ZGP1DIN,ZGP1DOUT)
                    PGP3D(JROF,1:NFLEVG,1,JBL)=ZGP1DOUT(1:NFLEVG)
                    IF (SELF%L_VERT_LOC_PS) PGP2D(JROF,1,JBL)=ZGP1DOUT(NFLEVG+1)
                ENDDO
            ENDDO
            !* ------------------------------------------------------------
            ! APPROXIMATE ANALYTICAL NORMALIZATION (SQRT)
            !* ------------------------------------------------------------
            !* horizontal
            DO JLEV=1,NFLEVG
                PGP3D(:,JLEV,1,:)=PGP3D(:,JLEV,1,:)*SQRT(2.0*RPI*SELF%HLENGTHS(JLEV)**2)
            ENDDO
            PGP2D=PGP2D*SQRT(2.0*RPI*SELF%HLENGTHS(NFLEVG+1)**2)

            !* vertical
            PGP3D=PGP3D*SQRT(SQRT(2.0*RPI)*SQRT(2.0_JPRB)*SELF%VLENGTH)
            IF (SELF%L_VERT_LOC_PS) &
                & PGP2D=PGP2D*SQRT(SQRT(2.0*RPI)*SQRT(2.0_JPRB)*SELF%VLENGTH)

            DEALLOCATE(ZGP1DIN)
            DEALLOCATE(ZGP1DOUT)

        END ASSOCIATE
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_SQRT_MULT_GP',1,ZHOOK_HANDLE)
        !* ------------------------------------------------------------
    END SUBROUTINE ELOCALIZATION_SQRT_MULT_GP

      !------------------------------------------------------------------------------------------
    !**** *ELOCALIZATION_MULT_SYMGP*
    !
    !     Purpose.
    !     --------
    !     GRID POINT LOCALIZATION, (MORE) SYMMETRIC VERSION: HVH

    !     Interface. CALL ELOCALIZATION_MULT_SYMGP(...)
    !     ----------

    !     Author :
    !     --------
    !     Yann Michel, Feb. 2017

    !     Modifications :
    !     ---------------
    !      Y. Michel, Mars 2017.  Treat 2D variable separate or together with 3D
    !      Y. Michel, Avril 2017. Flow-dependent localization
    !     ------------------------------------------------------------------

    SUBROUTINE ELOCALIZATION_MULT_SYMGP(SELF, PGP3D, PGP2D)

        IMPLICIT NONE
        !* Arguments
        TYPE(DEF_LOC)      , INTENT(IN)    :: SELF
        REAL(KIND=JPRB)    , INTENT(INOUT) :: PGP3D(:,:,:,:)
        REAL(KIND=JPRB)    , INTENT(INOUT) :: PGP2D(:,:,:)
        !* Variables
        INTEGER(KIND=JPIM)                 :: JBL,JROF,JPASSES,JLEVELS,JLEV
        REAL(KIND=JPRB), ALLOCATABLE       :: ZGP1DIN(:)
        REAL(KIND=JPRB), ALLOCATABLE       :: ZGP1DOUT(:)
        REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
        !* ------------------------------------------------------------

        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_MULT_SYMGP',0,ZHOOK_HANDLE)

        ASSOCIATE (NFLEVG=>SELF%GEOM%YRDIMV%NFLEVG,NGPBLKS=>SELF%GEOM%YRDIM%NGPBLKS, &
            & NPROMA=>SELF%GEOM%YRDIM%NPROMA )

            !* ------------------------------------------------------------
            !* Setup number of vertical levels
            IF (SELF%L_VERT_LOC_PS) THEN
                JLEVELS=NFLEVG+1
            ELSE
                JLEVELS=NFLEVG
            ENDIF
            ALLOCATE(ZGP1DIN(JLEVELS))
            ALLOCATE(ZGP1DOUT(JLEVELS))
            !* ------------------------------------------------------------
            ! HORIZONTAL LOCALIZATION WITH 2D RECURSIVE FILTERS
            !* ------------------------------------------------------------
            !* new version with grid horizontal decomposition/transpositions
            CALL EHORIZONTAL_LOC_GP(SELF,PGP3D,PGP2D)
            !* former 'SLAB' version (decomposition per vertical level)
            !        CALL EHORIZONTAL_LOC_GP_SLAB(SELF,PGP3D,PGP2D)
            !* ------------------------------------------------------------
            ! DEFORMATION + VERTICAL RECURSIVE FILTERS
            !* ------------------------------------------------------------
            DO JBL=1,NGPBLKS
                DO JROF=1,NPROMA
                    ZGP1DIN(1:NFLEVG)=PGP3D(JROF,1:NFLEVG,1,JBL)
                    IF (SELF%L_VERT_LOC_PS) ZGP1DIN(NFLEVG+1)=PGP2D(JROF,1,JBL)
                    CALL INTERPCUBIC1DAD(SELF%DEFV(:,JROF,JBL),ZGP1DIN,ZGP1DOUT)
                    ZGP1DIN(:)=ZGP1DOUT(:)
                    DO JPASSES=1,SELF%INPASSESV
                        CALL APPLYRECF1D(ZGP1DIN,ZGP1DOUT,SELF%ALPHAV(:,JROF,JBL), &
                            &  SELF%MATGV(:,:,JROF,JBL))
                        ZGP1DIN(:)=ZGP1DOUT(:)
                    ENDDO
                    CALL INTERPCUBIC1D(SELF%DEFV(:,JROF,JBL),ZGP1DIN,ZGP1DOUT)
                    PGP3D(JROF,1:NFLEVG,1,JBL)=ZGP1DOUT(1:NFLEVG)
                    IF (SELF%L_VERT_LOC_PS) PGP2D(JROF,1,JBL)=ZGP1DOUT(NFLEVG+1)
                ENDDO
            ENDDO
            !* ------------------------------------------------------------
            ! HORIZONTAL LOCALIZATION WITH 2D RECURSIVE FILTERS
            !* ------------------------------------------------------------
            !* new version with grid horizontal decomposition/transpositions
            CALL EHORIZONTAL_LOC_GP(SELF,PGP3D,PGP2D)
            !* former 'SLAB' version (decomposition per vertical level)
            !        CALL EHORIZONTAL_LOC_GP_SLAB(SELF,PGP3D,PGP2D)
            !* ------------------------------------------------------------
            ! APPROXIMATE ANALYTICAL NORMALIZATION
            !* ------------------------------------------------------------
            !* horizontal
            DO JLEV=1,NFLEVG
                PGP3D(:,JLEV,1,:)=PGP3D(:,JLEV,1,:)*4.0*RPI*SELF%HLENGTHS(JLEV)**2
            ENDDO
            PGP2D=PGP2D*4.0*RPI*SELF%HLENGTHS(NFLEVG+1)**2
            !* vertical
            PGP3D=PGP3D*SQRT(2.0*RPI)*SQRT(2.0_JPRB)*SELF%VLENGTH
            IF (SELF%L_VERT_LOC_PS) PGP2D=PGP2D*SQRT(2.0*RPI)*SQRT(2.0_JPRB)*SELF%VLENGTH
            !* ------------------------------------------------------------
            DEALLOCATE(ZGP1DIN)
            DEALLOCATE(ZGP1DOUT)

        END ASSOCIATE
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('ELOCALIZATION_MULT_SYMGP',1,ZHOOK_HANDLE)
        !* ------------------------------------------------------------
    END SUBROUTINE ELOCALIZATION_MULT_SYMGP
    !     ------------------------------------------------------------------
    !**** *TRGTOL_LOC_GP * - transposition of grid point data from column
    !                 structure to latitudinal.
    !

    !     PURPOSE:      WRAPPER TO TRGTOL WITH APPROPRIATE KEYS
    !     --------

    !**   INTERFACE.
    !     ----------

    !     AUTHOR.
    !     -------
    !     Y. Michel, Dec 2016
    !
    !     MODIFICATIONS.
    !     --------------
    !     ------------------------------------------------------------------
    SUBROUTINE TRGTOL_LOC_GP(SELF,PGLAT,PGP3D,PGP2D)

        IMPLICIT NONE
        !* Arguments
        TYPE(DEF_LOC)      , INTENT(IN)    :: SELF
        REAL(KIND=JPRB),INTENT(OUT)   :: PGLAT(:,:)
        REAL(KIND=JPRB),INTENT(IN)     :: PGP3D(:,:,:,:)
        REAL(KIND=JPRB),INTENT(IN)     :: PGP2D(:,:,:)
        !* Local variables
        INTEGER(KIND=JPIM)  :: ILEV,JKGLO,IEND,IBLK,JROF,IROF,JGL
        INTEGER(KIND=JPIM)  :: JND1,JND2,JND3,JND4
        REAL(KIND=JPRB) :: ZHOOK_HANDLE
        REAL(KIND=JPRB), ALLOCATABLE    :: ZGP(:,:)
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('TRGTOL_LOC_GP',0,ZHOOK_HANDLE)
        !* ------------------------------------------------------------

        ASSOCIATE (NFLEVG=>SELF%GEOM%YRDIMV%NFLEVG,NGPTOT=>SELF%GEOM%YRGEM%NGPTOT, &
            &  NPROMA=>SELF%GEOM%YRDIM%NPROMA,NDLSUR=>SELF%GEOM%YRDIM%NDLSUR,NDLON=>SELF%GEOM%YRDIM%NDLON)

            !* ---------------------------------------
            !* Data is already in latitudes
            ALLOCATE(ZGP(NGPTOT,NFLEVG+1))
            ZGP=0.0_JPRB
            !* Unblocking
            DO JKGLO=1,NGPTOT,NPROMA
                IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
                IBLK=(JKGLO-1)/NPROMA+1
                DO ILEV=1,NFLEVG
                    DO JROF=1,IEND
                        IROF=JROF+JKGLO-1
                        ZGP(IROF,ILEV)=PGP3D(JROF,ILEV,1,IBLK)
                    ENDDO
                ENDDO
                DO JROF=1,IEND
                    IROF=JROF+JKGLO-1
                    ZGP(IROF,NFLEVG+1)=PGP2D(JROF,1,IBLK)
                ENDDO
            ENDDO
            PGLAT=0.0_JPRB
            !* Loop on latitudes in a band
            DO JGL=1,SELF%MPI%NDLAT_FS(MYPROC)
                JND1=1+(JGL-1)*NDLSUR
                JND2=JND1+NDLON-1
                JND3=1+(JGL-1)*NDLON
                JND4=JND3+NDLON-1
                DO ILEV=1,NFLEVG+1
                    PGLAT(ILEV,JND1:JND2)=ZGP(JND3:JND4,ILEV)
                ENDDO
            ENDDO
            DEALLOCATE(ZGP)

        END ASSOCIATE
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('TRGTOL_LOC_GP',1,ZHOOK_HANDLE)
        !* ------------------------------------------------------------
    END SUBROUTINE TRGTOL_LOC_GP
    !     ------------------------------------------------------------------
    !**** *TRLTOG_LOC_GP * - transposition of grid point data from latitudinal
    !                 to column structure.

    !     PURPOSE:      WRAPPER TO TRLTOG WITH APPROPRIATE KEYS
    !     --------

    !**   INTERFACE.
    !     ----------

    !     AUTHOR.
    !     -------
    !     Y. Michel, Dec 2016
    !
    !     MODIFICATIONS.
    !     --------------
    !     ------------------------------------------------------------------
    SUBROUTINE TRLTOG_LOC_GP(SELF,PGLAT,PGP3D,PGP2D)

        IMPLICIT NONE
        !* Arguments
        TYPE(DEF_LOC)      , INTENT(IN)    :: SELF
        REAL(KIND=JPRB),INTENT(IN)     :: PGLAT(:,:)
        REAL(KIND=JPRB),INTENT(OUT)    :: PGP3D(:,:,:,:)
        REAL(KIND=JPRB),INTENT(OUT)    :: PGP2D(:,:,:)
        !* Local variables
        INTEGER(KIND=JPIM)  :: ILEV,JKGLO,IEND,IBLK,JROF,IROF,JGL
        INTEGER(KIND=JPIM)  :: JND1,JND2,JND3,JND4
        REAL(KIND=JPRB) :: ZHOOK_HANDLE
        REAL(KIND=JPRB), ALLOCATABLE    :: ZGP(:,:)
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('TRLTOG_LOC_GP',0,ZHOOK_HANDLE)
        !* ------------------------------------------------------------
        ASSOCIATE (NFLEVG=>SELF%GEOM%YRDIMV%NFLEVG,NGPTOT=>SELF%GEOM%YRGEM%NGPTOT, &
            &  NPROMA=>SELF%GEOM%YRDIM%NPROMA,NDLSUR=>SELF%GEOM%YRDIM%NDLSUR,NDLON=>SELF%GEOM%YRDIM%NDLON)

            !* Data is already in latitudes
            ALLOCATE(ZGP(NGPTOT,NFLEVG+1))
            ZGP=0.0_JPRB
            !* Loop on latitudes in a band
            DO JGL=1,SELF%MPI%NDLAT_FS(MYPROC)
                JND1=1+(JGL-1)*NDLSUR
                JND2=JND1+NDLON-1
                JND3=1+(JGL-1)*NDLON
                JND4=JND3+NDLON-1
                DO ILEV=1,NFLEVG+1
                    ZGP(JND3:JND4,ILEV)=PGLAT(ILEV,JND1:JND2)
                ENDDO
            ENDDO
            !* Blocking
            DO JKGLO=1,NGPTOT,NPROMA
                IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
                IBLK=(JKGLO-1)/NPROMA+1
                DO ILEV=1,NFLEVG
                    DO JROF=1,IEND
                        IROF=JROF+JKGLO-1
                        PGP3D(JROF,ILEV,1,IBLK)=ZGP(IROF,ILEV)
                    ENDDO
                ENDDO
                DO JROF=1,IEND
                    IROF=JROF+JKGLO-1
                    PGP2D(JROF,1,IBLK)=ZGP(IROF,NFLEVG+1)
                ENDDO
            ENDDO
            DEALLOCATE(ZGP)

        END ASSOCIATE
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('TRLTOG_LOC_GP',1,ZHOOK_HANDLE)
        !* ------------------------------------------------------------
    END SUBROUTINE TRLTOG_LOC_GP

    !     ------------------------------------------------------------------
    !**** *EHORIZONTAL_LOC_GP*     -
    !
    !     PURPOSE: APPLY HORIZONTAL LOCALIZATION IN GRIDPOINT SPACE, LAM CASE
    !     --------
    !
    !**   INTERFACE.
    !     ----------
    !
    !        *CALL* *EHORIZONTAL_LOC_GP(...)*
    !
    !        INPUT:
    !               SELF    : localization
    !               PGP3D   : 3d fields, gridpoint space
    !               PGP2D   : 2d fields, gridpoint space
    !     AUTHOR.
    !     -------
    !     Y. Michel, Nov 2016.
    !
    !     MODIFICATIONS.
    !     --------------
    !     JF Caron : add LSQRT option
    !     T. Montmerle : cy43 phasing
    !     ------------------------------------------------------------------

    SUBROUTINE EHORIZONTAL_LOC_GP(SELF, PGP3D, PGP2D, LSQRT)

        IMPLICIT NONE
        !* Arguments
        TYPE(DEF_LOC)               ,INTENT(IN), TARGET    :: SELF
        REAL(KIND=JPRB)             ,INTENT(INOUT) :: PGP3D(:,:,:,:)
        REAL(KIND=JPRB)             ,INTENT(INOUT) :: PGP2D(:,:,:)
        LOGICAL, OPTIONAL           ,INTENT(IN)    :: LSQRT
        !* Local variables
        INTEGER(KIND=JPIM)                 :: JC,JKGLO,ICEND,IBL,JLEV,JK,JGL
        INTEGER(KIND=JPIM)                 :: JND1,JND2,JPROC,JGF,JND3,JND4,JND
        INTEGER(KIND=JPIM)                 :: KPROC, JPASSES

        LOGICAL                          :: LSQRTFORM
        !* arrays to perform filtering and communications
        REAL(KIND=JPRB),    pointer  :: ALPHAH(:,:)
        REAL(KIND=JPRB),    pointer  :: MATGH(:,:,:)

        REAL(KIND=JPRB) :: ZHOOK_HANDLE
        !* arrays to perform filtering and communications
        REAL(KIND=JPRB), ALLOCATABLE :: ZGTLAT(:,:),ZGTLON(:,:)
        REAL(KIND=JPRB), ALLOCATABLE :: ZGTLAT_OUT(:,:),ZGTLON_OUT(:,:)
        REAL(KIND=JPRB), ALLOCATABLE :: ZGTLAT_BUF(:), ZGTLON_BUF(:)
        !* ------------------------------------------------------------
        IF (LHOOK) CALL DR_HOOK('EHORIZONTAL_LOC_GP',0,ZHOOK_HANDLE)
        !* ------------------------------------------------------------
        ASSOCIATE (NFLEVGP1=>SELF%NFLEVGP1,NDLSUR=>SELF%GEOM%YRDIM%NDLSUR, &
            &  NDGLG=>SELF%GEOM%YRDIM%NDGLG,NDLON=>SELF%GEOM%YRDIM%NDLON)

        IF (PRESENT(LSQRT)) THEN
           LSQRTFORM=LSQRT
        ELSE
           LSQRTFORM=.false. ! Default
        ENDIF
        IF (LSQRTFORM) THEN
           WRITE(NULOUT,*) "RECURSIVE FILTER: SQRT FORMULATION"
           ALPHAH => SELF%ALPHAH_SQRT
           MATGH  => SELF%MATGH_SQRT
        ELSE
           WRITE(NULOUT,*) "RECURSIVE FILTER: STANDARD (non-sqrt) FORMULATION"
           ALPHAH => SELF%ALPHAH
           MATGH  => SELF%MATGH
        ENDIF

        !* ------------------------------------------------------------
        !* Allocate arrays
        !* ------------------------------------------------------------
        ALLOCATE(ZGTLAT(NFLEVGP1,SELF%MPI%NLENGLAT(MYPROC)))
        ALLOCATE(ZGTLAT_OUT(NFLEVGP1,SELF%MPI%NLENGLAT(MYPROC)))
        ALLOCATE(ZGTLON(NFLEVGP1,SELF%MPI%NLENGLON(MYPROC)))
        ALLOCATE(ZGTLON_OUT(NFLEVGP1,SELF%MPI%NLENGLON(MYPROC)))
        ALLOCATE(ZGTLAT_BUF(NFLEVGP1*SELF%MPI%NLENGLAT(MYPROC)))
        ALLOCATE(ZGTLON_BUF(NFLEVGP1*SELF%MPI%NLENGLON(MYPROC)))

        ZGTLAT=0.0_JPRB
        ZGTLAT_OUT=0.0_JPRB
        ZGTLAT_BUF=0.0_JPRB
        ZGTLON=0.0_JPRB
        ZGTLON_OUT=0.0_JPRB
        ZGTLON_BUF=0.0_JPRB
        !* ------------------------------------------------------------
        !* Transposition of data FROM PGP TO LAT
        !* ------------------------------------------------------------
        CALL TRGTOL_LOC_GP(SELF,ZGTLAT,PGP3D,PGP2D)
        !* ------------------------------------------------------------
        !* Do the recursive filtering on longitudes
        !* ------------------------------------------------------------
        !* Loop on vertical levels
        DO JLEV=1,NFLEVGP1
            !* Loop on latitudes in a band
            DO JGL=1,SELF%MPI%NDLAT_FS(MYPROC)
                JND1=1+(JGL-1)*NDLSUR
                JND2=JND1+NDLON-1
                !* Flow-dependent deformation (ADJOINT)
                IF (SELF%L_FLOWDEP_HZLOC) THEN
                    CALL INTERPCUBIC1DAD(SELF%DEFY(:,JGL,JLEV),&
                        &   ZGTLAT(JLEV,JND1:JND2),ZGTLAT_OUT(JLEV,JND1:JND2))
                    ZGTLAT(JLEV,JND1:JND2)=ZGTLAT_OUT(JLEV,JND1:JND2)
                ENDIF
                JND2=JND1+NDLSUR-1
                !* Loop on RF passes
                DO JPASSES=1,SELF%INPASSESH
                    CALL APPLYRECF1D(ZGTLAT(JLEV,JND1:JND2),ZGTLAT_OUT(JLEV,JND1:JND2),&
                        & ALPHAH(:,JLEV),MATGH(:,:,JLEV))
                    ZGTLAT(JLEV,JND1:JND2)=ZGTLAT_OUT(JLEV,JND1:JND2)
                ENDDO
                JND2=JND1+NDLON-1
                !* Flow-dependent deformation
                IF (SELF%L_FLOWDEP_HZLOC) THEN
                    CALL INTERPCUBIC1D(SELF%DEFY(:,JGL,JLEV),&
                        &   ZGTLAT(JLEV,JND1:JND2),ZGTLAT_OUT(JLEV,JND1:JND2))
                    ZGTLAT(JLEV,JND1:JND2)=ZGTLAT_OUT(JLEV,JND1:JND2)
                ENDIF
            ENDDO
            !* Normalize
            IF (.NOT.SELF%L_FLOWDEP_HZLOC) THEN
               IF (LSQRTFORM) THEN
                   ZGTLAT_OUT(JLEV,:)=SQRT(SQRT(2.0*RPI)*SELF%HLENGTHS(JLEV))*ZGTLAT_OUT(JLEV,:)
                ELSE
                   ZGTLAT_OUT(JLEV,:)=     SQRT(2.0*RPI)*SELF%HLENGTHS(JLEV) *ZGTLAT_OUT(JLEV,:)
                ENDIF
            ENDIF
        ENDDO
        !* ------------------------------------------------------------
        !* Fill buffer with reorganized/transposed data
        !* ------------------------------------------------------------
        JND=1
        !* Loop on NPROC = longitude decomposition
        DO JPROC=1,NPROC
            !* Loop on latitudes in a band
            DO JGL=1,SELF%MPI%NDLAT_FS(MYPROC)
                JND1=1+(JGL-1)*NDLSUR
                JND3=JND1
                DO KPROC=1,JPROC-1
                    JND3=JND3+SELF%MPI%NDLON_FS(KPROC)
                ENDDO
                JND4=JND3+SELF%MPI%NDLON_FS(JPROC)-1
                !* Loop on longitudes within a band
                DO JGF=JND3,JND4
                    !* Loop on vertical levels
                    DO JLEV=1,NFLEVGP1
                        ZGTLAT_BUF(JND)=ZGTLAT_OUT(JLEV,JGF)
                        JND=JND+1
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        IF (JND-1/=SIZE(ZGTLAT_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
        !* ------------------------------------------------------------
        !* Global transposition FROM LAT TO LON
        !* ------------------------------------------------------------
        CALL MPL_ALLTOALLV(PSENDBUF=ZGTLAT_BUF,KSENDCOUNTS=SELF%MPI%JSENDCOUNTS,&
            & PRECVBUF=ZGTLON_BUF,KRECVCOUNTS=SELF%MPI%JRECVCOUNTS,&
            & KSENDDISPL=SELF%MPI%JSENDDISPL,KRECVDISPL=SELF%MPI%JRECVDISPL,&
            & KCOMM=MPL_ALL_MS_COMM,CDSTRING='EHORIZONTAL_LOC_GP')
        !* ------------------------------------------------------------
        !* Fill reorganized/transposed data from buffer
        !* ------------------------------------------------------------
        JND=1
        !* Loop on NPROC = latitude decomposition
        DO JPROC=1,NPROC
            !* Loop on latitudes in *this* band
            DO JGL=1,SELF%MPI%NDLAT_FS(JPROC)
                DO JND1=1,SELF%MPI%NDLON_FS(MYPROC)
                    JND2=(JND1-1)*NDGLG+JGL
                    DO KPROC=1,JPROC-1
                        JND2=JND2+SELF%MPI%NDLAT_FS(KPROC)
                    ENDDO
                    !* Loop on vertical levels
                    DO JLEV=1,NFLEVGP1
                        ZGTLON(JLEV,JND2)=ZGTLON_BUF(JND)
                        JND=JND+1
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        IF (JND-1/=SIZE(ZGTLON_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
        !* ------------------------------------------------------------
        !* Do the recursive filtering on latitudes
        !* ------------------------------------------------------------
        !* Loop on vertical levels
        DO JLEV=1,NFLEVGP1
            !* Loop on longitudes in a band
            DO JGL=1,SELF%MPI%NDLON_FS(MYPROC)
                JND1=1+(JGL-1)*NDGLG
                JND2=JND1+NDGLG-1
                !* Flow-dependent deformation (ADJOINT)
                IF (SELF%L_FLOWDEP_HZLOC) THEN
                    CALL INTERPCUBIC1DAD(SELF%DEFX(JGL,:,JLEV),&
                        &   ZGTLON(JLEV,JND1:JND2),ZGTLON_OUT(JLEV,JND1:JND2))
                    ZGTLON(JLEV,JND1:JND2)=ZGTLON_OUT(JLEV,JND1:JND2)
                ENDIF
                !* Loop on RF passes
                DO JPASSES=1,SELF%INPASSESH
                    CALL APPLYRECF1D(ZGTLON(JLEV,JND1:JND2),ZGTLON_OUT(JLEV,JND1:JND2),&
                        & ALPHAH(:,JLEV),MATGH(:,:,JLEV))
                    ZGTLON(JLEV,JND1:JND2)=ZGTLON_OUT(JLEV,JND1:JND2)
                ENDDO
                !* Flow-dependent deformation
                IF (SELF%L_FLOWDEP_HZLOC) THEN
                    CALL INTERPCUBIC1D(SELF%DEFX(JGL,:,JLEV),&
                        &   ZGTLON(JLEV,JND1:JND2),ZGTLON_OUT(JLEV,JND1:JND2))
                    ZGTLON(JLEV,JND1:JND2)=ZGTLON_OUT(JLEV,JND1:JND2)
                ENDIF
            ENDDO
            !* Normalize
            IF (.NOT.SELF%L_FLOWDEP_HZLOC) THEN
                IF (LSQRTFORM) THEN
                    ZGTLON_OUT(JLEV,:)=SQRT(SQRT(2.0*RPI)*SELF%HLENGTHS(JLEV))*ZGTLON_OUT(JLEV,:)
                ELSE
                    ZGTLON_OUT(JLEV,:)=     SQRT(2.0*RPI)*SELF%HLENGTHS(JLEV) *ZGTLON_OUT(JLEV,:)
                ENDIF
            ENDIF
        ENDDO
        !* ------------------------------------------------------------
        !* Fill buffer from reorganized data
        !* ------------------------------------------------------------
        JND=1
        !* Loop on NPROC = latitude decomposition
        DO JPROC=1,NPROC
            !* Loop on latitudes in *this* band
            DO JGL=1,SELF%MPI%NDLAT_FS(JPROC)
                DO JND1=1,SELF%MPI%NDLON_FS(MYPROC)
                    JND2=(JND1-1)*NDGLG+JGL
                    DO KPROC=1,JPROC-1
                        JND2=JND2+SELF%MPI%NDLAT_FS(KPROC)
                    ENDDO
                    !* Loop on vertical levels
                    DO JLEV=1,NFLEVGP1
                        ZGTLON_BUF(JND)=ZGTLON_OUT(JLEV,JND2)
                        JND=JND+1
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        IF (JND-1/=SIZE(ZGTLON_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
        !* ------------------------------------------------------------
        !* Global transposition FROM LON TO LAT
        !* ------------------------------------------------------------
        CALL MPL_ALLTOALLV(PSENDBUF=ZGTLON_BUF,KSENDCOUNTS=SELF%MPI%JRECVCOUNTS,&
            & PRECVBUF=ZGTLAT_BUF,KRECVCOUNTS=SELF%MPI%JSENDCOUNTS,&
            & KSENDDISPL=SELF%MPI%JRECVDISPL,KRECVDISPL=SELF%MPI%JSENDDISPL,&
            & KCOMM=MPL_ALL_MS_COMM,CDSTRING='EHORIZONTAL_LOC_GP')
        !* ------------------------------------------------------------
        !* Fill reorganized data from buffer
        !* ------------------------------------------------------------
        JND=1
        !* Loop on NPROC = longitude decomposition
        DO JPROC=1,NPROC
            !* Loop on latitudes in a band
            DO JGL=1,SELF%MPI%NDLAT_FS(MYPROC)
                JND1=1+(JGL-1)*NDLSUR
                JND3=JND1
                DO KPROC=1,JPROC-1
                    JND3=JND3+SELF%MPI%NDLON_FS(KPROC)
                ENDDO
                JND4=JND3+SELF%MPI%NDLON_FS(JPROC)-1
                !* Loop on longitudes within a band
                DO JGF=JND3,JND4
                    !* Loop on vertical levels
                    DO JLEV=1,NFLEVGP1
                        ZGTLAT_OUT(JLEV,JGF)=ZGTLAT_BUF(JND)
                        JND=JND+1
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        IF (JND-1/=SIZE(ZGTLAT_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
        !* ------------------------------------------------------------
        !* Transposition FROM LAT TO PGP
        !* ------------------------------------------------------------
        CALL TRLTOG_LOC_GP(SELF,ZGTLAT_OUT,PGP3D,PGP2D)
        !* ------------------------------------------------------------
        !* Free
        !* ------------------------------------------------------------
        DEALLOCATE(ZGTLAT_BUF)
        DEALLOCATE(ZGTLAT_OUT)
        DEALLOCATE(ZGTLAT)
        DEALLOCATE(ZGTLON_BUF)
        DEALLOCATE(ZGTLON_OUT)
        DEALLOCATE(ZGTLON)

    END ASSOCIATE
    !* ------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('EHORIZONTAL_LOC_GP',1,ZHOOK_HANDLE)
    !* ------------------------------------------------------------
END SUBROUTINE EHORIZONTAL_LOC_GP
    !     ------------------------------------------------------------------
    !**** *EHORIZONTAL_LOC_SP*     -

    !     PURPOSE.
    !     --------

    !**   INTERFACE.
    !     ----------

    !        *CALL* *EHORIZONTAL_LOC_SP(...)*

    !        INPUT:
    !               HLOCOR  : Array of horizontal correlations for each spectral coefficient
    !               PSP3D   : 3d fields
    !               KSPSTA  : First spectral coefficient treated
    !               KSPEND  : Last spectral coefficient treated
    !               KVALUE  : JN-values for each spectral coefficient

    !     METHOD.
    !     -------

    !     EXTERNALS.
    !     ----------

    !     REFERENCE.
    !     ----------

    !     AUTHOR.
    !     -------
    !

    !     MODIFICATIONS.
    !     --------------
    !     ------------------------------------------------------------------
SUBROUTINE EHORIZONTAL_LOC_SP(SELF, PSP3D, KSPSTA, KSPEND, KNVALUE, KMVALUE, PSP2D)

    USE JB_CONTROL_VECTORS_MOD

    IMPLICIT NONE

    TYPE(DEF_LOC)               ,INTENT(IN)    :: SELF
    REAL(KIND=JPRB)             ,INTENT(INOUT) :: PSP3D(:,:,:)
    INTEGER(KIND=JPIM)          ,INTENT(IN)    :: KSPSTA
    INTEGER(KIND=JPIM)          ,INTENT(IN)    :: KSPEND
    INTEGER(KIND=JPIM)          ,INTENT(IN)    :: KNVALUE(:)
    INTEGER(KIND=JPIM)          ,INTENT(IN)    :: KMVALUE(:)
    REAL(KIND=JPRB)   ,OPTIONAL, INTENT(INOUT) :: PSP2D(:,:)

    REAL(KIND=JPRB) :: ZHOOK_HANDLE
    INTEGER(KIND=JPIM) :: ILV, JLV, JNM, IKSTAR

#include "fkstar.func.h"
    !-----------------------------------------------------------------

    !*    1.    DIVISION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
    !           ---------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('EHORIZONTAL_LOC_SP',0,ZHOOK_HANDLE)
    !CALL GSTATS(1096,0)

    ASSOCIATE (NFLEVL=>SELF%GEOM%YRDIMV%NFLEVL,NMSMAX=>SELF%GEOM%YRDIM%NMSMAX,NSMAX=>SELF%GEOM%YRDIM%NSMAX, &
        & NBSETSP=>SELF%GEOM%YRMP%NBSETSP,MYLEVS=>SELF%GEOM%YRMP%MYLEVS )

        !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,JLV,ILV,IKSTAR)
        DO JNM=KSPSTA,KSPEND
            DO JLV=1,NFLEVL
                ILV=MYLEVS(JLV)
                IKSTAR=FKSTAR(KNVALUE(JNM),KMVALUE(JNM),NSMAX,NMSMAX)
                PSP3D(JLV,JNM,1) = PSP3D(JLV,JNM,1)*SELF%HLOCOR(IKSTAR,ILV)
            ENDDO
        ENDDO
        !$OMP END PARALLEL DO

        IF (PRESENT(PSP2D).AND.(NBSETSP == MYSETV)) THEN
            !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IKSTAR)
            DO JNM=KSPSTA,KSPEND
                IKSTAR=FKSTAR(KNVALUE(JNM),KMVALUE(JNM),NSMAX,NMSMAX)
                PSP2D(1,JNM) = PSP2D(1,JNM)*SELF%HLOCOR(IKSTAR,SELF%NFLEVGP1)
            ENDDO
          !$OMP END PARALLEL DO
        ENDIF

    END ASSOCIATE
    !     ------------------------------------------------------------------
    !CALL GSTATS(1096,1)
    IF (LHOOK) CALL DR_HOOK('EHORIZONTAL_LOC_SP',1,ZHOOK_HANDLE)
END SUBROUTINE EHORIZONTAL_LOC_SP
!     ------------------------------------------------------------------
!**** *EHORIZONTAL_LOC_GP_SLAB*     -
!
!     PURPOSE: APPLY HORIZONTAL LOCALIZATION IN GRIDPOINT SPACE, LAM CASE
!     --------
!**   INTERFACE.
!     ----------
!
!        *CALL* *EHORIZONTAL_LOC_GP_SLAB(...)*
!
!        INPUT:
!               SELF    : localization
!               PGP3D   : 3d fields, gridpoint space
!               PGP2D   : 2d fields, gridpoint space
!     AUTHOR.
!     -------
!     Y. Michel, Jan 2015.
!
!     MODIFICATIONS.
!     --------------
!      Y. Michel, May 2015. Consider Ps as first level of T
!     ------------------------------------------------------------------
SUBROUTINE EHORIZONTAL_LOC_GP_SLAB(SELF, PGP3D, PGP2D)

    IMPLICIT NONE

    TYPE(DEF_LOC)               ,INTENT(IN)    :: SELF
    REAL(KIND=JPRB)             ,INTENT(INOUT) :: PGP3D(:,:,:,:)
    REAL(KIND=JPRB)             ,INTENT(INOUT) :: PGP2D(:,:,:)

    INTEGER(KIND=JPIM)                 :: JC,JKGLO,ICEND,IBL,ILEV,JK,JTAG
    INTEGER(KIND=JPIM), PARAMETER      :: IOMASTER=1
    INTEGER(KIND=JPIM), ALLOCATABLE    :: JTAB(:)

    REAL(KIND=JPRB), ALLOCATABLE       :: ZGP(:,:),ZGPTOT(:,:),ZFIELD2DI(:,:),ZFIELD2DO(:,:)
    REAL(KIND=JPRB), ALLOCATABLE       :: ZGPS(:),ZGPTOTS(:)

    REAL(KIND=JPRB) :: ZLEN
    REAL(KIND=JPRB) :: ZHOOK_HANDLE
    LOGICAL         :: LLDEBUG=.FALSE.
    !     ------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('EHORIZONTAL_LOC_GP_SLAB',0,ZHOOK_HANDLE)
    !     ------------------------------------------------------------------

    ASSOCIATE (NFLEVG=>SELF%GEOM%YRDIMV%NFLEVG,NGPTOT=>SELF%GEOM%YRGEM%NGPTOT, &
        & NGPTOTG=>SELF%GEOM%YRGEM%NGPTOTG,NDLON=>SELF%GEOM%YRDIM%NDLON,NDGLG=>SELF%GEOM%YRDIM%NDGLG, &
        & NPROMA=>SELF%GEOM%YRDIM%NPROMA )

        !* Allocate
        ALLOCATE(JTAB(NFLEVG))
        ALLOCATE(ZGPS(NGPTOT))
        ALLOCATE(ZGPTOTS(NGPTOTG))
        ALLOCATE(ZGP(NGPTOT,NFLEVG))
        ALLOCATE(ZGPTOT(NGPTOTG,NFLEVG))
        ALLOCATE(ZFIELD2DI(NDLON,NDGLG))
        ALLOCATE(ZFIELD2DO(NDLON,NDGLG))
        !     ------------------------------------------------------------------
        !* Tab for procs
        IF (LLDEBUG) WRITE(NULOUT,*) '!* MPI Tab for procs'
        JTAB(:)=0
        IF (NPROC>NFLEVG) THEN
            DO JC=1,NFLEVG
                JTAB(JC)=JC
            ENDDO
        ELSEIF (NPROC==1) THEN
            JTAB(:)=1
        ELSE
            ILEV=NFLEVG/NPROC+1
            DO JC=1,NPROC
                DO JK=1,ILEV
                    IF (ILEV*(JC-1)+JK<=NFLEVG) JTAB(ILEV*(JC-1)+JK)=JC
                ENDDO
            ENDDO
        ENDIF
        IF (LLDEBUG) WRITE(NULOUT,*) 'JTAB=',(JTAB(JC),JC=1,NFLEVG)
        !     ------------------------------------------------------------------
        !* Data transform
        DO JKGLO=1,NGPTOT,NPROMA
            ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
            IBL=(JKGLO-1)/NPROMA+1
            ZGP(JKGLO:JKGLO+ICEND-1,1:NFLEVG) = PGP3D(1:ICEND,1:NFLEVG,1,IBL)
            ZGPS(JKGLO:JKGLO+ICEND-1) = PGP2D(1:ICEND,1,IBL)
        ENDDO
        !     ------------------------------------------------------------------
        IF (NPROC > 1) THEN
            !* 3d variables
            DO ILEV=1,NFLEVG
                JTAG=ILEV
                IF (MYPROC/=JTAB(ILEV)) THEN
                    CALL DIWRGRID_SEND(SELF%GEOM%YRGEM,JTAB(ILEV),1,ZGP(:,ILEV),JTAG)
                ENDIF
                IF (MYPROC==JTAB(ILEV)) THEN
                    CALL DIWRGRID_RECV(SELF%GEOM,1,ZGP(:,ILEV),JTAG,ZGPTOT(:,ILEV))
                ENDIF
            ENDDO
            !* surface pressure
            JTAG=1+NFLEVG
            IF (MYPROC/=1) THEN
                CALL DIWRGRID_SEND(SELF%GEOM%YRGEM,1,1,ZGPS(:),JTAG)
            ENDIF
            IF (MYPROC==1) THEN
                CALL DIWRGRID_RECV(SELF%GEOM,1,ZGPS(:),JTAG,ZGPTOTS(:))
            ENDIF
            CALL MPL_BARRIER()
        ELSE
            ZGPTOT = ZGP
            ZGPTOTS = ZGPS
        ENDIF
        !     ------------------------------------------------------------------
        !* 3d variables
        DO ILEV=1,NFLEVG
            IF (MYPROC==JTAB(ILEV)) THEN
                IF (LLDEBUG) WRITE(NULOUT,*) '!* Proc number ',JTAB(ILEV),' will filter at level ',ILEV
                ZFIELD2DI=RESHAPE(ZGPTOT(:,ILEV),(/NDLON,NDGLG/))
                DO JK=1,SELF%INPASSESH
                    CALL APPLYRECF2D(ZFIELD2DI,ZFIELD2DO,SELF%ALPHAH(:,ILEV),SELF%MATGH(:,:,ILEV))
                    ZFIELD2DI(:,:)=ZFIELD2DO(:,:)
                ENDDO
                ZGPTOT(:,ILEV)=RESHAPE(ZFIELD2DI,(/NGPTOTG/))
            ENDIF
        ENDDO
        !     ------------------------------------------------------------------
        !* surface pressure
        IF (MYPROC==1) THEN
            ZFIELD2DI=RESHAPE(ZGPTOTS(:),(/NDLON,NDGLG/))
            DO JK=1,SELF%INPASSESH
                CALL APPLYRECF2D(ZFIELD2DI,ZFIELD2DO,SELF%ALPHAH(:,NFLEVG+1),SELF%MATGH(:,:,NFLEVG+1))
                ZFIELD2DI(:,:)=ZFIELD2DO(:,:)
            ENDDO
             ! Normalisation
            ZGPTOTS(:)=RESHAPE(ZFIELD2DI,(/NGPTOTG/))
        ENDIF
        !     ------------------------------------------------------------------
        IF (NPROC > 1) THEN
            !* 3d variables
            DO ILEV=1,NFLEVG
                JTAG=ILEV
                IF (MYPROC==JTAB(ILEV)) THEN
                    CALL DISGRID_SEND(SELF%GEOM,1,ZGPTOT(:,ILEV),JTAG,ZGP(:,ILEV))
                ENDIF
                IF (MYPROC/=JTAB(ILEV)) THEN
                    CALL DISGRID_RECV(SELF%GEOM,JTAB(ILEV),1,ZGP(:,ILEV),JTAG)
                ENDIF
            ENDDO
            !* surface pressure
            JTAG=1+NFLEVG
            IF (MYPROC==1) THEN
                CALL DISGRID_SEND(SELF%GEOM,1,ZGPTOTS(:),JTAG,ZGPS(:))
            ENDIF
            IF (MYPROC/=1) THEN
                CALL DISGRID_RECV(SELF%GEOM,1,1,ZGPS(:),JTAG)
            ENDIF
            CALL MPL_BARRIER()
        ELSE
            ZGPTOT = ZGP
            ZGPTOTS = ZGPS
        ENDIF
        !     ------------------------------------------------------------------
        !* Data transform
        DO JKGLO=1,NGPTOT,NPROMA
            ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
            IBL=(JKGLO-1)/NPROMA+1
            PGP3D(1:ICEND,1:NFLEVG,1,IBL) = ZGP(JKGLO:JKGLO+ICEND-1,1:NFLEVG)
            PGP2D(1:ICEND,1,IBL) = ZGPS(JKGLO:JKGLO+ICEND-1)
        ENDDO
        !------------------------------
        !* Free
        DEALLOCATE(ZGPS)
        DEALLOCATE(ZGPTOTS)
        DEALLOCATE(ZGP)
        DEALLOCATE(ZGPTOT)
        DEALLOCATE(ZFIELD2DI)
        DEALLOCATE(ZFIELD2DO)
        DEALLOCATE(JTAB)

    END ASSOCIATE
    !     ------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('EHORIZONTAL_LOC_GP_SLAB',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE EHORIZONTAL_LOC_GP_SLAB

    !     ------------------------------------------------------------------
END MODULE ELOCALIZATION_MOD
