MODULE LOCALIZATION_MOD

  USE PARKIND1             , ONLY : JPIM, JPRB
  USE YOMCT0               , ONLY : LELAM
  USE YOMHOOK              , ONLY : LHOOK, DR_HOOK
  USE YOMLUN               , ONLY : NULOUT
  USE YOMCST               , ONLY : RA, RPI
  USE YOMMP0               , ONLY : MYSETV, MYSETW, NPRCIDS, NPRTRW, NPRTRV,MYPROC
  USE YOMTAG               , ONLY : MTAGFCE
  USE YOMVERT              , ONLY : VP00
  USE LOCALIZATION_DATA_MOD, ONLY : DEF_LOC
  USE ELOCALIZATION_MOD

  USE FIELD_DEFINITIONS    , ONLY : FIELD_ACCESS
  USE FIELDS_BASE_MOD

  USE MYSENDSET_MOD
  USE MPL_MODULE
  USE MPL_BROADCAST_MOD

  PUBLIC :: LOCALIZATION_SETUP, LOCALIZATION_SQRT_MULT_SP_AD, LOCALIZATION_SQRT_MULT_SP, &
    & LOCALIZATION_MULT, LOCALIZATION_NORM_SETUP, GASPARI_COHN

CONTAINS

  SUBROUTINE LOCALIZATION_SETUP(SELF)

    !**** *LOCALIZATION_SETUP* - Prepare spectral coefficients for localization

    !     Purpose. Prepare spectral coefficients for localization
    !     --------

    !     Interface. CALL LOCALIZATION_SETUP(...)
    !     ----------

    !     Author :
    !     --------

    !     Modifications :
    !     ---------------
    !     T. Montmerle, nov 2016. Apply normalization
    !
    !     ------------------------------------------------------------------

    IMPLICIT NONE

    TYPE(DEF_LOC)                  ,INTENT(INOUT) :: SELF

    !     ------------------------------------------------------------------

    LOGICAL :: L_EXIST
    INTEGER(KIND=JPIM) :: J1,J2,JN,IOF,JGL,ILEV,ISPOLEGC,ITAG
    INTEGER(KIND=JPIM) :: JROC,ISENDSETA,IMSGLEN,IRECV,ISEND
    REAL(KIND=JPRB) :: Z,ZZ,ZSUM,ZSYM,ZASY,ZPOLE,ZSUMI
    REAL(KIND=JPRB) :: ZLOGP(SELF%GEOM%YRDIMV%NFLEVG+1)
    REAL(KIND=JPRB), ALLOCATABLE :: ZCORGP(:),ZPNM0(:,:)
    REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "trans_inq.h"
#include "set2pe.intfb.h"

    !     ------------------------------------------------------------------
    CALL GSTATS(1928,0)
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SETUP',0,ZHOOK_HANDLE)

    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV,YDGEM=>SELF%GEOM%YRGEM, &
      & YDMP=>SELF%GEOM%YRMP,YDCSGLEG=>SELF%GEOM%YRCSGLEG,YDSTA=>SELF%GEOM%YRSTA)
      ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NSMAX=>YDDIM%NSMAX,NDGNH=>YDDIM%NDGNH, &
        & NDGLG=>YDDIM%NDGLG,NPROCM=>YDMP%NPROCM,NRESOL=>YDDIM%NRESOL)


        ! ------------------------------------------------------------------
        ! Compute the vertical correlation matrices
        SELF%NFLEVGP1=NFLEVG+1
        ALLOCATE (SELF%NORM(1:SELF%NFLEVGP1))
        SELF%NORM(:) = 1.0_JPRB
        ALLOCATE (SELF%NORM_SQRT(1:SELF%NFLEVGP1))
        SELF%NORM_SQRT(:) = 1.0_JPRB
        ALLOCATE (SELF%EVALS(SELF%NFLEVGP1))
        ALLOCATE (SELF%EVECS(SELF%NFLEVGP1,SELF%NFLEVGP1))
        ALLOCATE (SELF%VLOCOR(SELF%NFLEVGP1,SELF%NFLEVGP1))

        ! CHOOSE BETWEEN LOGP AND EXPLICIT LOCALIZATION
        INQUIRE(FILE=SELF%CLFILE_V,EXIST=L_EXIST)
        !---------------------------------------------------------
        IF (L_EXIST) THEN
          ! READ ASCII FILE CONTAINING LOCALIZATION
          WRITE(NULOUT,*) 'WILL USE OBJECTIVE LOCALIZATION'
          WRITE(NULOUT,*) 'READ ASCII FILE CONTAINING LOCALIZATION:: ',TRIM(SELF%CLFILE_V)
          OPEN(UNIT=60,FILE=TRIM(SELF%CLFILE_V),FORM='FORMATTED')
          DO J1=1,SELF%NFLEVGP1
            READ(60,*) (SELF%VLOCOR(J1,J2),J2=1,SELF%NFLEVGP1)
          ENDDO
          CLOSE(60)
        ELSE
          ! LOGP APPROACH
          WRITE(NULOUT,*) 'WILL USE LOGP LEVELS'
          DO J1=1,NFLEVG
            ZLOGP(J1) = LOG(YDSTA%STPRE(J1))
          ENDDO
          ZLOGP(SELF%NFLEVGP1)=LOG(VP00)
          WRITE(NULOUT,*) "LOCALIZATION_SETUP ZLOGP=",ZLOGP
          DO J2=1,SELF%NFLEVGP1
            DO J1=1,SELF%NFLEVGP1
              Z = REAL(ABS(ZLOGP(J2)-ZLOGP(J1)), JPRB)
              !CALL GAUSSIAN(Z, SELF%VLENGTH, ZCORP(J1,J2))
              CALL GASPARI_COHN(Z, SELF%VLENGTH, SELF%VLOCOR(J1,J2))
            ENDDO
          ENDDO
        ENDIF
        ! Load Eigenvalues and eigenvectors correl matrices into arrays
        CALL EIGENMD_4LOC(SELF%VLOCOR,SELF%EVECS,SELF%EVALS,SELF%NFLEVGP1)

        ! REGULARIZE MATRIX TO MAKE IT POSITIVE (AT LEAST)
        IF ( SELF%L_VERT_LOC_IS_POSITIVE ) THEN
          SELF%EVALS = SQRT(MAX(0.0_JPRB,SELF%EVALS))
        ENDIF

        !  ------------------------------------------------------------------
        ! Compute the horizontal structure function
        ITAG=999
        IF (MYSETW==NPROCM(0)) THEN
          CALL TRANS_INQ(KRESOL=NRESOL,KSPOLEGL=ISPOLEGC)
          ALLOCATE (ZPNM0(1:NDGNH,1:ISPOLEGC))
          ZPNM0(:,:)=0.0_JPRB
          CALL TRANS_INQ(KRESOL=NRESOL,PRPNM=ZPNM0(1:NDGNH,1:ISPOLEGC))
          DO JROC=1,NPRTRW-1
            ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
            CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
            CALL MPL_SEND(ISPOLEGC,KDEST=NPRCIDS(ISEND),KTAG=ITAG,CDSTRING='LOC:')
            CALL MPL_SEND(ZPNM0,KDEST=NPRCIDS(ISEND),KTAG=ITAG+1,CDSTRING='LOC:')
          ENDDO
        ELSE
          CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
          CALL MPL_RECV(ISPOLEGC,KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
            & KOUNT=IMSGLEN,CDSTRING='LOC:')
          ALLOCATE (ZPNM0(1:NDGNH,1:ISPOLEGC))
          CALL MPL_RECV(ZPNM0,KSOURCE=NPRCIDS(IRECV),KTAG=ITAG+1, &
            & KOUNT=IMSGLEN,CDSTRING='LOC:')
        ENDIF

        ALLOCATE(ZCORGP(NDGLG))
        ALLOCATE(SELF%HLOCOR(0:NSMAX,SELF%NFLEVGP1))
        SELF%HLOCOR=0.0_JPRB

        DO ILEV=1,SELF%NFLEVGP1
          DO JGL=1,NDGLG
            !Z = REAL(MIN(JGL-1_JPIM,1_JPIM+NDGLG-JGL),JPRB)
            Z = REAL(JGL-1_JPIM,JPRB)
            Z = Z*RPI*RA/REAL(NDGLG,JPRB)
            !CALL GAUSSIAN(Z, SELF%HLENGTHS(ILEV), ZCORGP(JGL))
            CALL GASPARI_COHN(Z, SELF%HLENGTHS(ILEV), ZCORGP(JGL))
          ENDDO

          IOF=NSMAX+2
          DO JGL=1,NDGLG/2
            ZSYM=ZCORGP(JGL)+ZCORGP(NDGLG+1-JGL)
            ZASY=ZCORGP(JGL)-ZCORGP(NDGLG+1-JGL)
            DO JN=0,NSMAX,2
              SELF%HLOCOR(JN,ILEV)=SELF%HLOCOR(JN,ILEV)+YDCSGLEG%RW(JGL)*ZPNM0(JGL,IOF-JN)*ZSYM
            ENDDO
            DO JN=1,NSMAX,2
              SELF%HLOCOR(JN,ILEV)=SELF%HLOCOR(JN,ILEV)+YDCSGLEG%RW(JGL)*ZPNM0(JGL,IOF-JN)*ZASY
            ENDDO
          ENDDO

          ! Make sure it's one at the pole
          DO JN=0,NSMAX
            SELF%HLOCOR(JN,ILEV)=ABS(SELF%HLOCOR(JN,ILEV))
          ENDDO
          ZPOLE = 0.0_JPRB
          DO JN=0,NSMAX
            ZPOLE = ZPOLE + SELF%HLOCOR(JN,ILEV)*SQRT((2.0_JPRB*JN+1.0_JPRB)/2.0_JPRB)
          ENDDO
          DO JN=0,NSMAX
            SELF%HLOCOR(JN,ILEV) = SELF%HLOCOR(JN,ILEV)/ZPOLE
          ENDDO

          ! Convert back to correlations and take sqrt
          DO JN=0,NSMAX
            SELF%HLOCOR(JN,ILEV) = SQRT( 0.5_JPRB*SELF%HLOCOR(JN,ILEV) * &
              & ((2.0_JPRB/(2.0_JPRB*JN+1.0_JPRB))**0.5_JPRB) )
          ENDDO

        ENDDO

        DEALLOCATE(ZCORGP,ZPNM0)

      END ASSOCIATE
    END ASSOCIATE

    CALL GSTATS(1928,1)
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SETUP',1,ZHOOK_HANDLE)

  END SUBROUTINE LOCALIZATION_SETUP

   !--------------------------------------------------------------------------------------
      !
      !**** *LOCALIZATION_NORM_SETUP*
      !
      !
      !     Purpose.      Compute normalization factors
      !     --------      for each vertical level and store it in SELF%NORM

      !     Interface. CALL LOCALIZATION_NORM_SETUP
      !     ----------

      !     Author :   T. Montmerle, nov 2016
      !     --------

      !     Modifications :
      !     ---------------
      !     Y. Michel, dec 2016 : corrections (use RPI,HUGE(),MPL_BARRIER,NULOUT...)
      !     JF Caron, fev 2017 : add LSQRT option
      !
      !     ------------------------------------------------------------------

  SUBROUTINE LOCALIZATION_NORM_SETUP(SELF, LSQRT)

    USE KSI_VAR_MOD, ONLY : KSI_VAR, KSI_SETUP, KSI_DELETE

    IMPLICIT NONE
    !* Arguments
    TYPE(DEF_LOC)                  ,INTENT(INOUT) :: SELF
    LOGICAL, OPTIONAL              ,INTENT(IN)    :: LSQRT
    !* Variables
    INTEGER(KIND=JPIM) :: II,ILEV,ITAG
    INTEGER(KIND=JPIM) :: IKGLO,ICEND,IBL,IMID,IKMID
    INTEGER(KIND=JPIM) :: IPROC
    INTEGER(KIND=JPIM) :: INBVALS(NPROC)
    REAL(KIND=JPRB)    , ALLOCATABLE :: ZGP3D(:,:,:,:)
    REAL(KIND=JPRB)    , ALLOCATABLE :: ZGP2D(:,:,:)
    REAL(KIND=JPRB)    , ALLOCATABLE :: ZZGP3D(:,:,:,:)
    REAL(KIND=JPRB)    , ALLOCATABLE :: ZZGP2D(:,:,:)
    REAL(KIND=JPRB) :: ZDEG,ZDIST,ZDISTMIN
    REAL(KIND=JPRB) :: ZVAL(1), ZVALS(NPROC)

    REAL(KIND=JPRB) :: ZHOOK_HANDLE
    TYPE(KSI_VAR)   :: ZKSI
    LOGICAL         :: LSQRTFORM

    !* ------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_NORM_SETUP',0,ZHOOK_HANDLE)
    !* ------------------------------------------------------------
    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV,YDGEM=>SELF%GEOM%YRGEM, &
        & YDGSGEOM=>SELF%GEOM%YRGSGEOM,YDEGEO=>SELF%GEOM%YREGEO)
        ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NGPTOT=>YDGEM%NGPTOT,NPROMA=>YDDIM%NPROMA, &
            & ELONC=>YDEGEO%ELONC,ELATC=>YDEGEO%ELATC,NGPBLKS=>YDDIM%NGPBLKS)

            ALLOCATE(ZGP3D(NPROMA,NFLEVG,1,NGPBLKS))
            ALLOCATE(ZGP2D(NPROMA,1,NGPBLKS))

            IF (PRESENT(LSQRT)) THEN
                LSQRTFORM=LSQRT
            ELSE
                LSQRTFORM=.false. ! Default
            ENDIF

            IF (LSQRTFORM) THEN
                WRITE(NULOUT,*) 'CALLING LOCALIZATION_NORM_SETUP with SQRT Formulation'
                ALLOCATE(ZZGP3D(NPROMA,NFLEVG,1,NGPBLKS))
                ALLOCATE(ZZGP2D(NPROMA,1,NGPBLKS))
            ELSE
                WRITE(NULOUT,*) 'CALLING LOCALIZATION_NORM_SETUP with STANDARD (non-sqrt) Formulation'
            ENDIF

            IMID = 1
            IKMID = 1
            IPROC = 1

            !* ------------------------------------------------------------
            !* Find the proc that handles the point in the middle of the domain for LAM
            IF (LELAM) THEN
                ZDEG = 180.0_JPRB/RPI
                ZDISTMIN=HUGE(1.0_JPRB) ! Dist min en degres
                ! Find distmin / proc
                DO IKGLO=1,NGPTOT,NPROMA
                    ICEND=MIN(NPROMA,NGPTOT-IKGLO+1)
                    IBL=(IKGLO-1)/NPROMA+1
                    DO II=1,ICEND
                        ZDIST=SQRT((YDGSGEOM(IBL)%GELAT(II)*ZDEG-ELATC*ZDEG)**2 + &
                            &      (YDGSGEOM(IBL)%GELAM(II)*ZDEG-ELONC*ZDEG)**2)
                        IF (ZDIST<ZDISTMIN) THEN
                            ZDISTMIN = ZDIST
                            IKMID=IBL
                            IMID=II
                        ENDIF
                    ENDDO
                ENDDO
                ! Find distmin
                IF (NPROC > 1) THEN
                    ZVAL(1)=ZDISTMIN
                    INBVALS(:)=1
                    CALL MPL_ALLGATHERV(ZVAL,ZVALS,KRECVCOUNTS=INBVALS,CDSTRING='LOCALIZATION_NORM_SETUP')
                    ZDISTMIN=HUGE(1.0_JPRB)
                    DO II=1,NPROC
                        IF (ZVALS(II)< ZDISTMIN) THEN
                            ZDISTMIN=ZVALS(II)
                            IPROC=II
                        ENDIF
                    ENDDO
                ENDIF
                WRITE(NULOUT,*) 'LOCALIZATION_NORM_SETUP, #PROC of middle point:',IPROC
            ENDIF
            !* ------------------------------------------------------------
            !* Apply LOCALIZATION_MULT to Dirac
            !* 3D variables
            DO ILEV=1,NFLEVG
                ZGP3D = 0.0_JPRB
                ZGP2D = 0.0_JPRB
                IF (MYPROC==IPROC) ZGP3D(IMID,ILEV,1,IKMID) = 1.0_JPRB
                CALL MPL_BARRIER(CDSTRING='LOCALIZATION_NORM_SETUP')

                IF (LSQRTFORM) THEN
                    CALL KSI_SETUP(ZKSI,SELF%GEOM,'gridPoint')
                    IF (SELF%TYPE==1) THEN
                       CALL LOCALIZATION_SQRT_MULT_SP_AD(SELF,ZGP3D,ZGP2D,ZKSI)
                       CALL LOCALIZATION_SQRT_MULT_SP(SELF,ZKSI,ZGP3D,ZGP2D)
                    ELSEIF (SELF%TYPE==2 .AND. LELAM) THEN
                       CALL ELOCALIZATION_SQRT_MULT_GP_AD(SELF,ZGP3D,ZGP2D,ZKSI)
                       CALL ELOCALIZATION_SQRT_MULT_GP(SELF,ZKSI,ZGP3D,ZGP2D)
                    ELSE
                       CALL ABOR1('LOCALIZATION_NORM_SETUP: UNKNOWN LOC MODEL')
                    ENDIF
                    IF (MYPROC==IPROC) SELF%NORM_SQRT(ILEV) = ZZGP3D(IMID,ILEV,1,IKMID)
                    CALL KSI_DELETE(ZKSI)
                ELSE
                    IF (SELF%TYPE==1) THEN
                       CALL LOCALIZATION_MULT_SP(SELF,ZGP3D,ZGP2D)
                    ELSEIF (SELF%TYPE==2 .AND. LELAM) THEN
                       CALL ELOCALIZATION_MULT_GP(SELF,ZGP3D,ZGP2D)
                    ELSE
                       CALL ABOR1('LOCALIZATION_NORM_SETUP: UNKNOWN LOC MODEL')
                    ENDIF
                    IF (MYPROC==IPROC) SELF%NORM(ILEV) = ZGP3D(IMID,ILEV,1,IKMID)
                ENDIF
            ENDDO

            !* For Ps
            ZGP2D = 0.0_JPRB
            ZGP3D = 0.0_JPRB
            IF (MYPROC==IPROC) ZGP2D(IMID,1,IKMID) = 1.0_JPRB
            CALL MPL_BARRIER(CDSTRING='LOCALIZATION_NORM_SETUP')

            IF (LSQRTFORM) THEN
                CALL KSI_SETUP(ZKSI,SELF%GEOM,'gridPoint')
                IF (SELF%TYPE==1) THEN
                   CALL LOCALIZATION_SQRT_MULT_SP_AD(SELF,ZGP3D,ZGP2D,ZKSI)
                   CALL LOCALIZATION_SQRT_MULT_SP(SELF,ZKSI,ZGP3D,ZGP2D)
                ELSEIF (SELF%TYPE==2 .AND. LELAM) THEN
                   CALL ELOCALIZATION_SQRT_MULT_GP_AD(SELF,ZGP3D,ZGP2D,ZKSI)
                   CALL ELOCALIZATION_SQRT_MULT_GP(SELF,ZKSI,ZGP3D,ZGP2D)
                ELSE
                   CALL ABOR1('LOCALIZATION_NORM_SETUP: UNKNOWN LOC MODEL')
                ENDIF
                IF (MYPROC==IPROC) SELF%NORM_SQRT(SELF%NFLEVGP1) = ZZGP2D(IMID,1,IKMID)
                CALL KSI_DELETE(ZKSI)
            ELSE
                IF (SELF%TYPE==1) THEN
                   CALL LOCALIZATION_MULT_SP(SELF,ZGP3D,ZGP2D)
                ELSEIF (SELF%TYPE==2 .AND. LELAM) THEN
                   CALL ELOCALIZATION_MULT_GP(SELF,ZGP3D,ZGP2D)
                ELSE
                   CALL ABOR1('LOCALIZATION_NORM_SETUP: UNKNOWN LOC MODEL')
                ENDIF
                IF (MYPROC==IPROC) SELF%NORM(SELF%NFLEVGP1) = ZGP2D(IMID,1,IKMID)
            ENDIF

            !* ------------------------------------------------------------
            !* Broadcast
            ITAG=MTAGFCE
            IF (NPROC > 1) THEN
                IF (LSQRTFORM) THEN
                    CALL MPL_BROADCAST(SELF%NORM_SQRT(:),KROOT=IPROC,KTAG=ITAG,CDSTRING='LOCALIZATION_NORM_SETUP:')
                ELSE
                    CALL MPL_BROADCAST(SELF%NORM(:),KROOT=IPROC,KTAG=ITAG,CDSTRING='LOCALIZATION_NORM_SETUP:')
                ENDIF
            ENDIF
            DO ILEV=1,SELF%NFLEVGP1
                IF (LSQRTFORM) THEN
                    WRITE(NULOUT,FMT='(A,I4,A,F12.4)') 'LEV:',ILEV,' NORMALIZATION SQRT:',SELF%NORM_SQRT(ILEV)
                    IF (SELF%NORM_SQRT(ILEV).GT.0.0_JPRB) THEN
                        SELF%NORM_SQRT(ILEV) = SQRT(SELF%NORM_SQRT(ILEV))
                    ELSE
                        CALL ABOR1('LOCALIZATION_NORM_SETUP: INVALID NORMALIZATION SQRT FACTOR !')
                    ENDIF
                ELSE
                    WRITE(NULOUT,FMT='(A,I4,A,F12.4)') 'LEV:',ILEV,' NORMALIZATION:',SELF%NORM(ILEV)
                    IF (SELF%NORM(ILEV).LE.0.0_JPRB) THEN
                        CALL ABOR1('LOCALIZATION_NORM_SETUP: INVALID NORMALIZATION FACTOR !')
                    ENDIF
                ENDIF
            ENDDO

            IF (LSQRTFORM) DEALLOCATE(ZZGP3D,ZZGP2D)
            DEALLOCATE(ZGP3D,ZGP2D)

        END ASSOCIATE
    END ASSOCIATE
    !* ------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_NORM_SETUP',1,ZHOOK_HANDLE)
    !* ------------------------------------------------------------
  END SUBROUTINE LOCALIZATION_NORM_SETUP

 !--------------------------------------------------------------------------------------
      !
      !**** *LOCALIZATION_MULT* - Interface to apply C in one go

      !     Purpose.
      !     --------

      !     Interface. CALL LOCALIZATION_MULT(...)
      !     ----------

      !     Author :
      !     --------

      !     Modifications :
      !     ---------------
      !     J.-F. Caron, Fev 2017: correction to the normalization [now N^(1/2)*C*N^(T/2)]
      !     T. Montmerle, nov 2016 : apply normalization
      !     Y. Michel, nov 2016 : check for LELAM in appropriate localizations
      !     ------------------------------------------------------------------

  SUBROUTINE LOCALIZATION_MULT(SELF,DX)

    IMPLICIT NONE

    TYPE(DEF_LOC)      , INTENT(INOUT) :: SELF
    TYPE(FIELDS_BASE)  , INTENT(INOUT) :: DX

    REAL(KIND=JPRB)    ,ALLOCATABLE :: PGP3D(:,:,:,:), PGP2D(:,:,:)
    REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
    INTEGER(KIND=JPIM)      :: ILEV,IROF,IK

    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_MULT',0,ZHOOK_HANDLE)
    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV)
      ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NGPBLKS=>YDDIM%NGPBLKS,NPROMA=>YDDIM%NPROMA, &
        & NSMAX=>YDDIM%NSMAX)

        !Put DX in a 3D field for localization
        CALL GET_FIELDS(DX, PGP3D, PGP2D)

        !* Normalization^(T/2)
        IF (LELAM) THEN
           !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(IROF,ILEV,IK)
           DO IK=1,NGPBLKS
              DO ILEV=1,NFLEVG
                 DO IROF=1,NPROMA
                    PGP3D(IROF,ILEV,1,IK) = PGP3D(IROF,ILEV,1,IK)/SQRT(SELF%NORM(ILEV))
                 ENDDO
              ENDDO
              DO IROF=1,NPROMA
                 PGP2D(IROF,1,IK) = PGP2D(IROF,1,IK)/SQRT(SELF%NORM(SELF%NFLEVGP1))
              ENDDO
           ENDDO
           !$OMP END PARALLEL DO
        ENDIF

        IF (SELF%TYPE==1) THEN
           ! Spectral localization, vertical by explicit matrix
           CALL LOCALIZATION_MULT_SP(SELF, PGP3D, PGP2D)
        ELSEIF (SELF%TYPE==2 .AND. LELAM) THEN
           ! Gridpoint localization, vertical by deformed recursive filters
           CALL ELOCALIZATION_MULT_GP(SELF, PGP3D, PGP2D)
        ELSE
           CALL ABOR1('UNKNOWN LOCALIZATION MODEL')
        ENDIF

        !* Normalization^(1/2)
        IF (LELAM) THEN
           !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(IROF,ILEV,IK)
           DO IK=1,NGPBLKS
              DO ILEV=1,NFLEVG
                 DO IROF=1,NPROMA
                    PGP3D(IROF,ILEV,1,IK) = PGP3D(IROF,ILEV,1,IK)/SQRT(SELF%NORM(ILEV))
                 ENDDO
              ENDDO
              DO IROF=1,NPROMA
                 PGP2D(IROF,1,IK) = PGP2D(IROF,1,IK)/SQRT(SELF%NORM(SELF%NFLEVGP1))
              ENDDO
           ENDDO
           !$OMP END PARALLEL DO
        ENDIF

        ! Put localized 3D field in DX
        CALL SET_FIELDS(DX, PGP3D, PGP2D)

        DEALLOCATE(PGP3D, PGP2D)

      END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_MULT',1,ZHOOK_HANDLE)

  END SUBROUTINE LOCALIZATION_MULT

!--------------------------------------------------------------------------------------
      !
      !**** *LOCALIZATION_SQRT_MULT_AD* -

      !     Purpose.
      !     --------
      !     Interface to apply sqrt(C)T in one go
      !
      !     ------------------------------------------------------------------

  SUBROUTINE LOCALIZATION_SQRT_MULT_AD(SELF,DX,KSI)

    USE KSI_VAR_MOD, ONLY : KSI_VAR

    IMPLICIT NONE

    TYPE(DEF_LOC)      , INTENT(INOUT) :: SELF
    TYPE(FIELDS_BASE)  , INTENT(INOUT) :: DX
    TYPE(KSI_VAR)      , INTENT(INOUT) :: KSI


    REAL(KIND=JPRB)    ,ALLOCATABLE :: PGP3D(:,:,:,:), PGP2D(:,:,:)
    REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
    INTEGER(KIND=JPIM)              :: ILEV,IROF,IK

    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SQRT_MULT_AD',0,ZHOOK_HANDLE)
    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV)
      ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NGPBLKS=>YDDIM%NGPBLKS,NPROMA=>YDDIM%NPROMA, &
        & NSMAX=>YDDIM%NSMAX)

        !Put DX in a 3D field for localization
        CALL GET_FIELDS(DX, PGP3D, PGP2D)

        !* Normalization^(T/2)
        IF (LELAM) THEN
           !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(IROF,ILEV,IK)
           DO IK=1,NGPBLKS
              DO ILEV=1,NFLEVG
                 DO IROF=1,NPROMA
                    PGP3D(IROF,ILEV,1,IK) = PGP3D(IROF,ILEV,1,IK)/SQRT(SELF%NORM(ILEV))
                 ENDDO
              ENDDO
              DO IROF=1,NPROMA
                 PGP2D(IROF,1,IK) = PGP2D(IROF,1,IK)/SQRT(SELF%NORM(SELF%NFLEVGP1))
              ENDDO
           ENDDO
           !$OMP END PARALLEL DO
        ENDIF

        IF (SELF%TYPE==1) THEN
           ! Spectral localization, vertical by explicit matrix
            CALL LOCALIZATION_SQRT_MULT_SP_AD(SELF, PGP3D, PGP2D, KSI)
        ELSEIF (SELF%TYPE==2 .AND. LELAM) THEN
           ! Gridpoint localization, vertical by deformed recursive filters
            CALL ELOCALIZATION_SQRT_MULT_GP_AD(SELF, PGP3D, PGP2D, KSI)
        ELSE
           CALL ABOR1('UNKNOWN LOCALIZATION MODEL')
        ENDIF

        DEALLOCATE(PGP3D, PGP2D)

      END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SQRT_MULT_AD',1,ZHOOK_HANDLE)

  END SUBROUTINE LOCALIZATION_SQRT_MULT_AD

!--------------------------------------------------------------------------------------
      !
      !**** *LOCALIZATION_SQRT_MULT* -

      !     Purpose.
      !     --------
      !     Interface to apply sqrt(C) in one go
      !
      !     ------------------------------------------------------------------

  SUBROUTINE LOCALIZATION_SQRT_MULT(SELF,DX,KSI)

    USE KSI_VAR_MOD, ONLY : KSI_VAR

    IMPLICIT NONE

    TYPE(DEF_LOC)      , INTENT(INOUT) :: SELF
    TYPE(FIELDS_BASE)  , INTENT(INOUT) :: DX
    TYPE(KSI_VAR)      , INTENT(IN)    :: KSI

    REAL(KIND=JPRB)    ,ALLOCATABLE :: PGP3D(:,:,:,:), PGP2D(:,:,:)
    REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
    INTEGER(KIND=JPIM)              :: ILEV,IROF,IK

    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SQRT_MULT',0,ZHOOK_HANDLE)
    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV)
      ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NGPBLKS=>YDDIM%NGPBLKS,NPROMA=>YDDIM%NPROMA, &
        & NSMAX=>YDDIM%NSMAX)

        IF (SELF%TYPE==1) THEN
           ! Spectral localization, vertical by explicit matrix
           CALL LOCALIZATION_SQRT_MULT_SP(SELF, KSI, PGP3D, PGP2D)
        ELSEIF (SELF%TYPE==2 .AND. LELAM) THEN
           ! Gridpoint localization, vertical by deformed recursive filters
           CALL ELOCALIZATION_SQRT_MULT_GP(SELF, KSI, PGP3D, PGP2D)
        ELSE
           CALL ABOR1('UNKNOWN LOCALIZATION MODEL')
        ENDIF

        !* Normalization^(1/2)
        IF (LELAM) THEN
           !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(IROF,ILEV,IK)
           DO IK=1,NGPBLKS
              DO ILEV=1,NFLEVG
                 DO IROF=1,NPROMA
                    PGP3D(IROF,ILEV,1,IK) = PGP3D(IROF,ILEV,1,IK)/SQRT(SELF%NORM(ILEV))
                 ENDDO
              ENDDO
              DO IROF=1,NPROMA
                 PGP2D(IROF,1,IK) = PGP2D(IROF,1,IK)/SQRT(SELF%NORM(SELF%NFLEVGP1))
              ENDDO
           ENDDO
           !$OMP END PARALLEL DO
        ENDIF

        ! Put localized 3D field in DX
        CALL SET_FIELDS(DX, PGP3D, PGP2D)

        DEALLOCATE(PGP3D, PGP2D)

      END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SQRT_MULT',1,ZHOOK_HANDLE)

  END SUBROUTINE LOCALIZATION_SQRT_MULT

  !-----------------------------------------------------------
   !**** *LOCALIZATION_MULT_SP* - Apply C in spectral space

    !     Purpose.
    !     --------

    !     Interface. CALL LOCALIZATION_SQRT_MULT_SP(...)
    !     ----------

  SUBROUTINE LOCALIZATION_MULT_SP(SELF, PGP3D, PGP2D)

    IMPLICIT NONE

    TYPE(DEF_LOC)      , INTENT(INOUT) :: SELF
    REAL(KIND=JPRB)    , INTENT(INOUT) :: PGP3D(:,:,:,:)
    REAL(KIND=JPRB)    , INTENT(INOUT) :: PGP2D(:,:,:)

    REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
    REAL(KIND=JPRB)                    :: ZSP3D(SELF%GEOM%YRDIMV%NFLEVG,SELF%GEOM%YRMP%NSPEC2V,1),ZSP2D(SELF%GEOM%YRMP%NSPEC2V,1)
    LOGICAL                            :: LLSELECT3D(1),LLSELECT2D(1), LLSQRT
    REAL(KIND=JPRB)                    :: ZSPP(SELF%GEOM%YRDIM%NSPEC2,1),ZSP(1,SELF%GEOM%YRDIM%NSPEC2)
    INTEGER(KIND=JPIM)                 :: IVSETSC(1)
    REAL(KIND=JPRB)                    :: PSP3D(SELF%GEOM%YRDIMV%NFLEVL,SELF%GEOM%YRDIM%NSPEC2,1)


#include "einv_transad.h"
#include "einv_trans.h"
#include "inv_transad.h"
#include "inv_trans.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

    !IF(NPROC > 1) THEN
    !  CALL MPL_BARRIER(CDSTRING='LOCALIZATION_MULT_SP')
    !ENDIF
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_MULT_SP',0,ZHOOK_HANDLE)
    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV,YDMP=>SELF%GEOM%YRMP, &
      & YDLAP=>SELF%GEOM%YRLAP,YDLEP=>SELF%GEOM%YRELAP)
      ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NGPBLKS=>YDDIM%NGPBLKS,NPROMA=>YDDIM%NPROMA, &
        & NSPEC2=>YDDIM%NSPEC2,NSPEC2V=>YDMP%NSPEC2V,NBSETLEV=>YDMP%NBSETLEV, &
        & NPSP=>YDMP%NPSP,NBSETSP=>YDMP%NBSETSP,NRESOL=>YDDIM%NRESOL)

        ! Generate the spectral fields from gridpoint
        PSP3D=0._JPRB
        ZSP=0._JPRB
        IVSETSC(1) = NBSETSP

        IF ( SIZE(PGP3D,4)/=NGPBLKS) THEN
          CALL ABOR1('LOCALIZATION_MULT_SP: PGP3D not compatible with localization geometry')
        ENDIF

        !--------------------------------------------------------------------
        WRITE(NULOUT,*) "====> LOCALIZATION_MULT: Apply localization"

        IF (LELAM) THEN
          CALL EINV_TRANSAD(KRESOL=NRESOL, &
            & PSPSC3A=PSP3D, PSPSC2=ZSP, KPROMA=NPROMA, KVSETSC3A=NBSETLEV, &
            & KVSETSC2=IVSETSC, PGP3A=PGP3D, PGP2=PGP2D)
        ELSE
          CALL INV_TRANSAD(KRESOL=NRESOL, &
            & PSPSC3A=PSP3D, PSPSC2=ZSP, KPROMA=NPROMA, KVSETSC3A=NBSETLEV, &
            & KVSETSC2=IVSETSC, PGP3A=PGP3D, PGP2=PGP2D)
        ENDIF

        CALL SET_IMZERO(SELF, PSP3D, PSP2D=ZSP)

        ! Multiply by horizontal correlations
        IF (LELAM) THEN
          CALL EHORIZONTAL_LOC_SP(SELF, PSP3D, 1, NSPEC2, YDLAP%NVALUE, YDLEP%MVALUE, PSP2D=ZSP)
        ELSE
          CALL HORIZONTAL_LOC_SP(SELF, PSP3D, 1, NSPEC2, YDLAP%NVALUE, PSP2D=ZSP)
        ENDIF

        LLSQRT = .TRUE.
        IF ( SELF%L_VERT_LOC_IS_POSITIVE ) THEN
          LLSQRT = .FALSE.
        ENDIF

        IF (NPRTRV > 1) THEN
          ! Transpose spectral data to vertical columns
          LLSELECT3D(:)=.TRUE.
          LLSELECT2D(:)=.TRUE.
          IF (NPSP == 1) ZSPP(:,1)=ZSP(1,:)
          CALL TRMTOS(SELF%GEOM,PSPSEL3D=PSP3D,PSPSEL2D=ZSPP, &
            & PSPSEL3DG=ZSP3D,PSPSEL2DG=ZSP2D, &
            & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)

          ! Multiply by vertical correlations
          CALL VERTICAL_LOC_SP(SELF, ZSP3D, ZSP2D, 1, NSPEC2V, LSQRT=LLSQRT)
          !CALL VERTICAL_NOLOC_SP(SELF, ZSP3D, ZSP2D, 1, NSPEC2V)

          ! Transpose spectral data bac  USE GEOMETRY_MOD    , ONLY : GEOMETRYk to level structure
          CALL TRSTOM(SELF%GEOM,PSPSEL3DG=ZSP3D,PSPSEL2DG=ZSP2D, &
            & PSPSEL3D=PSP3D,PSPSEL2D=ZSPP, &
            & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)
          IF (NPSP == 1) ZSP(1,:)=ZSPP(:,1)

        ELSE
          ZSPP(:,1)=ZSP(1,:)
          CALL VERTICAL_LOC_SP(SELF, PSP3D, ZSPP, 1, NSPEC2, LSQRT=LLSQRT)
          !CALL VERTICAL_NOLOC_SP(SELF, PSP3D, ZSP, 1, NSPEC2)
          ZSP(1,:)=ZSPP(:,1)
        ENDIF

        ! Multiply by horizontal correlations
        IF (LELAM) THEN
          CALL EHORIZONTAL_LOC_SP(SELF, PSP3D, 1, NSPEC2, YDLAP%NVALUE, YDLEP%MVALUE, PSP2D=ZSP)
        ELSE
          CALL HORIZONTAL_LOC_SP(SELF, PSP3D, 1, NSPEC2, YDLAP%NVALUE, PSP2D=ZSP)
        ENDIF

        ! convert spectral back to gridpoint
        PGP3D = 0.0_JPRB
        PGP2D = 0.0_JPRB

        CALL SET_IMZERO(SELF, PSP3D, PSP2D=ZSP)
        IF (LELAM) THEN
          CALL EINV_TRANS(KRESOL=NRESOL, &
            & PSPSC3A=PSP3D, PSPSC2=ZSP, KPROMA=NPROMA, KVSETSC3A=NBSETLEV,&
            & KVSETSC2=IVSETSC, PGP3A=PGP3D, PGP2=PGP2D)
        ELSE
          CALL INV_TRANS(KRESOL=NRESOL, &
            & PSPSC3A=PSP3D, PSPSC2=ZSP, KPROMA=NPROMA, KVSETSC3A=NBSETLEV,&
            & KVSETSC2=IVSETSC, PGP3A=PGP3D, PGP2=PGP2D)
        ENDIF

      END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_MULT_SP',1,ZHOOK_HANDLE)
  END SUBROUTINE LOCALIZATION_MULT_SP

!--------------------------------------------------------------------------------------

      !**** *LOCALIZATION_SQRT_MULT_SP_AD* - Apply sqrt(C_t) in spectral space

      !     Purpose.
      !     --------

      !     Interface. CALL LOCALIZATION_SQRT_MULT_SP_AD(...)
      !     ----------
      !
      !     ------------------------------------------------------------------
  SUBROUTINE LOCALIZATION_SQRT_MULT_SP_AD(SELF, PGP3D, PGP2D, KSI)

    USE KSI_VAR_MOD, ONLY : KSI_VAR
    IMPLICIT NONE

    TYPE(DEF_LOC)                 , INTENT(IN)    :: SELF
    REAL(KIND=JPRB)               , INTENT(INOUT) :: PGP3D(:,:,:,:)
    REAL(KIND=JPRB)               , INTENT(INOUT) :: PGP2D(:,:,:)
    TYPE(KSI_VAR)                 , INTENT(INOUT) :: KSI

    REAL(KIND=JPRB)      :: ZHOOK_HANDLE
    REAL(KIND=JPRB)      :: ZSP3D(SELF%GEOM%YRDIMV%NFLEVG,SELF%GEOM%YRMP%NSPEC2V,1),ZSP2D(SELF%GEOM%YRMP%NSPEC2V,1)
    REAL(KIND=JPRB)      :: ZSPP(SELF%GEOM%YRDIM%NSPEC2,1)
    REAL(KIND=JPRB)      :: PSP3D(SELF%GEOM%YRDIMV%NFLEVL,SELF%GEOM%YRDIM%NSPEC2,1),PSP2D(1,SELF%GEOM%YRDIM%NSPEC2)
    INTEGER(KIND=JPIM)   :: IVSETSC(1)
    LOGICAL              :: LLSELECT3D(1),LLSELECT2D(1)

#include "einv_transad.h"
#include "inv_transad.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SQRT_MULT_SP_AD',0,ZHOOK_HANDLE)

    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDMP=>SELF%GEOM%YRMP, &
      & YDLAP=>SELF%GEOM%YRLAP,YDLEP=>SELF%GEOM%YRELAP)
      ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS,NPROMA=>YDDIM%NPROMA, &
        & NSPEC2=>YDDIM%NSPEC2,NSPEC2V=>YDMP%NSPEC2V,NBSETLEV=>YDMP%NBSETLEV, &
        & NPSP=>YDMP%NPSP,NBSETSP=>YDMP%NBSETSP,NRESOL=>YDDIM%NRESOL)

        ! Generate the spectral fields from gridpoint
        PSP3D=0._JPRB
        PSP2D=0._JPRB
        IVSETSC(1) = NBSETSP

        IF ( SIZE(PGP3D,4)/=NGPBLKS) THEN
          CALL ABOR1('LOCALIZATION_SQRT_MULT_AD: PGP3D not compatible with localization geometry')
        ENDIF

        !--------------------------------------------------------------------
        WRITE(NULOUT,*) "====> LOCALIZATION_SQRT_MULT_SP_AD: Apply localization"

        IF (LELAM) THEN
          CALL EINV_TRANSAD(KRESOL=NRESOL, &
            & PSPSC3A=PSP3D, PSPSC2=PSP2D, KPROMA=NPROMA, KVSETSC3A=NBSETLEV, &
            & KVSETSC2=IVSETSC, PGP3A=PGP3D, PGP2=PGP2D)
        ELSE
          CALL INV_TRANSAD(KRESOL=NRESOL, &
            & PSPSC3A=PSP3D, PSPSC2=PSP2D, KPROMA=NPROMA, KVSETSC3A=NBSETLEV, &
            & KVSETSC2=IVSETSC, PGP3A=PGP3D, PGP2=PGP2D)
        ENDIF

        CALL SET_IMZERO(SELF, PSP3D, PSP2D=PSP2D)

        ! Multiply by horizontal correlations
        IF (LELAM) THEN
          CALL EHORIZONTAL_LOC_SP(SELF, PSP3D, 1, NSPEC2, YDLAP%NVALUE, YDLEP%MVALUE, PSP2D=PSP2D)
        ELSE
          CALL HORIZONTAL_LOC_SP(SELF, PSP3D, 1, NSPEC2, YDLAP%NVALUE, PSP2D=PSP2D)
        ENDIF

        IF (NPRTRV > 1) THEN
          ! Transpose spectral data to vertical columns
          LLSELECT3D(:)=.TRUE.
          LLSELECT2D(:)=.TRUE.
          IF (NPSP == 1) ZSPP(:,1)=PSP2D(1,:)
          CALL TRMTOS(SELF%GEOM,PSPSEL3D=PSP3D,PSPSEL2D=ZSPP, &
            & PSPSEL3DG=ZSP3D,PSPSEL2DG=ZSP2D, &
            & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)

          ! Multiply by vertical correlations
          CALL VERTICAL_LOC_SP(SELF, ZSP3D, ZSP2D, 1, NSPEC2V, LSQRT=.TRUE.)

          ! Transpose spectral data back to level structure
          CALL TRSTOM(SELF%GEOM,PSPSEL3DG=ZSP3D,PSPSEL2DG=ZSP2D, &
            & PSPSEL3D=PSP3D,PSPSEL2D=ZSPP, &
            & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)
          IF (NPSP == 1) PSP2D(1,:)=ZSPP(:,1)

        ELSE
          ZSPP(:,1)=PSP2D(1,:)
          CALL VERTICAL_LOC_SP(SELF, PSP3D, ZSPP, 1, SELF%GEOM%YRDIM%NSPEC2, LSQRT=.TRUE.)
          PSP2D(1,:)=ZSPP(:,1)
        ENDIF

        KSI%PSP3D = KSI%PSP3D + PSP3D
        KSI%PSP2D = KSI%PSP2D + PSP2D

      END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SQRT_MULT_SP_AD',1,ZHOOK_HANDLE)

  END SUBROUTINE LOCALIZATION_SQRT_MULT_SP_AD

  !--------------------------------------------------------------------------------------

     !**** *LOCALIZATION_SQRT_MULT_SP* - Apply sqrt(C) in spectral space

    !     Purpose.
    !     --------

    !     Interface. CALL LOCALIZATION_SQRT_MULT_SP(...)
    !     ----------
    !
    !     ------------------------------------------------------------------

  SUBROUTINE LOCALIZATION_SQRT_MULT_SP(SELF, KSI, PGP3D, PGP2D)

    USE KSI_VAR_MOD, ONLY : KSI_VAR
    IMPLICIT NONE

    TYPE(DEF_LOC)      , INTENT(IN)                 :: SELF
    TYPE(KSI_VAR)      , INTENT(IN)                 :: KSI
    REAL(KIND=JPRB)    , INTENT(INOUT), ALLOCATABLE :: PGP3D(:,:,:,:)
    REAL(KIND=JPRB)    , INTENT(INOUT), ALLOCATABLE :: PGP2D(:,:,:)

    REAL(KIND=JPRB)       :: ZHOOK_HANDLE
    REAL(KIND=JPRB)       :: ZSP3D(SELF%GEOM%YRDIMV%NFLEVG,SELF%GEOM%YRMP%NSPEC2V,1),ZSP2D(SELF%GEOM%YRMP%NSPEC2V,1)
    LOGICAL               :: LLSELECT3D(1),LLSELECT2D(1)
    REAL(KIND=JPRB)       :: ZSPP(SELF%GEOM%YRDIM%NSPEC2,1)
    INTEGER(KIND=JPIM)    :: IVSETSC(1)
    REAL(KIND=JPRB)       :: PSP3D(SELF%GEOM%YRDIMV%NFLEVL,SELF%GEOM%YRDIM%NSPEC2,1),PSP2D(1,SELF%GEOM%YRDIM%NSPEC2)

#include "inv_trans.h"
#include "einv_trans.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SQRT_MULT_SP',0,ZHOOK_HANDLE)

    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV,YDMP=>SELF%GEOM%YRMP, &
      & YDLAP=>SELF%GEOM%YRLAP,YDLEP=>SELF%GEOM%YRELAP)
      ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NGPBLKS=>YDDIM%NGPBLKS,NPROMA=>YDDIM%NPROMA, &
        & NSPEC2=>YDDIM%NSPEC2,NSPEC2V=>YDMP%NSPEC2V,NBSETLEV=>YDMP%NBSETLEV, &
        & NPSP=>YDMP%NPSP,NBSETSP=>YDMP%NBSETSP,NRESOL=>YDDIM%NRESOL)

        IVSETSC(1) = NBSETSP

        ALLOCATE(PGP3D(NPROMA,NFLEVG,1,NGPBLKS))
        PGP3D = 0.0_JPRB
        ALLOCATE(PGP2D(NPROMA,1,NGPBLKS))
        PGP2D = 0.0_JPRB

        ! KSI must not be modified in SDL mode, create a copy before applying the localizations.
        PSP3D=KSI%PSP3D
        PSP2D=KSI%PSP2D

        !--------------------------------------------------------------------
        WRITE(NULOUT,*) "====> LOCALIZATION_SQRT_MULT_SP: Apply localization"

        IF (NPRTRV > 1) THEN
          ! Transpose spectral data to vertical columns
          LLSELECT3D(:)=.TRUE.
          LLSELECT2D(:)=.TRUE.
          IF (NPSP == 1) ZSPP(:,1)=PSP2D(1,:)
          CALL TRMTOS(SELF%GEOM,PSPSEL3D=PSP3D,PSPSEL2D=ZSPP, &
            & PSPSEL3DG=ZSP3D,PSPSEL2DG=ZSP2D, &
            & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)

          ! Multiply by vertical correlations
          CALL VERTICAL_LOC_SP(SELF, ZSP3D, ZSP2D, 1, NSPEC2V, LSQRT=.TRUE.)

          ! Transpose spectral data back to level structure
          CALL TRSTOM(SELF%GEOM,PSPSEL3DG=ZSP3D,PSPSEL2DG=ZSP2D, &
            & PSPSEL3D=PSP3D,PSPSEL2D=ZSPP, &
            & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)
          IF (NPSP == 1) PSP2D(1,:)=ZSPP(:,1)

        ELSE
          ZSPP(:,1)=PSP2D(1,:)
          CALL VERTICAL_LOC_SP(SELF, PSP3D, ZSPP, 1, NSPEC2, LSQRT=.TRUE.)
          PSP2D(1,:)=ZSPP(:,1)
        ENDIF

        ! Multiply by horizontal correlations
        IF (LELAM) THEN
          CALL EHORIZONTAL_LOC_SP(SELF, PSP3D, 1, NSPEC2, YDLAP%NVALUE, YDLEP%MVALUE, PSP2D=PSP2D)
        ELSE
          CALL HORIZONTAL_LOC_SP(SELF, PSP3D, 1, NSPEC2, YDLAP%NVALUE, PSP2D=PSP2D)
        ENDIF

        ! convert spectral back to gridpoint
        PGP3D = 0.0_JPRB
        PGP2D = 0.0_JPRB

        CALL SET_IMZERO(SELF, PSP3D, PSP2D=PSP2D)
        IF (LELAM) THEN
          CALL EINV_TRANS(KRESOL=NRESOL, &
            & PSPSC3A=PSP3D, PSPSC2=PSP2D, KPROMA=NPROMA, KVSETSC3A=NBSETLEV,&
            & KVSETSC2=IVSETSC, PGP3A=PGP3D, PGP2=PGP2D)
        ELSE
          CALL INV_TRANS(KRESOL=NRESOL, &
            & PSPSC3A=PSP3D, PSPSC2=PSP2D, KPROMA=NPROMA, KVSETSC3A=NBSETLEV,&
            & KVSETSC2=IVSETSC, PGP3A=PGP3D, PGP2=PGP2D)
        ENDIF

      END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_SQRT_MULT_SP',1,ZHOOK_HANDLE)

  END SUBROUTINE LOCALIZATION_SQRT_MULT_SP

  !------------------------------------------------------------------------------------------

      !**** *HORIZONTAL_LOC_SP*     -

      !     PURPOSE.
      !     --------

      !**   INTERFACE.
      !     ----------

      !        *CALL* *HORIZONTAL_LOC_SP(...)*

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
  SUBROUTINE HORIZONTAL_LOC_SP(SELF, PSP3D, KSPSTA, KSPEND, KNVALUE, PSP2D)

    IMPLICIT NONE

    TYPE(DEF_LOC)               ,INTENT(IN)    :: SELF
    REAL(KIND=JPRB)             ,INTENT(INOUT) :: PSP3D(:,:,:)
    INTEGER(KIND=JPIM)          ,INTENT(IN)    :: KSPSTA
    INTEGER(KIND=JPIM)          ,INTENT(IN)    :: KSPEND
    INTEGER(KIND=JPIM)          ,INTENT(IN)    :: KNVALUE(:)
    REAL(KIND=JPRB)   ,OPTIONAL, INTENT(INOUT) :: PSP2D(:,:)

    REAL(KIND=JPRB) :: ZHOOK_HANDLE
    INTEGER(KIND=JPIM) :: IN, ILV, JLV, JNM

    !-----------------------------------------------------------------

    !*    1.    DIVISION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
    !           ---------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('HORIZONTAL_LOC_SP',0,ZHOOK_HANDLE)
    ASSOCIATE(YDDIMV=>SELF%GEOM%YRDIMV,YDMP=>SELF%GEOM%YRMP)
      ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL,MYLEVS=>YDMP%MYLEVS,NBSETSP=>YDMP%NBSETSP)

        !CALL GSTATS(1096,0)
        WRITE(NULOUT,*) "===> HORIZONTAL_LOC_SP"

        !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,JLV,ILV)
        DO JNM=KSPSTA,KSPEND
          IN=KNVALUE(JNM)
          DO JLV=1,NFLEVL
            ILV=MYLEVS(JLV)
            PSP3D(JLV,JNM,1) = PSP3D(JLV,JNM,1)*SELF%HLOCOR(IN,ILV)
          ENDDO
        ENDDO
        !$OMP END PARALLEL DO

        IF (PRESENT(PSP2D).AND.(NBSETSP == MYSETV)) THEN
          !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN)
          DO JNM=KSPSTA,KSPEND
            IN=KNVALUE(JNM)
            PSP2D(1,JNM) = PSP2D(1,JNM)*SELF%HLOCOR(IN,SELF%NFLEVGP1)
          ENDDO
          !$OMP END PARALLEL DO
        ENDIF

          !     ------------------------------------------------------------------
          !CALL GSTATS(1096,1)
      END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('HORIZONTAL_LOC_SP',1,ZHOOK_HANDLE)
  END SUBROUTINE HORIZONTAL_LOC_SP

  !     ------------------------------------------------------------------

  SUBROUTINE VERTICAL_LOC_SP(SELF, PSP3D, PSP2D, KSPSTA, KSPEND, LSQRT)

    !**** *VERTICAL_LOC_SP*    - TRANSFORMATION OF MODEL FIELDS

    !     PURPOSE.
    !     --------

    !           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
    !           ERROR CORRELATION MATRICES
    !           AND MULTIPLY OR DIVIDE BY THE EIGENVALUES

    !**   INTERFACE.
    !     ----------

    !        *CALL* *VERTICAL_LOC_SP(...)*
    !
    !        EVALS   Eigenvalues  (dimensions: nlev)                         (input)
    !        EVECS   Eigenvectors ( dimensions: nlev,nlev )                  (input)
    !        PSP3D   3d variable                                             (input/output)
    !        KSPSTA  First Spectral column                                   (input)
    !        KSPEND  Last Spectral column                                    (input)

    !     METHOD.
    !     -------

    !     EXTERNALS.
    !     ----------

    !     REFERENCE.
    !     ----------

    !     AUTHOR.
    !     -------

    !     MODIFICATIONS.
    !     --------------

    !     ------------------------------------------------------------------

    IMPLICIT NONE

    TYPE(DEF_LOC)     ,INTENT(IN)    :: SELF
    REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP3D(:,:,:)
    REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP2D(:,:)
    INTEGER(KIND=JPIM),INTENT(IN)    :: KSPSTA
    INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEND
    LOGICAL, OPTIONAL ,INTENT(IN)    :: LSQRT

    INTEGER(KIND=JPIM)               :: ILEV,INM,II,IJ,IVEC
    REAL(KIND=JPRB)                  :: ZHOOK_HANDLE
    REAL(KIND=JPRB)   ,  ALLOCATABLE :: ZSPG(:,:)
    LOGICAL                          :: LLNOTSQRT
    REAL(KIND=JPRB)                  :: ZEVAL

    !     ------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('VERTICAL_LOC_SP',0,ZHOOK_HANDLE)

    ASSOCIATE(YDDIMV=>SELF%GEOM%YRDIMV)
      ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
        !CALL GSTATS(1097,0)

        ! Allocate and init local arrays
        IVEC = CEILING(SELF%NFLEVGP1/3.0_JPRB)

        LLNOTSQRT = .TRUE.
        IF (PRESENT(LSQRT)) THEN
          IF ( LSQRT ) LLNOTSQRT=.FALSE.
        ENDIF

        ALLOCATE(ZSPG(IVEC,KSPSTA:KSPEND))
        ZSPG = 0.0_JPRB

        !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(INM,II,IJ)
        DO INM=KSPSTA,KSPEND
          DO II=1,IVEC
            DO IJ=1,NFLEVG
              ZSPG(II,INM)= &
                & ZSPG(II,INM)+SELF%EVECS(IJ,II)*PSP3D(IJ,INM,1)
            ENDDO
            ZSPG(II,INM)= &
              & ZSPG(II,INM)+SELF%EVECS(SELF%NFLEVGP1,II)*PSP2D(INM,1)
          ENDDO
        ENDDO
        !$OMP END PARALLEL DO

        !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(ILEV,ZEVAL)
        DO ILEV=1,IVEC
          ZEVAL=SELF%EVALS(ILEV)
          IF (LLNOTSQRT) ZEVAL = ZEVAL*ZEVAL
          DO INM=KSPSTA,KSPEND
            ZSPG(ILEV,INM)=ZSPG(ILEV,INM)*ZEVAL
          ENDDO
        ENDDO
        !$OMP END PARALLEL DO

        !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(INM,II,IJ)
        DO INM=KSPSTA,KSPEND
          DO II=1,NFLEVG
            PSP3D(II,INM,1) = 0.0_JPRB
            DO IJ=1,IVEC
              PSP3D(II,INM,1)= &
                & PSP3D(II,INM,1)+SELF%EVECS(II,IJ)*ZSPG(IJ,INM)
            ENDDO
          ENDDO
          PSP2D(INM,1) = 0.0_JPRB
          DO IJ=1,IVEC
            PSP2D(INM,1)= &
              & PSP2D(INM,1)+SELF%EVECS(SELF%NFLEVGP1,IJ)*ZSPG(IJ,INM)
          ENDDO
        ENDDO
        !$OMP END PARALLEL DO

        ! Clear memory
        DEALLOCATE(ZSPG)

      END ASSOCIATE
    END ASSOCIATE
    !     ------------------------------------------------------------------
    !CALL GSTATS(1097,1)
    IF (LHOOK) CALL DR_HOOK('VERTICAL_LOC_SP',1,ZHOOK_HANDLE)

  END SUBROUTINE VERTICAL_LOC_SP

  SUBROUTINE GAUSSIAN(Z, LENGTH, ZOUT)
    !**** *GAUSSIAN*

    !**   INTERFACE.
    !     ----------

    !        *CALL* *GAUSSIAN(...)*
    !
    !        Z      :
    !        LENGTH :
    !        ZOUT    :

    !     ------------------------------------------------------------------

    REAL(KIND=JPRB) , INTENT(IN)     :: Z
    REAL(KIND=JPRB) , INTENT(IN)     :: LENGTH
    REAL(KIND=JPRB) , INTENT(INOUT)  :: ZOUT

    REAL(KIND=JPRB)    :: ZZ

    ZZ = Z * (SQRT(0.5_JPRB)/LENGTH)
    ZOUT = EXP(-ZZ*ZZ)

  END SUBROUTINE GAUSSIAN

  SUBROUTINE GASPARI_COHN(Z, ZLENGTH, ZOUT)
    !**** *GASPARI_COHN*

    !**   INTERFACE.
    !     ----------

    !        *CALL* *GASPARI_COHN(...)*
    !
    !        Z      :
    !        LENGTH : Defined as the Daley's lengthscale L=SQRT(-1/d^2 C/dz^2)|z=0
    !                 Thus, here we have : GC's c = SRQT(10/3) L
    !        ZOUT    :

    !     ------------------------------------------------------------------

    REAL(KIND=JPRB) , INTENT(IN)     :: Z
    REAL(KIND=JPRB) , INTENT(IN)     :: ZLENGTH
    REAL(KIND=JPRB) , INTENT(INOUT)  :: ZOUT

    REAL(KIND=JPRB)    :: ZC,ZDIVC,ZDIVC2,ZDIVC3,ZDIVC4,ZDIVC5

    ZC = SQRT(10.0_JPRB/3.0_JPRB) * ZLENGTH
    ZDIVC = Z / ZC
    ZDIVC5 = ZDIVC**5
    ZDIVC4 = 0.5_JPRB*(ZDIVC**4)
    ZDIVC3 = 5.0_JPRB/8.0_JPRB*(ZDIVC**3)
    ZDIVC2 = 5.0_JPRB/3.0_JPRB*(ZDIVC**2)

    IF (Z .LE. ZC ) THEN
      ZOUT = -0.25_JPRB*ZDIVC5 + ZDIVC4 + ZDIVC3 - ZDIVC2 + 1.0_JPRB
    ELSE IF (Z .LE. (2.0_JPRB*ZC) ) THEN
      ZOUT = ZDIVC5/12.0_JPRB - ZDIVC4 + ZDIVC3 + ZDIVC2 -5.0_JPRB*ZDIVC
      ZOUT = ZOUT + 4.0_JPRB - 2.0_JPRB/3.0_JPRB/ZDIVC
    ELSE
      ZOUT = 0.0_JPRB
    ENDIF

  END SUBROUTINE GASPARI_COHN

  SUBROUTINE SET_IMZERO(SELF, PSP3D, PSP2D)

    !   Purpose.
    !   --------
    !     Set/check imaginary coef M=0 to 0.

    !   Author.
    !   -------
    ! ------------------------------------------------------------------

    IMPLICIT NONE
    TYPE(DEF_LOC)               , INTENT(IN)    :: SELF
    REAL(KIND=JPRB)             , INTENT(INOUT) :: PSP3D(:,:,:)
    REAL(KIND=JPRB), OPTIONAL   , INTENT(INOUT) :: PSP2D(:,:)

    INTEGER(KIND=JPIM) :: JN, JL, II
    REAL(KIND=JPRB) :: ZHOOK_HANDLE

    ! ------------------------------------------------------------------
    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV,YDLAP=>SELF%GEOM%YRLAP)
      ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NFLEVL=>YDDIMV%NFLEVL,NSMAX=>YDDIM%NSMAX)

        IF (.NOT.LELAM) THEN
          IF (YDLAP%NASM0(0) > 0) THEN
            DO JN=0,NSMAX
              II=YDLAP%NASM0(0)+1+2*JN
              DO JL=1,NFLEVL
                PSP3D(JL,II,1)=0.0_JPRB
              ENDDO
              IF (PRESENT(PSP2D)) THEN
                PSP2D(1,II)=0.0_JPRB
              ENDIF
            ENDDO
          ENDIF
        ENDIF

      END ASSOCIATE
    END ASSOCIATE

  END SUBROUTINE SET_IMZERO

  SUBROUTINE EIGENMD_4LOC(PMATRIX,PMODES,PEIGENV,KDIM)

    !**** *EIGENMD_4LOC*   - Computes eigenvalues and eigenvectors

    !     Purpose.
    !     --------

    !     Method.
    !     -------
    !           Computes eigenvalues and eigenvectors of a square matrix
    !           PMATRIX of dimension KDIM. The eigenvalues and eigenvectors
    !           are ordered. The eigenvectors are normalized and their sign's are
    !           fixed so as to ensure reproducibility of the final matrix of
    !           normal modes. A matrix of normal modes PMODES is constructed.

    !**   Interface.
    !     ----------
    !        *CALL* *EIGENMD(PMATRIX,PMODES,KDIM)*

    !        Explicit arguments :
    !        --------------------
    !           Input:
    !                   PMATRIX  -  Square matrix of dimension KDIM
    !                   KDIM     -  Dimension of square matrix PMATRIX
    !           Output:
    !                   PMODES   -  Matrix of normalized eigenvectors of the
    !                               matrix PMATRIX
    !                   PEIGENV  -  Vector of eigenvalues of the matrix PMATRIX

    !        Implicit arguments :
    !        --------------------
    !        None

    !     Method.
    !     -------
    !        See documentation

    !     Externals.
    !     ----------
    !     EIGSOL - An interface to RG (an eigenvalue/vector solver in EISPACK)
    !     SCORDO - sort eigenvalues/vectors
    !     MINV   - sort eigenvalues/vectors

    !     Reference.
    !     ----------
    !        ECMWF Research Department documentation of the IFS

    !     Author.
    !     -------
    !        Bill Heckley  *ECMWF*

    !     Modifications.
    !     --------------
    !        None
    !        2000-09-13 M.Fisher: don't square-root the eigenvalues
    !        M.Hamrud      01-Oct-2003 CY28 Cleaning
    !        K.Yessad (Nov 2006): add output logical variables saying
    !         if the matrix to be diagonalised has real negative or
    !         imaginary eigenvalues.
    !     ------------------------------------------------------------------

    USE PARKIND1  ,ONLY : JPIM     ,JPRB
    USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

    !     ------------------------------------------------------------------

    IMPLICIT NONE

    INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM
    REAL(KIND=JPRB)   ,INTENT(IN)    :: PMATRIX(KDIM,KDIM)
    REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMODES(KDIM,KDIM)
    REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEIGENV(KDIM)

    !     ------------------------------------------------------------------

    INTEGER(KIND=JPIM) :: IWO(KDIM),JJJ(1)

    REAL(KIND=JPRB) :: ZA(KDIM,KDIM),  ZFR(KDIM), ZFI(KDIM)
    REAL(KIND=JPRB) :: ZMO(KDIM,KDIM), ZWO(KDIM)

    INTEGER(KIND=JPIM) :: IER, ISIGN, J, JI, JJ, JL1, JL2

    REAL(KIND=JPRB) :: ZSUM, ZSUMI, ZTES, ZEPS
    REAL(KIND=JPRB) :: ZHOOK_HANDLE

    !     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "eigsol.h"

    !     ------------------------------------------------------------------

    IF (LHOOK) CALL DR_HOOK('EIGENMD_4LOC',0,ZHOOK_HANDLE)

    !     ------------------------------------------------------------------

    !*       1.   SOLVE EIGEN PROBLEM
    !             -------------------
    DO JL1=1,KDIM
      DO JL2=1,KDIM
        ZA(JL1,JL2) = PMATRIX(JL1,JL2)
      ENDDO
    ENDDO

    CALL EIGSOL(KDIM,KDIM,ZA,ZFR,ZFI,1,ZMO,IWO,ZWO,IER)
    IF(IER /= 0)THEN
      CALL ABOR1('ABORT IN EIGENMD AFTER CALL TO RG')
    ENDIF

    !     ------------------------------------------------------------------

    !*       2.   ORDER THE MODES
    !             ---------------
    CALL SCORDO_4LOC(KDIM,ZFR,ZFI,ZMO,ZA)
    DO JL1=1,KDIM
      DO JL2=1,KDIM
        PMODES(JL1,KDIM+1-JL2) = ZMO(JL1,JL2)
      ENDDO
    ENDDO
    DO JL1=1,KDIM
      PEIGENV(KDIM+1-JL1) = ZFR(JL1)
    ENDDO

    ! If the non-zero imaginary parts of the eigenvalues are negligible
    ! compared to their real counterparts, we reset them to zero.
    ZEPS=1.E-13_JPRB
    DO JL1=1,KDIM
      IF (ABS(ZFI(JL1)) < ZEPS*ABS(ZFR(JL1))) ZFI(JL1)=0.0_JPRB
    ENDDO

    JJJ=MAXLOC(ZFI(1:KDIM))
    ZTES=ABS(ZFI(JJJ(1)))

    !     ------------------------------------------------------------------

    !*       3.   NORMALIZE THE MODES
    !             -------------------
    DO J=1,KDIM
      ZSUM = 0.0_JPRB
      DO JJ=1,KDIM
        ZSUM = ZSUM + PMODES(JJ,J)*PMODES(JJ,J)
      ENDDO
      ZSUMI = 1.0_JPRB/SQRT(ZSUM)
      DO JJ=1,KDIM
        PMODES(JJ,J) = PMODES(JJ,J)*ZSUMI
      ENDDO
    ENDDO

    !     ------------------------------------------------------------------

    !*       4.   CHECK THE SIGNS OF THE MODES
    !             ----------------------------
    DO J=1,KDIM
      ISIGN = +1
      IF (PMODES(KDIM,J) < 0.0_JPRB) ISIGN = -ISIGN
      IF (ISIGN == -1) THEN
        DO JI=1,KDIM
          PMODES(JI,J) = - PMODES(JI,J)
        ENDDO
      ENDIF
    ENDDO
    DO JL1=1,KDIM
      DO JL2=1,KDIM
        ZMO(JL1,JL2) = PMODES(JL1,JL2)
      ENDDO
    ENDDO

    IF (LHOOK) CALL DR_HOOK('EIGENMD_4LOC',1,ZHOOK_HANDLE)
  END SUBROUTINE EIGENMD_4LOC


  ! ------------------------------------------------------------------

  SUBROUTINE XUTRII_4LOC(KS,PS,KND)

    !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    !  FONCTION REALISEE
    !  -----------------
    !  CLASSEMENT DES ADRESSES DES ELEMENTS D'UN TABLEAU DE REELS ,
    !  CORRESPONDANT AU CLASSEMENT PAR ORDRE CROISSANT DES ELEMENTS DE
    !  CE TABLEAU .

    !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    USE PARKIND1  ,ONLY : JPIM     ,JPRB
    USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

    IMPLICIT NONE
    INTEGER(KIND=JPIM),INTENT(IN)    :: KS
    REAL(KIND=JPRB)   ,INTENT(IN)    :: PS(KS)
    INTEGER(KIND=JPIM),INTENT(OUT)   :: KND(KS)
    LOGICAL ::       LLINV

    INTEGER(KIND=JPIM) :: I, IS1, J
    REAL(KIND=JPRB) :: ZHOOK_HANDLE

    IF (LHOOK) CALL DR_HOOK('XUTRII_4LOC',0,ZHOOK_HANDLE)
    DO J=1,KS
      KND(J) = J
    ENDDO
    IS1 = KS - 1

    LLINV = .TRUE.
    DO WHILE (LLINV)
      LLINV = .FALSE.
      DO J=1,IS1
        IF (ABS(PS(KND(J))) > ABS(PS(KND(J+1)))) THEN
          I = KND(J+1)
          KND(J+1) = KND(J)
          KND(J) = I
          LLINV = .TRUE.
        ENDIF
      ENDDO
    ENDDO

    IF (LHOOK) CALL DR_HOOK('XUTRII_4LOC',1,ZHOOK_HANDLE)
  END SUBROUTINE XUTRII_4LOC

  ! ------------------------------------------------------------------

  SUBROUTINE SCORDO_4LOC(KORDR,PFREQR,PFREQI,PWHOU,PWORK)

    !**** *SCORDO* - Order frequencies and corresponding normal modes.

    !     Purpose.   To sort the frequencies and corresponding normal modes
    !     --------   in ascending order.

    !     ------------------------------------------------------------------

    USE PARKIND1  ,ONLY : JPIM     ,JPRB
    USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

    IMPLICIT NONE

    INTEGER(KIND=JPIM),INTENT(IN)    :: KORDR
    REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFREQR(KORDR)
    REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFREQI(KORDR)
    REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWHOU(KORDR,KORDR)
    REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWORK(KORDR,KORDR)
    REAL(KIND=JPRB) :: ZONER(KORDR),ZONEI(KORDR)
    INTEGER(KIND=JPIM) :: INDEX(KORDR)

    INTEGER(KIND=JPIM) :: J1, J2
    REAL(KIND=JPRB) :: ZHOOK_HANDLE

    !     ------------------------------------------------------------------

    !*       1.    SORT FREQUENCIES.
    !              ----------------

    IF (LHOOK) CALL DR_HOOK('SCORDO',0,ZHOOK_HANDLE)
    CALL XUTRII_4LOC(KORDR,PFREQR,INDEX)

    !     ------------------------------------------------------------------

    !*       2.    REORDER FREQUENCIES AND NORMAL MODES.
    !              -------------------------------------

    DO J1=1,KORDR
      ZONER(J1)=PFREQR(INDEX(J1))
      ZONEI(J1)=PFREQI(INDEX(J1))
    ENDDO

    DO J1=1,KORDR
      PFREQR(J1)=ZONER(J1)
      PFREQI(J1)=ZONEI(J1)
    ENDDO

    DO J1=1,KORDR
      DO J2=1,KORDR
        PWORK(J2,J1)= PWHOU(J2,INDEX(J1))
      ENDDO
    ENDDO

    DO J1=1,KORDR
      DO J2=1,KORDR
        PWHOU(J2,J1)=PWORK(J2,J1)
      ENDDO
    ENDDO

    !  ------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('SCORDO_4LOC',1,ZHOOK_HANDLE)
  END SUBROUTINE SCORDO_4LOC

  ! ---------------------------------------------------------------------

  SUBROUTINE GET_FIELDS(DX, PGP3D, PGP2D)
      !**** *GET_FIELDS* -

      !     Purpose:
      !     --------
      !     Put DX in a 3D field for localization
      !
      !------------------------------------------------------------------

    IMPLICIT NONE

    TYPE(FIELDS_BASE)                      , INTENT(INOUT):: DX
    REAL(KIND=JPRB),  ALLOCATABLE          , INTENT(INOUT):: PGP3D(:,:,:,:)
    REAL(KIND=JPRB),  ALLOCATABLE          , INTENT(INOUT):: PGP2D(:,:,:)

    TYPE(FIELD_ACCESS),POINTER :: YLFAC
    INTEGER(KIND=JPIM)  :: JBLK,IKGLO,IST,IEND
    REAL(KIND=JPRB)     :: ZHOOK_HANDLE

    IF (LHOOK) CALL DR_HOOK('LOCALIZATION_MOD:GET_FIELDS',0,ZHOOK_HANDLE)
    ASSOCIATE(YDDIM=>DX%GEOM%YRDIM,YDDIMV=>DX%GEOM%YRDIMV,YDGEM=>DX%GEOM%YRGEM,YDMP=>DX%GEOM%YRMP)
      ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS,NPROMA=>YDDIM%NPROMA,NFLEVG=>YDDIMV%NFLEVG,NGPTOT=>YDGEM%NGPTOT)

        ALLOCATE(PGP3D(NPROMA,NFLEVG,1,NGPBLKS))
        PGP3D = 0.0_JPRB
        ALLOCATE(PGP2D(NPROMA,1,NGPBLKS))
        PGP2D = 0.0_JPRB

        !$OMP PARALLEL PRIVATE(JBLK,IKGLO,IST,IEND,YLFAC)
        ALLOCATE(YLFAC)
        !$OMP DO SCHEDULE(STATIC)
        DO JBLK=1,NGPBLKS
          IKGLO = 1+(JBLK-1)*NPROMA
          IST = 1
          IEND = MIN(NPROMA,NGPTOT-IKGLO+1)
          DO WHILE (DX%FIELD%FIELD_ITERATED(KFIDS=DX%VARS%FIELDIDS,KBLOCK=JBLK,FAC=YLFAC) == 1)
            IF(ASSOCIATED(YLFAC%RR1)) THEN
              PGP2D(IST:IEND,1,JBLK) = PGP2D(IST:IEND,1,JBLK) + YLFAC%RR1(IST:IEND)
            ELSE
              PGP3D(IST:IEND,:,1,JBLK) = PGP3D(IST:IEND,:,1,JBLK) + YLFAC%RR2(IST:IEND,:)
            ENDIF
          ENDDO
        ENDDO
        !$OMP END DO
        DEALLOCATE(YLFAC)
        !$OMP END PARALLEL

    END ASSOCIATE
  END ASSOCIATE
  IF (LHOOK) CALL DR_HOOK('LOCALIZATION_MOD:GET_FIELDS',1,ZHOOK_HANDLE)

END SUBROUTINE GET_FIELDS


SUBROUTINE SET_FIELDS(DX, PGP3D, PGP2D)
    !**** *SET_FIELDS* -

    !     Purpose.
    !     --------
    !     Put localized 3D field in DX
    !
    !------------------------------------------------------------------

  IMPLICIT NONE

  TYPE(FIELDS_BASE)         , INTENT(INOUT) :: DX
  REAL(KIND=JPRB)           , INTENT(INOUT) :: PGP3D(:,:,:,:)
  REAL(KIND=JPRB),  OPTIONAL, INTENT(INOUT) :: PGP2D(:,:,:)


  TYPE(FIELD_ACCESS),POINTER  :: YLFAC
  INTEGER(KIND=JPIM)  :: JBLK,IKGLO,IST,IEND
  REAL(KIND=JPRB)     :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('LOCALIZATION_MOD:SET_FIELDS',0,ZHOOK_HANDLE)
  ASSOCIATE(YDDIM=>DX%GEOM%YRDIM,YDDIMV=>DX%GEOM%YRDIMV,YDGEM=>DX%GEOM%YRGEM,YDMP=>DX%GEOM%YRMP)
    ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS,NPROMA=>YDDIM%NPROMA,NFLEVG=>YDDIMV%NFLEVG,NGPTOT=>YDGEM%NGPTOT)

      !$OMP PARALLEL PRIVATE(JBLK,IKGLO,IST,IEND,YLFAC)
      ALLOCATE(YLFAC)
      !$OMP DO SCHEDULE(STATIC)
      DO JBLK=1,NGPBLKS
        IKGLO = 1+(JBLK-1)*NPROMA
        IST = 1
        IEND = MIN(NPROMA,NGPTOT-IKGLO+1)
        DO WHILE (DX%FIELD%FIELD_ITERATED(KFIDS=DX%VARS%FIELDIDS,KBLOCK=JBLK,FAC=YLFAC) == 1)
          IF(ASSOCIATED(YLFAC%RR1)) THEN
            YLFAC%RR1(IST:IEND) = PGP2D(IST:IEND,1,JBLK)
          ELSE
            YLFAC%RR2(IST:IEND,:) = PGP3D(IST:IEND,:,1,JBLK)
          ENDIF
        ENDDO
      ENDDO
      !$OMP END DO
      DEALLOCATE(YLFAC)
      !$OMP END PARALLEL

  END ASSOCIATE
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('LOCALIZATION_MOD:SET_FIELDS',1,ZHOOK_HANDLE)

END SUBROUTINE SET_FIELDS

END MODULE LOCALIZATION_MOD
