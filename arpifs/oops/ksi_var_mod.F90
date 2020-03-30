MODULE KSI_VAR_MOD

  USE PARKIND1                       , ONLY : JPIM, JPRB
  USE YOMHOOK                        , ONLY : LHOOK, DR_HOOK
  USE YOMCT0                         , ONLY : LELAM
  USE ORDER_INDEPENDENT_SUMMATION_MOD, ONLY : ORDER_INDEP_GLOBAL_SUM
  USE GEOMETRY_MOD
  USE YOMMP0          , ONLY : MYPROC
  USE DISGRID_MOD     , ONLY : DISGRID_SEND, DISGRID_RECV

  IMPLICIT NONE
  PRIVATE

  PUBLIC KSI_VAR, KSI_DELETE, KSI_SETUP, KSI_DOT_PROD, KSI_RANDOMIZED

  TYPE KSI_VAR
    TYPE(GEOMETRY),       POINTER      :: GEOM
    REAL(KIND=JPRB),      ALLOCATABLE  :: PSP3D(:,:,:)
    REAL(KIND=JPRB),      ALLOCATABLE  :: PSP2D(:,:)
    REAL(KIND=JPRB),      ALLOCATABLE  :: PGP3D(:,:,:,:)
    REAL(KIND=JPRB),      ALLOCATABLE  :: PGP2D(:,:,:)
  END TYPE KSI_VAR

  character(len=9) :: dataType="notSet" ! at this point...

CONTAINS

  SUBROUTINE KSI_SETUP(SELF, GEOM, DATATYPE_IN)

    !**** *KSI_SETUP* -
    !     Purpose:
    !     --------
    !------------------------------------------------------------------

    IMPLICIT NONE

    TYPE(KSI_VAR)             ,INTENT(INOUT) :: SELF
    TYPE(GEOMETRY),POINTER    ,INTENT(INOUT) :: GEOM
    CHARACTER(len=*)  ,INTENT(IN)    :: DATATYPE_IN

    REAL(KIND=JPRB)    :: ZHOOK_HANDLE

    !     ------------------------------------------------------------------
    CALL GSTATS(1928,0)
    IF (LHOOK) CALL DR_HOOK('KSI_SETUP',0,ZHOOK_HANDLE)

    SELF%GEOM=>GEOM
    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV)
        ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL,NSPEC2=>YDDIM%NSPEC2,NPROMA=>YDDIM%NPROMA,&
            & NGPBLKS=>YDDIM%NGPBLKS)

            dataType=trim(DATATYPE_IN)

            IF ( trim(dataType) == "spectral" ) THEN
                ALLOCATE(SELF%PSP3D(NFLEVL,NSPEC2,1))
                ALLOCATE(SELF%PSP2D(1,NSPEC2))
                SELF%PSP3D=0._JPRB
                SELF%PSP2D=0._JPRB
            else if ( trim(dataType) == "gridPoint" ) then
                ALLOCATE(SELF%PGP3D(NPROMA,NFLEVL,1,NGPBLKS))
                ALLOCATE(SELF%PGP2D(NPROMA,1,NGPBLKS))
                SELF%PGP3D=0._JPRB
                SELF%PGP2D=0._JPRB
            ELSE
                CALL ABOR1('ksi_setup: unknown dataType!')
            END IF

            CALL GSTATS(1928,1)
        END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('KSI_SETUP',1,ZHOOK_HANDLE)

  END SUBROUTINE KSI_SETUP

  SUBROUTINE KSI_DELETE(SELF)

    !**** *KSI_DELETE* -
    !     Purpose:
    !     --------
    !------------------------------------------------------------------

    IMPLICIT NONE

    TYPE(KSI_VAR)     ,INTENT(INOUT) :: SELF

    REAL(KIND=JPRB)    :: ZHOOK_HANDLE

    !     ------------------------------------------------------------------
    CALL GSTATS(1928,0)
    IF (LHOOK) CALL DR_HOOK('KSI_DELETE',0,ZHOOK_HANDLE)

    if ( trim(dataType) == "spectral" ) then
       DEALLOCATE(SELF%PSP3D)
       DEALLOCATE(SELF%PSP2D)
    else if ( trim(dataType) == "gridPoint" ) then
       DEALLOCATE(SELF%PGP3D)
       DEALLOCATE(SELF%PGP2D)
    else
       CALL ABOR1('ksi_delete: unknown dataType!')
    end if

    !WRITE(*,*) "KSI DELETED"

    CALL GSTATS(1928,1)
    IF (LHOOK) CALL DR_HOOK('KSI_DELETE',1,ZHOOK_HANDLE)

  END SUBROUTINE KSI_DELETE

  SUBROUTINE KSI_DOT_PROD(SELF, OTHER, PROD)

    !**** *KSI_DOT_PROD* -
    !     Purpose:
    !     --------
    !------------------------------------------------------------------

    IMPLICIT NONE

    TYPE(KSI_VAR)     ,INTENT(INOUT) :: SELF
    TYPE(KSI_VAR)     ,INTENT(INOUT) :: OTHER
    REAL(KIND=JPRB)   ,INTENT(OUT) :: PROD

    REAL(KIND=JPRB)    :: ZHOOK_HANDLE,ZTMP(1),PRODLOCAL

    INTEGER(KIND=JPIM) :: LEV, COEF, KK, JPROF

    !     ------------------------------------------------------------------
    CALL GSTATS(1928,0)
    IF (LHOOK) CALL DR_HOOK('KSI_DOT_PROD',0,ZHOOK_HANDLE)

    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV)
        ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL,NSPEC2=>YDDIM%NSPEC2,NPROMA=>YDDIM%NPROMA,&
            & NGPBLKS=>YDDIM%NGPBLKS)

            PRODLOCAL=0

            IF ( trim(dataType) == "spectral" ) THEN
                DO LEV = 1, NFLEVL
                    DO COEF = 1, NSPEC2
                        PRODLOCAL = PRODLOCAL + SELF%PSP3D(LEV,COEF,1)*OTHER%PSP3D(LEV,COEF,1)
                    END DO
                END DO
                DO COEF = 1, NSPEC2
                    PRODLOCAL = PRODLOCAL + SELF%PSP2D(1,COEF)*OTHER%PSP2D(1,COEF)
                END DO
            ELSE IF ( trim(dataType) == "gridPoint" ) THEN
                DO KK=1,NGPBLKS
                    DO JPROF=1,NPROMA
                        DO LEV=1,NFLEVL
                            PRODLOCAL = PRODLOCAL + SELF%PGP3D(JPROF,LEV,1,KK)*OTHER%PGP3D(JPROF,LEV,1,KK)
                        END DO
                    END DO
                END DO
                DO KK=1,NGPBLKS
                    DO JPROF=1,NPROMA
                        PRODLOCAL = PRODLOCAL + SELF%PGP2D(JPROF,1,KK)*OTHER%PGP2D(JPROF,1,KK)
                    END DO
                END DO
            ELSE
                CALL ABOR1('ksi_dot_prod: unknown dataType!')
            END IF

            ZTMP(1)=PRODLOCAL
            PROD = ORDER_INDEP_GLOBAL_SUM(ZTMP,KNG=1)

            CALL GSTATS(1928,1)
        END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('KSI_DOT_PROD',1,ZHOOK_HANDLE)

  END SUBROUTINE KSI_DOT_PROD

  SUBROUTINE KSI_RANDOMIZED(SELF,SEED)

    !**** *KSI_RANDOMIZED* -
    !     Purpose: Sets the elements of KSI (SELF) to random, unit gaussian values.

    !--- NB: There is no normalization by the square-root of the spectral norm.

    !--- NB: All seeds in the range SEED to SEED+spec%nsmax are used. On return,
    !---     SEED is incremented by (spec%nsmax+1), so that a subsequent call to
    !---     random_spectral_field will use a new set of seeds.

    USE RANDOM_NUMBERS_MIX

    TYPE(KSI_VAR)     , INTENT(INOUT) :: SELF
    INTEGER(KIND=JPIM), INTENT(INOUT) :: SEED

    INTEGER(KIND=JPIM) :: ii,im,ioff,il,jm,js,jn,jir,jl,len,iseed, start, end
    REAL(KIND=JPRB), ALLOCATABLE :: ZTMP(:)
    REAL(KIND=JPRB), ALLOCATABLE :: ZTMP2D_PROC(:)
    TYPE(randomNumberStream), ALLOCATABLE :: yl_random_stream(:)

    INTEGER(KIND=JPIM) :: IOPROC, JLEV, JKGLO, IST, IEND, IBLK, IROF, JROF
    REAL(KIND=JPRB) :: ZHOOK_HANDLE
    IF (LHOOK) CALL DR_HOOK('KSI_RANDOMIZED',0,ZHOOK_HANDLE)

    ASSOCIATE(YDDIM=>SELF%GEOM%YRDIM,YDDIMV=>SELF%GEOM%YRDIMV,YDGEM=>SELF%GEOM%YRGEM, &
        & YDLAP=>SELF%GEOM%YRLAP,YDLEP=>SELF%GEOM%YRELAP,YDMP=>SELF%GEOM%YRMP)
        ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NFLEVL=>YDDIMV%NFLEVL, &
            & NUMP=>YDDIM%NUMP,NSMAX=>YDDIM%NSMAX,MYLEVS=>YDMP%MYLEVS,NPROMA=>YDDIM%NPROMA,&
            & NGPBLKS=>YDDIM%NGPBLKS,NGPTOTG=>YDGEM%NGPTOTG,NGPTOT=>YDGEM%NGPTOT)

            print*, 'calling ksi_randomized with seed =', seed

            if ( trim(dataType) == "spectral" ) then
                ALLOCATE(yl_random_stream(NUMP))

                !$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(jm,im,js,len,iseed,jn,jir,jl,il,ioff,ztmp)
                DO jm=1,NUMP
                    im=YDLAP%MYMS(jm)

                    IF (.NOT.LELAM) THEN
                        js =YDLAP%NASM0(im)-1
                        len=2*(nsmax-im+1)
                    ELSE
                        js =YDLEP%NESM0(im)-1
                        len=YDLEP%ncpl4m(im)
                    ENDIF

                    allocate (ztmp(len*(nflevg+1))) ! +1 pour le champ 2D (SELF%PSP2D)
                    ztmp = 0._JPRB
                    iseed=SEED+im
                    CALL initialize_random_numbers (iseed,yl_random_stream(jm))
                    CALL gaussian_distribution (ztmp,yl_random_stream(jm))

                    ioff=len*nflevg
                    SELF%PSP2D(1,js+1:js+len)=ztmp(ioff+1:ioff+len)

                    IF (.NOT.LELAM) THEN
                        DO jn=im,nsmax
                            DO jir=0,1
                                js =YDLAP%NASM0(im)+(jn-im)*2+jir
                                DO jl=1,nflevl
                                    il=MYLEVS(jl)
                                    SELF%PSP3D(jl,js,1)=ztmp(js-YDLAP%NASM0(im)+1+len*il)
                                ENDDO
                            ENDDO
                        ENDDO
                    ELSE
                        DO jl=1,nflevl
                            il=MYLEVS(jl)
                            SELF%PSP3D(jl,js+1:js+len,1)=ztmp(len*(il-1)+1:len*(il-1)+len)
                        ENDDO
                    ENDIF
                    deallocate(ztmp)
                ENDDO
                !OMP END PARALLEL DO

                DEALLOCATE(yl_random_stream)
                SEED=SEED+(1+nsmax)

            else if ( trim(dataType) == "gridPoint" ) then

                ALLOCATE(YL_RANDOM_STREAM(1))
                allocate(ZTMP2D_PROC(NGPTOTG))
                allocate(ZTMP(NGPTOTG*(NFLEVG+1))) ! +1 pour le champ 2D (SELF%PGD2D)
                ZTMP = 0._JPRB

                IOPROC = 1
                IF (MYPROC == IOPROC) THEN
                    CALL INITIALIZE_RANDOM_NUMBERS (SEED,YL_RANDOM_STREAM(1))
                    CALL GAUSSIAN_DISTRIBUTION (ZTMP,YL_RANDOM_STREAM(1))
                    SEED=SEED+1
                    DEALLOCATE(YL_RANDOM_STREAM)
                ENDIF

                DO JLEV=1,NFLEVG+1 ! +1 pour le champ 2D (SELF%PGD2D)

                    IF (MYPROC == IOPROC) THEN
                        IST=(JLEV-1)*NGPTOTG+1
                        IEND=IST+NGPTOTG
                        CALL DISGRID_SEND(SELF%GEOM,1,ZTMP(IST:IEND),JLEV,ZTMP2D_PROC)
                    ELSE
                        CALL DISGRID_RECV(SELF%GEOM,IOPROC,1,ZTMP2D_PROC,JLEV)
                    ENDIF

                    DO JKGLO=1,NGPTOT,NPROMA
                        IST=1
                        IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
                        IBLK=(JKGLO-1)/NPROMA+1
                        DO JROF=IST,IEND
                            IROF=JROF+JKGLO-1
                            if ( jlev == NFLEVG+1 ) then
                                SELF%PGP2D(JROF,1,IBLK)      = ZTMP2D_PROC(IROF)
                            else
                                SELF%PGP3D(JROF,JLEV,1,IBLK) = ZTMP2D_PROC(IROF)
                            end if
                        ENDDO
                    ENDDO
                ENDDO
            else
                CALL ABOR1('ksi_randomized: unknown dataType!')
            end if

        END ASSOCIATE
    END ASSOCIATE
    IF (LHOOK) CALL DR_HOOK('KSI_RANDOMIZED',1,ZHOOK_HANDLE)
END SUBROUTINE KSI_RANDOMIZED

END MODULE KSI_VAR_MOD

