!#############################################################
SUBROUTINE FILTER_RADAR(cvar,kobs,kw,i_elev,nb_elev,NLIN,NCOL)
!#############################################################
!
! Routine effectuant le filtrage median de la vitesse radiale Doppler
!
! NLIN,NCOL : nombre delignes et de colonnes du tableau (en general 512 x 512)
! DX,DY: demie-largeur de la fenetre de filtrage
!   (2*DX+1)*(2*DY+1) donne le nombre total maximal de points dans la fenetre de filtrage
! COEFMEDIAN=% du nomre de pixels non manquants necessaires pour
!   le calcul de la mediane
!
!  Th. Montmerle (CNRM/GMAP) : fevrier 2007

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

IMPLICIT NONE

! Declarations
!--------------
INTEGER(KIND=JPIM), INTENT(IN) :: kobs,kw,i_elev,nb_elev
INTEGER(KIND=JPIM), INTENT(IN) :: NLIN,NCOL
CHARACTER(len=4), INTENT(IN)   :: cvar

REAL(KIND=JPRB), PARAMETER :: ZVRMAX=200.
INTEGER(KIND=JPIM), PARAMETER :: DX=2
INTEGER(KIND=JPIM), PARAMETER :: DY=2
INTEGER(KIND=JPIM), PARAMETER :: COEFMEDIAN=50
REAL(KIND=JPRB)   ,ALLOCATABLE   :: PTAB(:,:),PTAB_FILTRE(:,:)
REAL(KIND=JPRB)   ,ALLOCATABLE   :: PTAB_LOC(:),PSORT_TAB_LOC(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM),ALLOCATABLE   :: NBWAG(:,:)
INTEGER(KIND=JPIM) ::  NELT,II,JJ,KI,KJ,KK,IMIN,IMAX,JMIN,JMAX
INTEGER(KIND=JPIM) ::  ICOUNT,iobs0,kw0
!-----------------------------------------
IF (LHOOK) CALL DR_HOOK('FILTER_RADAR',0,ZHOOK_HANDLE)

WRITE(NULOUT,*) '===>> MEDIAN FILTER'
WRITE(NULOUT,*) '  Variable traitee:',cvar
WRITE(NULOUT,*) '  Nb de pixels :',NLIN,'x',NCOL
! nombre d elements du sous-tableau:
NELT=(2*DX+1)*(2*DY+1)
WRITE(NULOUT,*) '  Filtre median applique a ',NELT,' pixels'

ALLOCATE(PTAB(NLIN,NCOL))
ALLOCATE(PTAB_FILTRE(NLIN,NCOL))
ALLOCATE(NBWAG(NLIN,NCOL))
NBWAG(:,:) = 0

DO JJ=1,NLIN
   DO II=1,NCOL
      iobs0 = II + (JJ-1)*NCOL
      kw0 = 2 * ((i_elev-1) + nb_elev * (iobs0-1)) + 1
      IF (cvar == 'REFL') THEN
        PTAB(II,JJ) = ZWAGON((kw0+kw),4)
      ELSEIF (cvar == 'DOPW') THEN
        PTAB(II,JJ) = ZWAGON((kw0+kw+1),4)
      ELSE
        WRITE(NULOUT,*)"FILTER_RADAR: BAD ARGUMENT!!"
        STOP
      ENDIF
      IF (PTAB(II,JJ) /= RABSO) NBWAG(II,JJ)=1
   ENDDO
ENDDO

PTAB_FILTRE=PTAB

DO JJ=1,NLIN
   JMIN=JJ-DY
   JMAX=JJ+DY
   IF (JMIN < 1) JMIN=1
   IF (JMAX > NLIN) JMAX=NLIN
   DO II=1,NCOL
      IMIN=II-DX
      IMAX=II+DX
      IF (IMIN < 1) IMIN=1
      IF (IMAX > NCOL) IMAX=NCOL

      ICOUNT=0
      DO KI=IMIN,IMAX
        DO KJ=JMIN,JMAX
          IF (ABS(PTAB(KI,KJ)) < ZVRMAX) ICOUNT=ICOUNT+1
        ENDDO
      ENDDO
      IF (FLOAT(ICOUNT)*100. > (NELT*COEFMEDIAN)) THEN
        ALLOCATE(PTAB_LOC(ICOUNT))
        ALLOCATE(PSORT_TAB_LOC(ICOUNT))
        KK=0
        DO KI=IMIN,IMAX
          DO KJ=JMIN,JMAX
            IF (ABS(PTAB(KI,KJ)) < ZVRMAX) THEN
              KK=KK+1
              PTAB_LOC(KK) = PTAB(KI,KJ)
            ENDIF
          ENDDO
        ENDDO

        !* Classement des valeurs du tableau
        PSORT_TAB_LOC = PTAB_LOC
        DO KK=2,ICOUNT
          DO KI=1,KK-1
            IF (PSORT_TAB_LOC(KK) < PSORT_TAB_LOC(KI)) THEN
               DO KJ=KK-1,KI,-1
                 PSORT_TAB_LOC(KJ+1)=PSORT_TAB_LOC(KJ)
               ENDDO
               PSORT_TAB_LOC(KI)=PTAB_LOC(KK)
            ENDIF
          ENDDO
        ENDDO

        !* Median value
        PTAB_FILTRE(II,JJ) = PSORT_TAB_LOC(ICOUNT/2+1)
        DEALLOCATE(PTAB_LOC)
        DEALLOCATE(PSORT_TAB_LOC)
      ELSE
        PTAB_FILTRE(II,JJ) = RABSI
      ENDIF
   ENDDO
ENDDO

DO JJ=1,NLIN
   DO II=1,NCOL
      iobs0 = II + (JJ-1)*NCOL
      kw0 = 2 * ((i_elev-1) + nb_elev * (iobs0-1)) + 1
      IF (PTAB_FILTRE(II,JJ) == RABSI) THEN
        PTAB_FILTRE(II,JJ) = RABSO
        IF (NBWAG(II,JJ) == 1) ZENT(iobs0+kobs,NCINLV) = ZENT(iobs0+kobs,NCINLV) - 1
      ENDIF
      IF (cvar == 'REFL') THEN
        ZWAGON((kw0+kw),4) = PTAB_FILTRE(II,JJ)
        IF (PTAB_FILTRE(II,JJ) /= RABSO .AND. NBWAG(II,JJ) == 0) &
          &  ZENT(iobs0+kobs,NCINLV) = ZENT(iobs0+kobs,NCINLV) + 1
      ELSEIF (cvar == 'DOPW') THEN
        ZWAGON((kw0+kw+1),4) = PTAB_FILTRE(II,JJ)
        IF (PTAB_FILTRE(II,JJ) /= RABSO .AND. NBWAG(II,JJ) == 0) &
          &  ZENT(iobs0+kobs,NCINLV) = ZENT(iobs0+kobs,NCINLV) + 1
      ENDIF
   ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('FILTER_RADAR',1,ZHOOK_HANDLE)

RETURN
END SUBROUTINE FILTER_RADAR
