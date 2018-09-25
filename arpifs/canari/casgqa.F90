SUBROUTINE CASGQA (ROBHDR , KMXGQ, KMXGSL, PLAT, PLON, KTYPO, KNBPH, KTSK)
!****-------------------------------------------------------------------
!****    CASGQA : SELECTION D'AU PLUS KMXGQ OBSERVATIONS
!****    ------   PAR QUADRANT (OU SECTEUR)
!****
!****    Auteur : MCP 04/90; VC 08/92
!****-------------------------------------------------------------------

!  ENTREE:  KMXGQ : nb. max. d'obs. par secteurs
!  ------   KMXGSL: dimension de KASEL, KQSEL, PDSEL
!           PLAT  : latitude en radian
!           PLON  : longitude en radian
!           KTYPO : type d'obs traite
!           KNBPH : nombre de points traites
!           KTSK  : numero de la tache

!  SORTIE:  implicite dans common QANADA
!  ------     NIASELG ] -|
!             RZDSELG ] -| CORRESPONDANT AUX OBSERVATIONS SELECTIONNEES
!             NINSELG : EST ALORS LE NOMBRE D'OBSERVATION CONSERVEES

!  COMMON UTILISES: YOMOBA - YOMOAHDR - QANADA
!  ---------------

!  SOUS-PROGRAMMES: aucun
!  ---------------

!  DESCRIPTION:     ON TRIE LES OBSERVATIONS PAR QUADRANT. QUAND IL Y
!  -----------      A TROP D'OBSERVATIONS DANS UN QUADRANT, ON GARDE
!                   LES KMXGQ PLUS PROCHES DU POINT CENTRAL DE RECHERCHE

!    DETERMINATION DE QUADRANT
!    =========================                        ^    .P2
!                                                     !   .
!                                              2      !  .   1
!                                                     ! .
!                                        ------------ P1------------> Est
!                                                     !
!                                              3      !      4
!                                                     !

!  MODIFICATIONS:
!  -------------
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   R. El Khatib  16-Aug-2011 Bugfix + optimization
!   C. Soci       28-Feb-2012 Orog + lsm diff for Mesan corr fct.
!   F.Suzat       08-Apr-2018 Robhdr by argument.
!****------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE QALORI   , ONLY : LMESCAN
USE QAPCAD   , ONLY : JPQUAD
USE QANADA   , ONLY : NINSELG  ,NIASELG  ,RZDSELG, RZDOROG, RZDLSMG
USE YOMDB
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW
!----------------------------------------------------------------------

IMPLICIT NONE
TYPE(IFS_DBASE_VIEW),INTENT(INOUT)   :: ROBHDR
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXGQ
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXGSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KNBPH
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KNBPH)
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPO
INTEGER(KIND=JPIM),INTENT(IN)    :: KTSK

!----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IASEL(KMXGQ,JPQUAD), INSEL(JPQUAD)
REAL(KIND=JPRB) ::    ZDSEL(KMXGQ,JPQUAD), ZDORO(KMXGQ,JPQUAD), ZDLSM(KMXGQ,JPQUAD)

INTEGER(KIND=JPIM) :: IAD, IFTQA1, IFTQA2, IDEC, IQ, JTYPO, JOB, JQ
INTEGER(KIND=JPIM) :: II(JPQUAD)
INTEGER(KIND=JPIM) :: IOBS, INCR, JH

REAL(KIND=JPRB) :: ZLA1, ZLA2, ZLO1, ZLO2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------


!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CASGQA',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

DO JH = 1 , KNBPH

  IF (NINSELG(KTYPO,JH,KTSK) <= KMXGQ) CYCLE

!**---------------------------------------------------------------------
!**  - 1 - INITIALISATION PREALABLE.
!**        ------------------------

  INSEL(:) = 0
  IDEC = 0
  DO JTYPO = 1 , KTYPO-1
    IDEC = IDEC + NINSELG(JTYPO,JH,KTSK)
  ENDDO
  ZLA1 = PLAT(JH)
  ZLO1 = PLON(JH)

!**---------------------------------------------------------------------
!**  - 2 - TRI PAR QUADRANT ET COMPTAGE AVEC LIMITATION EVENTUELLE.
!**        -------------------------------------------------------

!cdir on_adb(ZDSEL)
  DO JOB = 1 , NINSELG(KTYPO,JH,KTSK)
    IAD = NIASELG(IDEC+JOB,JH,KTSK)
    ZLA2 = ROBHDR%HDR%LAT(IAD)
    ZLO2 = ROBHDR%HDR%LON(IAD)
    IF (ZLA2 >= ZLA1) THEN
      IFTQA1=1
      IFTQA2=2
    ELSE
      IFTQA1=4
      IFTQA2=3
    ENDIF
    IF (SIN(ZLO2-ZLO1) >= 0.0_JPRB) THEN
      IQ=IFTQA1
    ELSE
      IQ=IFTQA2
    ENDIF
    IOBS=IDEC+JOB
    IF (INSEL(IQ) < KMXGQ) THEN
      INSEL(IQ)           = INSEL(IQ) + 1
      IASEL(INSEL(IQ),IQ) = NIASELG(IOBS,JH,KTSK)
      ZDSEL(INSEL(IQ),IQ) = RZDSELG(IOBS,JH,KTSK)
      IF (LMESCAN) THEN
        ZDORO(INSEL(IQ),IQ) = RZDOROG(IOBS,JH,KTSK)
        ZDLSM(INSEL(IQ),IQ) = RZDLSMG(IOBS,JH,KTSK)
      ENDIF
      IF (INSEL(IQ)==KMXGQ) THEN
        II(IQ)=MAXLOC(ZDSEL(1:KMXGQ,IQ),DIM=1)
      ENDIF
    ELSEIF (RZDSELG(IOBS,JH,KTSK) < ZDSEL(II(IQ),IQ)) THEN
      IASEL(II(IQ),IQ) = NIASELG(IOBS,JH,KTSK)
      ZDSEL(II(IQ),IQ) = RZDSELG(IOBS,JH,KTSK)
      IF (LMESCAN) THEN
        ZDORO(II(IQ),IQ) = RZDOROG(IOBS,JH,KTSK)
        ZDLSM(II(IQ),IQ) = RZDLSMG(IOBS,JH,KTSK)
      ENDIF
      II(IQ)=MAXLOC(ZDSEL(1:KMXGQ,IQ),DIM=1)
    ENDIF
  ENDDO

!**---------------------------------------------------------------------
!**  - 3 - RANGEMENT POUR LA SORTIE.
!**        ------------------------

  NINSELG(KTYPO,JH,KTSK) = SUM(INSEL)
  INCR=IDEC
  DO JQ  = 1 , JPQUAD
    DO JOB = 1 , INSEL(JQ)
      INCR=INCR+1
      NIASELG(INCR,JH,KTSK) = IASEL(JOB,JQ)
      RZDSELG(INCR,JH,KTSK) = ZDSEL(JOB,JQ)
      IF (LMESCAN) THEN
        RZDOROG(INCR,JH,KTSK) = ZDORO(JOB,JQ)
        RZDLSMG(INCR,JH,KTSK) = ZDLSM(JOB,JQ)
      ENDIF
    ENDDO
  ENDDO

ENDDO

!**---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CASGQA',1,ZHOOK_HANDLE)


END SUBROUTINE CASGQA
