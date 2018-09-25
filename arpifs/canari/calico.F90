SUBROUTINE CALICO(ROBHDR,ROBODY)
!--------------------------------------------------------------------
!   CALICO : Initialisation des ecart-types d'erreur d'observation
!   ------   et des ecart-types d'erreur de representativite
!--------------------------------------------------------------------
!  But : initialisation  des ecart-types d'erreur d'observation et des
!  ---   ecart-types d'erreur de representativite pour tous les parametres;
!        mise a jour des pressions manquantes
!--------------------------------------------------------------------
!  Sequence d'appel     : CALL CALICO
!  ----------------
!  Sous-programme amont : CAMELO
!  --------------------
!  COMMON utilises      : YOMDIMO  - YOMOBA   - QAETEO  - QAKEKI
!  ---------------        YOMCMHDR - YOMCMBDY - YOMVNMB - YOMOCTP
!  Algorithme :
!  ----------
!    - initialisations
!    - pour chaque observation
!       - recherche du sous-type d'observations
!       - pour chaque parametre de l'observation
!          - recherche de l'indice du parametre concerne
!          - recherche des niveaux pression correspondants
!          - saisie de l'ecart-type d'erreur d'observation
!          - saisie de l'ecart-type d'erreur de representativite
!--------------------------------------------------------------------
!  auteur        :  Ph. Caille  04/90

!  modifications :
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!--------------------------------------------------------------------
!   F.Suzat       08-Apr-2018 ROBHDR & ROBODY by argument
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE QAPASS   , ONLY : JPNVS
USE YOMDIMO  , ONLY : NOBTOT
USE YOMANCS  , ONLY : RMDI
USE QAETEO   , ONLY : ECTERO   ,ETEOST
USE QAREF    , ONLY : REF_STAT
USE YOMDB
USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSHSCD   ,NRADOH   ,&
 & NABSCD   ,NSHRED   ,NATSHS   ,NSYRCD   ,NAIREP   ,&
 & NSATOB   ,NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD  
USE YOMLUN   , ONLY : NULOUT
USE QAKEKI   , ONLY : NDBCVF   ,NCQFCO   ,NCQFPC   ,NCQFPI   ,&
 & NCQFIN   ,NCQECO   ,NCQEPC   ,NCQEPI   ,NCQEIN   ,&
 & NCQKCO   ,NCQKPC   ,NCQKPI   ,NCQKIN   ,NCUPS    ,&
 & NCUUVT   ,NCUHU    ,NCUT2M   ,NCUH2M   ,NCUV10   ,&
 & NCURR    ,NCUSN    ,NCUSST  
USE VARNO_MODULE, ONLY : VARNO
USE QACTEX   , ONLY : LVERAL
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT)     :: ROBHDR,ROBODY

REAL(KIND=JPRB) :: ZOUAVE(JPNVS-1), ZLOGP(JPNVS)
LOGICAL :: LLSATEM

INTEGER(KIND=JPIM) :: ICDT, INBWAG, INDCOU, INIVO, INOVAR, IOBTYP, IOPARO, &
 & IOSTYP, ITPSB, J1, JA, JB, JH, JO, IRDFL, IFLG, IVAL, IWAG, IDAT, IM  

REAL(KIND=JPRB) :: Z_PRESB, Z_PRESH, ZECT, ZEPS, ZPRESS, ZSNDENS(12)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! Monthly climatological values to transform snow in cm to kg/m2
DATA  ZSNDENS  /2.22, 2.33, 2.40, 2.78, 3.12, 3.12, &
 &             3.12, 1.43, 1.43, 1.61, 1.82, 2.13/ 

#include "fcttim.func.h"
#include "qabitu.func.h"

!--------------------------------------------------------------------
!  - 1 - Initialisations
!        ---------------

IF (LHOOK) CALL DR_HOOK('CALICO',0,ZHOOK_HANDLE)
DO JO = 1 , JPNVS
  ZLOGP(JO) = LOG( REF_STAT(JO,1) )
ENDDO
DO JO = 1 , JPNVS-1
  ZOUAVE(JO) =  1.0_JPRB / ( ZLOGP(JO) - ZLOGP(JO+1) )
ENDDO

LLSATEM=.FALSE.

!--------------------------------------------------------------------
!  - 2 -  Pour chaque observation traitee
!         -------------------------------

DO JO = 1 , NOBTOT
  IOBTYP = ROBHDR%HDR%OBSTYPE(JO)
  ICDT   = ROBHDR%HDR%CODETYPE(JO)

  IDAT   = ROBHDR%HDR%DATE(JO)
  IM     = NMM(IDAT)
!--------------------------------------------------------------------
!  - 3 -  Recherche du sous-type d'observation
!         ------------------------------------

  IOSTYP = 1
  IF ( IOBTYP == NSYNOP ) THEN
    IF ( ICDT == NSRSCD .OR. ICDT == NATSCD .OR.&
       & ICDT == NSYRCD .OR. ICDT == NRADOH      ) THEN  
      IOSTYP = 1
    ELSEIF ( ICDT == NSHSCD .OR. ICDT == NABSCD .OR.&
       & ICDT == NSHRED .OR. ICDT == NATSHS      ) THEN  
      IOSTYP = 2
    ELSE
      IOSTYP = 2
    ENDIF
  ELSEIF ( IOBTYP == NSATOB ) THEN
    ITPSB = ROBHDR%HDR%INSTRUMENT_TYPE(JO)
    IF ( ITPSB == 60 ) THEN
      IOSTYP = 2
    ELSEIF ( ITPSB == 62 ) THEN
      IOSTYP = 1
    ELSEIF ( ITPSB == 63 ) THEN
      IOSTYP = 4
    ELSEIF ( ITPSB == 68 ) THEN
      IOSTYP = 3
    ELSE
      IOSTYP = 5
    ENDIF
  ELSEIF ( IOBTYP == NSATEM ) THEN
    IF ( ICDT == NSTMCD ) THEN
      LLSATEM = .TRUE.
    ELSE
      LLSATEM = .FALSE.
    ENDIF
  ENDIF

!--------------------------------------------------------------------
!  - 4 -  Pour chaque parametre (wagon) de l'observation
!         ----------------------------------------------

  INBWAG = ROBODY%REPORT_END_ROW(JO)+1-ROBODY%REPORT_START_ROW(JO)

  DO J1 = 1 , INBWAG
    INIVO  = 0
    ZPRESS = 1.0_JPRB

!  - 4.1 -  recherche de l'indice correspondant au parametre traite

    IWAG = ROBODY%REPORT_START_ROW(JO)+(J1-1)
    INOVAR = ROBODY%BODY%VARNO(IWAG)
    IF ( INOVAR == VARNO%Z ) THEN
      IOPARO = 1
    ELSEIF ( INOVAR == VARNO%T .OR.INOVAR == VARNO%T2M      ) THEN
      IOPARO = 2
    ELSEIF ( INOVAR == VARNO%TS ) THEN
      IOPARO = 5
    ELSEIF ( INOVAR == VARNO%U .OR.&
       & INOVAR == VARNO%V .OR.&
       & INOVAR == VARNO%U10M .OR.&
       & INOVAR == VARNO%V10M      ) THEN  
      IOPARO = 3
    ELSEIF ( INOVAR == VARNO%RH .OR.&
       & INOVAR == VARNO%RH2M .OR.&
       & INOVAR == VARNO%RR .OR.&
       !lg         &INOVAR == VARNO%SFALL .OR.&
       & INOVAR == VARNO%RHLAY ) THEN  
      IOPARO = 4
    ELSEIF ( INOVAR == VARNO%DZ ) THEN
      IOPARO = 5
    ELSEIF ( INOVAR == VARNO%SFALL ) THEN
      IOPARO = 6  
    ELSE
      GOTO 440
    ENDIF

!  - 4.2 -  recherche des indices niveaux pression idoines

    IF ( IOBTYP == NAIREP .OR. IOBTYP == NSATOB .OR.&
       & IOBTYP == NTEMP  .OR. IOBTYP == NPILOT      ) THEN  
      ZPRESS = ROBODY%BODY%VERTCO_REFERENCE_1(IWAG)
      INIVO  = 0

      DO JA = JPNVS-1 , 1 , -1
        IF ( ZPRESS > REF_STAT(JA+1,1) ) INIVO = JA
      ENDDO

    ENDIF

!  - 4.3 -  saisie de l'ecart-type d'erreur d'observation

    IF ( LLSATEM ) THEN
      Z_PRESB  = ROBODY%BODY%VERTCO_REFERENCE_2(IWAG)
      Z_PRESH  = ROBODY%BODY%VERTCO_REFERENCE_1(IWAG)
      INDCOU = 0
      ZEPS   = 1.E-5_JPRB

      DO JB = 1 , JPNVS-1
        DO JH = JB+1 , JPNVS
          INDCOU = INDCOU + 1
          ZECT = REF_STAT(JB,1) - REF_STAT(JB+1,1) - ZEPS

          IF ( ABS(Z_PRESB-REF_STAT(JB,1)) < ZECT .AND.&
             & ABS(Z_PRESH-REF_STAT(JH,1)) < ZEPS       ) THEN  
            ROBODY%ERRSTAT%OBS_ERROR(IWAG) = ETEOST(INDCOU)
            GOTO 433
          ENDIF

        ENDDO
      ENDDO

! Pb sur les bornes de la couche
      ROBODY%ERRSTAT%OBS_ERROR(IWAG) = 9999.99_JPRB
      WRITE (NULOUT,*) ' SATEM bizarre  P bas ',Z_PRESB,'   P haut ',Z_PRESH

      433 CONTINUE

      Z_PRESH  = ROBODY%BODY%VERTCO_REFERENCE_1(IWAG)
      IF ( ABS(Z_PRESH-70000._JPRB)  <  1.E-5_JPRB ) THEN
        ROBODY%ERRSTAT%OBS_ERROR(IWAG) = ETEOST(7)
      ELSEIF ( ABS(Z_PRESH-50000._JPRB)  <  1.E-5_JPRB ) THEN
        ROBODY%ERRSTAT%OBS_ERROR(IWAG) = ETEOST(6)
      ELSEIF ( ABS(Z_PRESH-30000._JPRB)  <  1.E-5_JPRB ) THEN
        ROBODY%ERRSTAT%OBS_ERROR(IWAG) = ETEOST(5)
      ELSEIF ( ABS(Z_PRESH-10000._JPRB)  <  1.E-5_JPRB ) THEN
        ROBODY%ERRSTAT%OBS_ERROR(IWAG) = ETEOST(4)
      ELSEIF ( ABS(Z_PRESH- 5000._JPRB)  <  1.E-5_JPRB ) THEN
        ROBODY%ERRSTAT%OBS_ERROR(IWAG) = ETEOST(3)
      ELSEIF ( ABS(Z_PRESH- 3000._JPRB)  <  1.E-5_JPRB ) THEN
        ROBODY%ERRSTAT%OBS_ERROR(IWAG) = ETEOST(2)
      ELSEIF ( ABS(Z_PRESH- 1000._JPRB)  <  1.E-5_JPRB ) THEN
        ROBODY%ERRSTAT%OBS_ERROR(IWAG) = ETEOST(1)
      ELSE
        WRITE (NULOUT,*) ' SATEM bizarre  P bas ',&
         & ROBODY%BODY%VERTCO_REFERENCE_2(IWAG),' P haut ', Z_PRESH  
      ENDIF

    ELSEIF ( IOBTYP == NAIREP .OR. IOBTYP == NSATOB .OR.&
       & IOBTYP == NTEMP  .OR. IOBTYP == NPILOT      ) THEN  

      IF ( INIVO == 0 ) THEN
        ROBODY%ERRSTAT%OBS_ERROR(IWAG)=ECTERO(IOBTYP,IOSTYP,IOPARO,JPNVS)
      ELSE
        ROBODY%ERRSTAT%OBS_ERROR(IWAG)=ZOUAVE(INIVO) *&
         & ( (ZLOGP(INIVO)-LOG(ZPRESS))&
         & * ECTERO(IOBTYP,IOSTYP,IOPARO,INIVO+1)&
         & + (LOG(ZPRESS)-ZLOGP(INIVO+1))&
         & * ECTERO(IOBTYP,IOSTYP,IOPARO,INIVO) )  
      ENDIF

    ELSE
      ROBODY%ERRSTAT%OBS_ERROR(IWAG)=ECTERO(IOBTYP,IOSTYP,IOPARO,1)
    ENDIF

!  - 4.4 -  saisie des ecarts-type d'erreur de representativite
!           et de persistance

    440 CONTINUE

    ROBODY%ERRSTAT%REPRES_ERROR(IWAG) = 0.0_JPRB
    ROBODY%ERRSTAT%PERS_ERROR(IWAG) = 0.0_JPRB

!  - 4.5 -  saisie de l'ecart-type d'erreur d'obs. finale

    ROBODY%ERRSTAT%FINAL_OBS_ERROR(IWAG) = ROBODY%ERRSTAT%OBS_ERROR(IWAG)

!  - 4.6 -  reinitialisation des codes qualite pour CANARI/ALADIN (via LELAM)

    IF ( LELAM .AND. .NOT. LVERAL ) THEN
      IFLG = ROBODY%BODY%DATUM_ANFLAG(IWAG)
      IVAL = 0
      IFLG = KBIT1OU0(IFLG,IVAL,NCQFCO)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQFPC)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQFPI)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQFIN)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQECO)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQEPC)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQEPI)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQEIN)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQKCO)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQKPC)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQKPI)
      IFLG = KBIT1OU0(IFLG,IVAL,NCQKIN)
      IFLG = KBIT1OU0(IFLG,IVAL,NCUPS)
      IFLG = KBIT1OU0(IFLG,IVAL,NCUUVT)
      IFLG = KBIT1OU0(IFLG,IVAL,NCUHU)
      IFLG = KBIT1OU0(IFLG,IVAL,NCUT2M)
      IFLG = KBIT1OU0(IFLG,IVAL,NCUH2M)
      IFLG = KBIT1OU0(IFLG,IVAL,NCUV10)
      IFLG = KBIT1OU0(IFLG,IVAL,NCURR)
      IFLG = KBIT1OU0(IFLG,IVAL,NCUSN)
      IFLG = KBIT1OU0(IFLG,IVAL,NCUSST)
      ROBODY%BODY%DATUM_ANFLAG(IWAG) = IFLG
    ENDIF

!  - 4.7 -  modification PPP pour eviter explosion (valeur manquante --> 1.)

    IF ( ROBODY%BODY%VERTCO_REFERENCE_1(IWAG) > 110000._JPRB .OR.&
       & ROBODY%BODY%VERTCO_REFERENCE_1(IWAG) <= 0.0_JPRB      .OR.&
       & ROBODY%BODY%VERTCO_REFERENCE_1(IWAG) == RMDI       ) THEN  
      ROBODY%BODY%VERTCO_REFERENCE_1(IWAG) = 1.0_JPRB
      IRDFL = ROBODY%BODY%DATUM_RDBFLAG(IWAG)
      IFLG = 1
      IRDFL = KBIT1OU0(IRDFL,IFLG,NDBCVF)
      ROBODY%BODY%DATUM_RDBFLAG(IWAG) = IRDFL
    ENDIF

! id pour PRL pour les donnees de couches

    IF ( INOVAR == VARNO%DZ .OR. INOVAR == VARNO%RHLAY .OR. &
       & INOVAR == VARNO%PWC                                 ) THEN  
      IF ( ROBODY%BODY%VERTCO_REFERENCE_2(IWAG) > 110000._JPRB .OR.&
         & ROBODY%BODY%VERTCO_REFERENCE_2(IWAG) <= 0.0_JPRB      .OR.&
         & ROBODY%BODY%VERTCO_REFERENCE_2(IWAG) == RMDI       ) THEN  
        ROBODY%BODY%VERTCO_REFERENCE_2(IWAG) = 1.0_JPRB
        IRDFL = ROBODY%BODY%DATUM_RDBFLAG(IWAG)
        IFLG = 1
        IRDFL = KBIT1OU0(IRDFL,IFLG,NDBCVF)
        ROBODY%BODY%DATUM_RDBFLAG(IWAG) = IRDFL
      ENDIF
    ENDIF

!  - 4.8 -  initialisation ROBODY%MF_LOG_P_AT_BODY (modifie ulterieurement par HRETR en surface)

    IF ( INOVAR == VARNO%RHLAY ) THEN
      ROBODY%BODY%MF_LOG_P(IWAG) = &
       & LOG( (ROBODY%BODY%VERTCO_REFERENCE_1(IWAG)+ROBODY%BODY%VERTCO_REFERENCE_2(IWAG) * 0.5_JPRB ) )  
    ELSEIF ( INOVAR == VARNO%RAWBT) THEN
      ROBODY%BODY%MF_LOG_P(IWAG) = RMDI
    ELSE
      ROBODY%BODY%MF_LOG_P(IWAG) = LOG(ROBODY%BODY%VERTCO_REFERENCE_1(IWAG))
    ENDIF

!  - 4.9 -  passage de PRL en Log P pour les SATEM

    IF ( INOVAR == VARNO%DZ .OR. INOVAR ==VARNO%PWC ) THEN
      ROBODY%BODY%VERTCO_REFERENCE_2(IWAG) = LOG(ROBODY%BODY%VERTCO_REFERENCE_2(IWAG))
    ENDIF

!  - 4.10 - transformation of snow depth in cm to kg/m2

    IF ( INOVAR == VARNO%SFALL ) THEN
      ROBODY%BODY%OBSVALUE(IWAG) = ROBODY%BODY%OBSVALUE(IWAG) * ZSNDENS(IM)
    ENDIF

!  - 4.11 - fin de la boucle sur les wagons, puis sur les obs.

  ENDDO

ENDDO

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CALICO',1,ZHOOK_HANDLE)


END SUBROUTINE CALICO
