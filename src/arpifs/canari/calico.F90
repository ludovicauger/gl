SUBROUTINE CALICO(YDODB)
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
!   D.Puech     03/2019  Cleaning and new odb calls
!--------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LELAM
USE QAPASS   , ONLY : JPNVS
USE YOMDIMO  , ONLY : NOBTOT
USE YOMANCS  , ONLY : RMDI
USE QAETEO   , ONLY : ECTERO, JPEOTO  
USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSHSCD   ,NRADOH   ,&
<<<<<<< HEAD
 & NABSCD   ,NSHRED   ,NATSHS   ,NSYRCD   ,NAIREP   ,&
 & NBSSCD   ,&
 & NSATOB   ,NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD  
USE YOMLUN   , ONLY : NULOUT
USE QAKEKI   , ONLY : NDBCVF   ,NCQFCO   ,NCQFPC   ,NCQFPI   ,&
 & NCQFIN   ,NCQECO   ,NCQEPC   ,NCQEPI   ,NCQEIN   ,&
 & NCQKCO   ,NCQKPC   ,NCQKPI   ,NCQKIN   ,NCUPS    ,&
 & NCUUVT   ,NCUHU    ,NCUT2M   ,NCUH2M   ,NCUV10   ,&
 & NCURR    ,NCUSN    ,NCUSST  
USE VARNO_MODULE, ONLY : VARNO
=======
 & NABSCD   ,NSHRED   ,NATSHS   ,NSYRCD, NDRIBU  
USE YOMLUN   , ONLY : NULOUT, NULNAM, NULERR
USE QAKEKI   , ONLY : NDBCVF, NFLFINAL, NFLFG, NFLDEPAR, NFLCAN   
USE VARNO_MODULE, ONLY : VARNO, NVNUMAX
>>>>>>> mf-CY46T1_bf.02
USE QACTEX   , ONLY : LVERAL
USE YOMCST   , ONLY : RG
USE PARDIMO  , ONLY : JPNOTP
USE YOMMP0   , ONLY : MYPROC   ,NPROC,  NPRCIDS
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

IMPLICIT NONE

CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object
TYPE(IFS_DBASE_VIEW)      :: ROBHDR, ROBODY
TYPE(LL)              :: WHERE_CONDS

INTEGER(KIND=JPIM) :: ICDT, IVNM, IOBTYP, IOSTYP, JOBS, IRDFL, IFLG, JBODY, IDAT, IM  
INTEGER(KIND=JPIM) :: IRET, IRETB, JVARNO
INTEGER(KIND=JPIM) :: JROC, IERR, JOBSTYP, JJ, JP
REAL(KIND=JPRB) :: ZBUFS(NVNUMAX),ZBUFR(NVNUMAX),ZWECTERO(JPNOTP,JPEOTO,NVNUMAX,JPNVS)

REAL(KIND=JPRB) :: ZSNDENS(12)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! Monthly climatological values to transform snow in cm to kg/m2
DATA  ZSNDENS  /2.22, 2.33, 2.40, 2.78, 3.12, 3.12, &
 &             3.12, 1.43, 1.43, 1.61, 1.82, 2.13/ 

#include "fcttim.func.h"
#include "qabitu.func.h"
#include "qastat.func.h"
#include "posnam.intfb.h"
#include "nacieteo.nam.h"
#include "abortdb.intfb.h"

!--------------------------------------------------------------------
!  - 1 - Initialisations
!        ---------------

IF (LHOOK) CALL DR_HOOK('CALICO',0,ZHOOK_HANDLE)

!===== cabiyo =============================
!  1 = geopotentiel
!  2 = temperature
!  3 = composante du vent
!  4 = humidite relative
!  5 = SST
!  6 = quantite de neige
ECTERO = RMDI !9999.99_JPRB

ECTERO(NSYNOP,1,VARNO%SFALL,1) = 5.0_JPRB
ECTERO(NSYNOP,2,VARNO%U,1) = 3.0_JPRB
ECTERO(NSYNOP,2,VARNO%V,1) = 3.0_JPRB
ECTERO(NSYNOP,2,VARNO%U10M,1) = 3.0_JPRB
ECTERO(NSYNOP,2,VARNO%V10M,1) = 3.0_JPRB
ECTERO(NDRIBU,1,VARNO%Z,1) = 8.0_JPRB * RG
ECTERO(NDRIBU,1,VARNO%U,1) = 3.0_JPRB
ECTERO(NDRIBU,1,VARNO%V,1) = 3.0_JPRB
ECTERO(NDRIBU,1,VARNO%U10M,1) = 3.0_JPRB
ECTERO(NDRIBU,1,VARNO%V10M,1) = 3.0_JPRB
! cas special cf ROBODY(-,MDBOER) ECTERO(NSYNOP,2,VARNO%SFALL,1) = RMDI

WRITE(NULOUT,*) ' lecture namelist NACIETEO : tableau ECTERO '
CALL POSNAM(NULNAM,'NACIETEO')
READ(NULNAM,NACIETEO)
ZWECTERO=ECTERO

!==========================================

IRET = YDODB%SELECT('calico_robhdr',  ROBHDR,  PARAMS_LL=WHERE_CONDS)
IRETB = YDODB%SELECT('calico_robody',  ROBODY,  PARAMS_LL=WHERE_CONDS)
CALL ROBHDR%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_REPORT_INDICES()

IF (IRET > 0) THEN

  IF (IRET/=NOBTOT) THEN
    WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
    WRITE(NULERR,*)'  Expecting IOBTOT=',NOBTOT,', but got =',IRET
    CALL ABORTDB('CALICO','INCONSISTENCIES FROM GETDB',IRET)
  ENDIF

!--------------------------------------------------------------------
!  - 2 -  Pour chaque observation traitee
!         -------------------------------

  DO JOBS = 1 , NOBTOT
    IOBTYP = ROBHDR%HDR%OBSTYPE(JOBS)
    ICDT   = ROBHDR%HDR%CODETYPE(JOBS)

    IDAT   = ROBHDR%HDR%DATE(JOBS)
    IM     = NMM(IDAT)
!--------------------------------------------------------------------
!  - 3 -  Recherche du sous-type d'observation
!         ------------------------------------

<<<<<<< HEAD
  IOSTYP = 1
  IF ( IOBTYP == NSYNOP ) THEN
    IF ( ICDT == NSRSCD .OR. ICDT == NATSCD .OR.&
       & ICDT == NSYRCD .OR. ICDT == NRADOH      ) THEN  
      IOSTYP = 1
    ELSEIF ( ICDT == NSHSCD .OR. ICDT == NABSCD .OR.&
       & ICDT == NBSSCD .OR.&
       & ICDT == NSHRED .OR. ICDT == NATSHS      ) THEN  
      IOSTYP = 2
    ELSE
      IOSTYP = 2
    ENDIF
  ELSEIF ( IOBTYP == NSATOB ) THEN
    ITPSB = ROBHDR(JO,MDB_INSTTYPE_AT_HDR)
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
=======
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
>>>>>>> mf-CY46T1_bf.02
    ENDIF

!--------------------------------------------------------------------
!  - 4 -  Pour chaque parametre (wagon) de l'observation
!         ----------------------------------------------

    DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS) 

      IVNM = INT(ROBODY%BODY%VARNO(JBODY))

      DO JP = 1, JPNVS ! generalisation
        IF (ECTERO(IOBTYP,IOSTYP,IVNM,JP) /= RMDI) &
          & ROBODY%ERRSTAT%OBS_ERROR(JBODY)=ECTERO(IOBTYP,IOSTYP,IVNM,JP)
        IF ((IVNM /= VARNO%Q).AND.(ZWECTERO(IOBTYP,IOSTYP,IVNM,JP)==RMDI)) &
          & ZWECTERO(IOBTYP,IOSTYP,IVNM,JP) = ROBODY%ERRSTAT%OBS_ERROR(JBODY) ! cf bator
      ENDDO
      if ((IOBTYP==1).and.(IOSTYP==2).and.(IVNM==VARNO%SFALL)) ROBODY%ERRSTAT%OBS_ERROR(JBODY)=9999.99_JPRB ! cas special test

      ROBODY%ERRSTAT%REPRES_ERROR(JBODY) = 0.0_JPRB
      ROBODY%ERRSTAT%PERS_ERROR(JBODY) = 0.0_JPRB

!  - 4.5 -  saisie de l'ecart-type d'erreur d'obs. finale

      ROBODY%ERRSTAT%FINAL_OBS_ERROR(JBODY) = ROBODY%ERRSTAT%OBS_ERROR(JBODY)

!  - 4.6 -  reinitialisation des codes qualite pour CANARI/ALADIN (via LELAM)

      IF ( LELAM .AND. .NOT. LVERAL ) THEN
        IFLG = ROBODY%BODY%DATUM_ANFLAG(JBODY)
        CALL MVBITS(0,0,4,IFLG,NFLFINAL)  ! remise à zéro flag final
        CALL MVBITS(0,0,4,IFLG,NFLFG)  ! remise à zéro flag fg   
        CALL MVBITS(0,0,4,IFLG,NFLDEPAR)  ! remise à zéro flag fg   
        IFLG = KBIT1OU0(IFLG,0,NFLCAN) ! remise à zéro flag canari
        ROBODY%BODY%DATUM_ANFLAG(JBODY) = IFLG
      ENDIF

!  - 4.7 -  modification PPP pour eviter explosion (valeur manquante --> 1.)

      IF ( ROBODY%BODY%VERTCO_REFERENCE_1(JBODY) > 110000._JPRB .OR.&
         & ROBODY%BODY%VERTCO_REFERENCE_1(JBODY) <= 0.0_JPRB      .OR.&
         & ROBODY%BODY%VERTCO_REFERENCE_1(JBODY) == RMDI       ) THEN  
        ROBODY%BODY%VERTCO_REFERENCE_1(JBODY) = 1.0_JPRB
        IRDFL = ROBODY%BODY%DATUM_RDBFLAG(JBODY)
        IRDFL = KBIT1OU0(IRDFL,1,NDBCVF)
        ROBODY%BODY%DATUM_RDBFLAG(JBODY) = IRDFL
      ENDIF

! id pour PRL pour les donnees de couches

      IF ( IVNM == VARNO%DZ .OR. IVNM == VARNO%RHLAY .OR. &
         & IVNM == VARNO%PWC                                 ) THEN  
        IF ( ROBODY%BODY%VERTCO_REFERENCE_2(JBODY) > 110000._JPRB .OR.&
           & ROBODY%BODY%VERTCO_REFERENCE_2(JBODY) <= 0.0_JPRB      .OR.&
           & ROBODY%BODY%VERTCO_REFERENCE_2(JBODY) == RMDI       ) THEN  
          ROBODY%BODY%VERTCO_REFERENCE_2(JBODY) = 1.0_JPRB
          IRDFL = ROBODY%BODY%DATUM_RDBFLAG(JBODY)
          IRDFL = KBIT1OU0(IRDFL,1,NDBCVF)
          ROBODY%BODY%DATUM_RDBFLAG(JBODY) = IRDFL
        ENDIF
      ENDIF

!  - 4.8 -  initialisation MDBRBPIO (modifie ulterieurement par HRETR en surface)
!             pour varno=58,39,41,42,124,125,92

      IF ( IVNM == VARNO%RHLAY ) THEN
        ROBODY%BODY%MF_LOG_P(JBODY) = &
         & LOG( (ROBODY%BODY%VERTCO_REFERENCE_1(JBODY)+ROBODY%BODY%VERTCO_REFERENCE_2(JBODY) * 0.5_JPRB ) )  
      ELSEIF ( IVNM == VARNO%RAWBT) THEN
        ROBODY%BODY%MF_LOG_P(JBODY) = RMDI
      ELSE
        IF (ROBODY%BODY%VERTCO_REFERENCE_1(JBODY) > 0.) ROBODY%BODY%MF_LOG_P(JBODY) = LOG(ROBODY%BODY%VERTCO_REFERENCE_1(JBODY))
      ENDIF

!  - 4.9 -  passage de PRL en Log P pour les SATEM

      IF ( IVNM == VARNO%DZ .OR. IVNM ==VARNO%PWC ) THEN
        ROBODY%BODY%VERTCO_REFERENCE_2(JBODY) = LOG(ROBODY%BODY%VERTCO_REFERENCE_2(JBODY))
      ENDIF

!  - 4.10 - transformation of snow depth in cm to kg/m2

      IF ( IVNM == VARNO%SFALL ) THEN
        ROBODY%BODY%OBSVALUE(JBODY) = ROBODY%BODY%OBSVALUE(JBODY) * ZSNDENS(IM)
      ENDIF

    ENDDO !  - 4.11 - fin de la boucle sur les wagons

  ENDDO !fin de la boucle sur les obs.

ENDIF ! iret > 0

IRET = YDODB%PUT(ROBHDR)
IRET = YDODB%PUT(ROBODY)

DO JOBSTYP=1, JPNOTP
  DO JJ = 1, JPEOTO
    DO JP = 1, JPNVS
      IF (MYPROC /= 1) THEN ! envoi resultat local au processeur 1 (KDEST)
        ZBUFS(:) = ZWECTERO(JOBSTYP,JJ,:,JP)
        CALL MPL_SEND(ZBUFS,KDEST=NPRCIDS(1),KTAG=MYPROC,CDSTRING='CALICO',KERROR=IERR)
        IF (IERR < 0) CALL ABOR1(' CALICO pb envoi ECTER0')
      ELSE ! regroupement resultat 
        DO JROC = 2 , NPROC
          CALL MPL_RECV(ZBUFR(:),KSOURCE=NPRCIDS(JROC),KTAG=JROC,CDSTRING='CALICO')
          DO JVARNO = 1, NVNUMAX
            IF (ZWECTERO(JOBSTYP,JJ,JVARNO,JP) == RMDI) &
              & ZWECTERO(JOBSTYP,JJ,JVARNO,JP)=ZBUFR(JVARNO)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ENDDO
ENDDO
ECTERO=ZWECTERO

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CALICO',1,ZHOOK_HANDLE)

END SUBROUTINE CALICO
