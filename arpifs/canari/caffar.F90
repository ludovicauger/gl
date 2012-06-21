SUBROUTINE CAFFAR
!---------------------------------------------------------------------------
!  DK CAFFAR : initialisation  de la fonction de transfert des fonctions
!  ---------   de structures sur la sphere transformee et de la pression 
!              d'utilisation des parametres en Log P (NCMRBPIO)
!---------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM    ,LRPLANE  ,LMESSP   ,NPROC
USE YOMDIMO  , ONLY : NOBTOT
USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,&
            &NCMBRIL  ,NCMTLA
USE YOMCMBDY , ONLY : NCMVNM   ,NCMRDFL  ,NCMFLG   ,NCMPPP   ,&
            &NCMPRL   ,NCMRBPIO
USE YOMVNMB  , ONLY : NVNUMB
USE YOMGEM   , ONLY : RSTRET   ,RC2P1    ,RC2M1
USE YOMANCS  , ONLY : RMDI
USE YOMLUN   , ONLY : NULOUT
USE QALORI   , ONLY : QCAOBS   ,RCALPH
USE QAKEKI   , ONLY : NDBCVF   ,NCQFCO   ,NCQFPC   ,NCQFPI   ,&
            &NCQFIN   ,NCQECO   ,NCQEPC   ,NCQEPI   ,NCQEIN   ,&
            &NCQKCO   ,NCQKPC   ,NCQKPI   ,NCQKIN   ,NCUPS    ,&
            &NCUUVT   ,NCUHU    ,NCUT2M   ,NCUH2M   ,NCUV10   ,&
            &NCURR    ,NCUSST

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADO, ICMBLN, ICMHLN, IFLAG, IFLG, ILFW,&
             &ILRIW, IRDFL, IRLN, IVAL, IVNM, JOBS, JW

!     LOCAL REAL SCALARS
REAL_B :: ZGM, ZMUDEN, ZRMU, ZUS2C


#include "fcobs.h"
#include "qabitu.h"

ZUS2C = _ZERO_
IF ( .NOT. LRPLANE ) ZUS2C = _ONE_ / (_TWO_*RSTRET)

!---------------------------------------------------------------------------
!  - 1 -  Boucle sur les differentes observations
!         ---------------------------------------

!  Dans le cas du distribue avec plusieurs processeurs, il faut
!  redimensionner QCAOBS pour prendre en compte les obs du halo
!  qui ont ete rajoutees

! augmentation de NOBTOT
IF (LMESSP.AND.(NPROC > 1)) THEN
  IF (ALLOCATED(QCAOBS)) DEALLOCATE(QCAOBS)
  WRITE (NULOUT,*) '  '
  ALLOCATE(QCAOBS(2,NOBTOT))
  WRITE(NULOUT,9990) 'QCAOBS    ', SIZE(QCAOBS), SHAPE(QCAOBS)
ENDIF

DO JOBS = 1 , NOBTOT
  IADO   = MOBPNT(JOBS)
  IRLN   = INTREA(ROBSAR(IADO+NCMRLN))
  ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
  ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
  ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
  ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))

  IF ( LELAM ) THEN
    ZGM = 3.5_JPRB
  ELSE
    ZRMU   = SIN(ROBSAR(IADO+NCMTLA))
    ZMUDEN = RC2P1 + ZRMU * RC2M1
    ZGM    = ZMUDEN * ZUS2C
  ENDIF

  QCAOBS(1,JOBS) = EXP( RCALPH * (_ONE_/ZGM - ZGM) )
  QCAOBS(2,JOBS) = _ONE_ / SQRT(QCAOBS(1,JOBS))

!---------------------------------------------------------------------------
!  - 2 -  Boucle sur les wagons
!         ---------------------

  DO JW = IADO+ICMHLN , IADO+IRLN-1 , ICMBLN

! reinitialisation des codes qualite pour CANARI/ALADIN (via LELAM)

    IF ( LELAM ) THEN
      IFLG = INTREA(ROBSAR(JW+NCMFLG))
      IVAL = 0
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQFCO)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQFPC)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQFPI)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQFIN)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQECO)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQEPC)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQEPI)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQEIN)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQKCO)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQKPC)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQKPI)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCQKIN)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCUPS)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCUUVT)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCUHU)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCUT2M)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCUH2M)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCUV10)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCURR)
      IFLG  = KBIT1OU0(IFLG,IVAL,NCUSST)
      ROBSAR(JW+NCMFLG) = REAINT(IFLG)
    ENDIF

! modification PPP pour eviter explosion (valeur manquante substituee par 1.)

    IF ( ROBSAR(JW+NCMPPP) > 110000._JPRB .OR.&
        &ROBSAR(JW+NCMPPP) <= _ZERO_      .OR.&
        &ROBSAR(JW+NCMPPP) == RMDI       ) THEN
      ROBSAR(JW+NCMPPP) = _ONE_
      IRDFL   = INTREA(ROBSAR(JW+NCMRDFL))
      IFLAG   = 1
      IRDFL   = KBIT1OU0(IRDFL,IFLAG,NDBCVF)
      ROBSAR(JW+NCMRDFL) = REAINT(IRDFL)
    ENDIF

! id pour PRL pour les donnees de couches (epaisseur, humidite de couche, PWC)

    IVNM = INTREA(ROBSAR(JW+NCMVNM))

    IF ( IVNM == NVNUMB(4) .OR. IVNM == NVNUMB(58)&
                         & .OR. IVNM == NVNUMB(6) ) THEN
     IF( ROBSAR(JW+NCMPRL) > 110000._JPRB .OR.&
        &ROBSAR(JW+NCMPRL) <= _ZERO_      .OR.&
        &ROBSAR(JW+NCMPRL) == RMDI       ) THEN
      ROBSAR(JW+NCMPRL) = _ONE_
      IRDFL   = INTREA(ROBSAR(JW+NCMRDFL))
      IFLAG   = 1
      IRDFL   = KBIT1OU0(IRDFL,IFLAG,NDBCVF)
      ROBSAR(JW+NCMRDFL) = REAINT(IRDFL)
     ENDIF
    ENDIF

! initialisation NCMRBPIO
! NCMRBPIO sera modifie par SURFACEO ou UPPERAIR si APACHE via MOPRCLS

    IF ( IVNM == NVNUMB(58) ) THEN
      ROBSAR(JW+ILFW+ILRIW+NCMRBPIO) =&
       &LOG( (ROBSAR(JW+NCMPPP)+ROBSAR(JW+NCMPRL)) * _HALF_ )
    ELSEIF (IVNM == NVNUMB(50)) THEN
      ROBSAR(JW+ILFW+ILRIW+NCMRBPIO)=RMDI
    ELSE
      ROBSAR(JW+ILFW+ILRIW+NCMRBPIO)=LOG(ROBSAR(JW+NCMPPP))
    ENDIF

! passage de PRL en Log P pour les SATEM
! PRL sera emplace par Pguess par SURFACEO ou UPPERAIR

    IF ( IVNM == NVNUMB(4) .OR. IVNM == NVNUMB(6) ) THEN
      ROBSAR(JW+NCMPRL) = LOG(ROBSAR(JW+NCMPRL))
    ENDIF
  ENDDO

ENDDO

!-----------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE CAFFAR
