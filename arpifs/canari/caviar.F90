SUBROUTINE CAVIAR
!-----------------------------------------------------------------------
!   CAVIAR : Statistiques sur l'utilisation des observations
!   ------   dans l'analyse CANARI  (called by CANACO)

!   auteur : P.Moll 01/92
!-----------------------------------------------------------------------

!  Modifications :
!  ------------- 
!   O.Spaniel   04/03 : cleaning-a same named entity from modules
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NOBTOTG
USE YOMLUN   , ONLY : NULOUT
USE YOMDB
USE YOMCT0   , ONLY : LELAM
USE YOMANCS  , ONLY : RMDI     ,RDEGREES
USE VARNO_MODULE, ONLY : NVNUMAX
USE QAKEKI   , ONLY : NCQFCO   ,NCUPS    ,NCUUVT   ,NCUHU    ,NCUSN    ,&
 & NCUT2M   ,NCUH2M   ,NCUV10   ,NCURR    ,NCUSST  
USE QAIMPO    ,ONLY : CLNOM, CLTYPO, CLPRE, CLZON, ZPRESS

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IUTILT(9)
INTEGER(KIND=JPIM) :: IUTI(NVNUMAX,10,16,5),ITOT(NVNUMAX,10,16,5),IDIS(NVNUMAX,10,16,5) ! 10 // obstype

INTEGER(KIND=JPIM) :: ICQFCO, ICQUTIL, IDISTT, ITOTTT, IFLG, ILA,&
 & IPP, ITYP, IUTITT, IVNM, JA, JVNM, JOBS, JT, JBODY, JZ  
CHARACTER(LEN=200) :: CL_FMT

REAL(KIND=JPRB) :: ZLAT, ZPCTD, ZPCTU, ZPIO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "qabitu.func.h"
#include "openmp_obs.h"

!-----------------------------------------------------------------------
!  - 1 -  Initialisations diverses
!         ------------------------

IF (LHOOK) CALL DR_HOOK('CAVIAR',0,ZHOOK_HANDLE)

IDISTT   = 0
IUTITT   = 0
IDIS     = 0
ITOT     = 0
IUTI     = 0

!-----------------------------------------------------------------------
!  - 2 -  Statistiques sur les observations
!         ---------------------------------

DO JOBS = 1 , NOBTOTG
  IF ( LELAM .AND. ROBHDR(JOBS,MDBTLA) == RMDI ) CYCLE
  ITYP = ROBHDR(JOBS,MDBOTP)
  ZLAT = ROBHDR(JOBS,MDBLAT)*RDEGREES
  ILA  = 1
  IF ( ZLAT <=  60._JPRB .AND. ZLAT >  20._JPRB ) ILA = 2
  IF ( ZLAT <=  20._JPRB .AND. ZLAT > -20._JPRB ) ILA = 3
  IF ( ZLAT <= -20._JPRB .AND. ZLAT > -60._JPRB ) ILA = 4
  IF ( ZLAT <= -60._JPRB                        ) ILA = 5

  DO JBODY = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1
    IVNM  = ROBODY(JBODY,MDBVNM)
    ZPIO  = ROBODY(JBODY,MDBRBPIO)

    IFLG      = ROBODY(JBODY,MDBFLG)
    IUTILT(1) = KBITLU(IFLG,NCUPS,1)
    IUTILT(2) = KBITLU(IFLG,NCUUVT,1)
    IUTILT(3) = KBITLU(IFLG,NCUHU,1)
    IUTILT(4) = KBITLU(IFLG,NCUT2M,1)
    IUTILT(5) = KBITLU(IFLG,NCUH2M,1)
    IUTILT(6) = KBITLU(IFLG,NCUV10,1)
    IUTILT(7) = KBITLU(IFLG,NCUSST,1)
    IUTILT(8) = KBITLU(IFLG,NCURR,1)
    IUTILT(9) = KBITLU(IFLG,NCUSN,1)
    ICQUTIL   = MAX(IUTILT(1),IUTILT(2),IUTILT(3),IUTILT(4),&
     & IUTILT(5),IUTILT(6),IUTILT(7),IUTILT(8),IUTILT(9))  
    ICQFCO    = KBITLU(IFLG,NCQFCO,1)

    IPP=1
    DO WHILE (IPP < 16)
      IF (ZPIO >= ZPRESS(IPP)) EXIT
      IPP=IPP+1
    ENDDO

    ITOT(IVNM,ITYP,IPP,ILA) = ITOT(IVNM,ITYP,IPP,ILA) + 1

    IF ( ICQFCO == 1 ) THEN
      IDIS(IVNM,ITYP,IPP,ILA) = IDIS(IVNM,ITYP,IPP,ILA)+1
    ENDIF

    IF ( ICQUTIL == 1 ) THEN
      IUTI(IVNM,ITYP,IPP,ILA) = IUTI(IVNM,ITYP,IPP,ILA)+1
    ENDIF

  ENDDO

ENDDO

!--------------------------------------------------------------------
!  - 2 -  Impressions des diagnostics
!         ---------------------------

WRITE(NULOUT,"(//,5x,'************************************************************************')")
WRITE(NULOUT,"(5x,'*  Impression des diagnostics d''utilisation pour CANARI  (s/p CAVIAR)  *')")
WRITE(NULOUT,"(5x,'************************************************************************')")
WRITE(NULOUT,"(/,5x,'Analyse complete                            nombre de parametres')")
WRITE(NULOUT,"('    ==================                utilises    controles corrects  presents',/)")


IDISTT=SUM(IDIS(:,:,:,:))
IF ( IDISTT > 0 ) THEN     

  IUTITT=SUM(IUTI(:,:,:,:))
  ITOTTT=SUM(ITOT(:,:,:,:))
  ZPCTU = 100._JPRB * REAL(IUTITT,JPRB) / REAL(IDISTT,JPRB)
  ZPCTD = 100._JPRB * REAL(IDISTT,JPRB) / REAL(ITOTTT,JPRB)
  WRITE (NULOUT,"(' tous messages confondus        :',I6,' (',F5.1,' %)',&
    & 2X,I6,' (',F5.1,' %)',3X,I6)") IUTITT,ZPCTU,IDISTT,ZPCTD,ITOTTT

  DO JT = 1 , 10 ! obstype
    IDISTT=SUM(IDIS(:,JT,:,:))
    IF ( IDISTT == 0 ) CYCLE
    IUTITT=SUM(IUTI(:,JT,:,:))
    ITOTTT=SUM(ITOT(:,JT,:,:))
    ZPCTU = 100._JPRB * REAL(IUTITT,JPRB) / REAL(IDISTT,JPRB)
    ZPCTD = 100._JPRB * REAL(IDISTT,JPRB) / REAL(ITOTTT,JPRB)
    CL_FMT="(//,'    Type d''observations : ',A13,'          nombre',&
      & ' de parametres',/,'    -------------------           ',&
      & '    utilises    controles corrects  presents',/)"
    WRITE (NULOUT,CL_FMT) CLTYPO(JT)
    WRITE (NULOUT,"(' tous parametres confondus      : ',I5,' (',F5.1,' %)',&
      & 3X,I5,' (',F5.1,' %)',4X,I5,/)") IUTITT,ZPCTU,IDISTT,ZPCTD,ITOTTT

    DO JVNM = 1 , NVNUMAX
      IDISTT=SUM(IDIS(JVNM,JT,:,:))
      IF ( IDISTT == 0 ) CYCLE
      IUTITT=SUM(IUTI(JVNM,JT,:,:))
      ITOTTT=SUM(ITOT(JVNM,JT,:,:))
      ZPCTU = 100._JPRB * REAL(IUTITT,JPRB) / REAL(IDISTT,JPRB)
      ZPCTD = 100._JPRB * REAL(IDISTT,JPRB) / REAL(ITOTTT,JPRB)
      WRITE (NULOUT,"(A34,I5,' (',F5.1,' %)',3X,I5,' (',F5.1,' %)',4X,I5)") &
         & CLNOM(JVNM),IUTITT,ZPCTU,IDISTT,ZPCTD,ITOTTT  

      DO JA = 1 , 16
        IDISTT=SUM(IDIS(JVNM,JT,JA,:))
        IF ( IDISTT == 0 ) CYCLE
        IUTITT=SUM(IUTI(JVNM,JT,JA,:))
        ITOTTT=SUM(ITOT(JVNM,JT,JA,:))
        ZPCTU = 100._JPRB * REAL(IUTITT,JPRB) /  REAL(IDISTT,JPRB)  
        ZPCTD = 100._JPRB * REAL(IDISTT,JPRB) /  REAL(ITOTTT,JPRB)  
        WRITE (NULOUT,"(A34,I5,' (',F5.1,' %)',3X,I5,' (',F5.1,' %)',4X,I5)") &
          & CLPRE(JA),IUTITT,ZPCTU,IDISTT,ZPCTD,ITOTTT  

        DO JZ = 1 , 5
          IF ( IDIS(JVNM,JT,JA,JZ) == 0 ) CYCLE
          ZPCTU = 100._JPRB * REAL(IUTI(JVNM,JT,JA,JZ),JPRB) /&
           & REAL(IDIS(JVNM,JT,JA,JZ),JPRB)  
          ZPCTD = 100._JPRB * REAL(IDIS(JVNM,JT,JA,JZ),JPRB) /&
           & REAL(ITOT(JVNM,JT,JA,JZ),JPRB)  
          WRITE (NULOUT,"(A34,I5,' (',F5.1,' %)',3X,I5,' (',F5.1,' %)',4X,I5)") &
           & CLZON(JZ),IUTI(JVNM,JT,JA,JZ),ZPCTU,&
           & IDIS(JVNM,JT,JA,JZ),ZPCTD,&
           & ITOT(JVNM,JT,JA,JZ)  
        ENDDO

      ENDDO ! JA

    ENDDO ! JVNM

  ENDDO ! JT

ENDIF ! ( IDISTT == 0 )

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAVIAR',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CAVIAR
