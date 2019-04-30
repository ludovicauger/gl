SUBROUTINE CAAPAR(ROBHDR,ROBODY)
!--------------------------------------------------------------------
!   CAAPAR : Statistiques sur l'utilisation des observations
!   ------   dans l'analyse CANARI  (called by CANACO)

!   auteur : P.Moll  01/93
!--------------------------------------------------------------------

!  modifications :
!  -------------
!   M.Hamrud    01/10/03  CY28 Cleaning
!   D.Puech     03/2019  Cleaning 
!--------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NOBTOTG
USE YOMLUN   , ONLY : NULOUT
USE YOMANCS  , ONLY : RMDI
USE YOMCT0   , ONLY : LELAM
USE VARNO_MODULE, ONLY : NVNUMAX
USE QAKEKI   , ONLY : NFLFINAL
USE QAIMPO   , ONLY : CLNOM, CLTYPO, CLPRE, ZPRESS
USE QANADA   , ONLY : MUTILW
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT) :: ROBHDR,ROBODY

INTEGER(KIND=JPIM) :: ITOT(NVNUMAX,10,16), IACU(NVNUMAX,10,16), IDIS(NVNUMAX,10,16) ! 10//obstype
REAL(KIND=JPRB) ::    ZVARL(NVNUMAX,10,16) 

INTEGER(KIND=JPIM) :: IACUTT, ICQFCO, IDISTT, IFLG, &
 & INOWU, INUT, IPP, ITYP, IVNM, JA, JOBS, JT, JBODY, JVNM

REAL(KIND=JPRB) :: ZINU2, ZMOY, ZMOYT, ZMOYTT, ZPIO, ZVAR, ZVARTTL
CHARACTER(LEN=250) :: CL_FMT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "qabitu.func.h"

!--------------------------------------------------------------------
!  - 1 -  Initialisations diverses
!         ------------------------

IF (LHOOK) CALL DR_HOOK('CAAPAR',0,ZHOOK_HANDLE)

!  Initialisation tableaux locaux de calcul
IDIS    = 0
ITOT    = 0
IACU    = 0
ZVARL   = 0.0_JPRB
IPP     = 0

!--------------------------------------------------------------------
!  - 2 -  Statistiques sur les observations
!         ---------------------------------

ALLOCATE(MUTILW(ROBODY%REPORT_END_ROW(NOBTOTG)))
DO JOBS = 1 , NOBTOTG
  IF ( LELAM .AND. ROBHDR%HDR%TRLAT(JOBS) == RMDI ) CYCLE
  ITYP = ROBHDR%HDR%OBSTYPE(JOBS)

  DO JBODY= ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)
    IVNM  = ROBODY%BODY%VARNO(JBODY)
    ZPIO  = ROBODY%BODY%MF_LOG_P(JBODY)

    IPP=1
    DO WHILE ((IPP < 16) .AND. (ZPIO < ZPRESS(IPP)))
      IPP=IPP+1
    ENDDO

    INOWU  = ROBODY%BODY%ENTRYNO(JBODY)
    INUT   = MUTILW(INOWU)
    IFLG   = ROBODY%BODY%DATUM_ANFLAG(JBODY)
    ICQFCO = KBITLU(IFLG,NFLFINAL+1,1)

    ITOT(IVNM,ITYP,IPP) = ITOT(IVNM,ITYP,IPP) + 1

    IF ( ICQFCO == 1 ) THEN
      IACU(IVNM,ITYP,IPP) = IACU(IVNM,ITYP,IPP) + INUT
      IDIS(IVNM,ITYP,IPP) = IDIS(IVNM,ITYP,IPP) + 1
      ZINU2                = REAL(INUT,JPRB)**2
      ZVARL(IVNM,ITYP,IPP) = ZVARL(IVNM,ITYP,IPP) + ZINU2
    ENDIF

  ENDDO

ENDDO

!--------------------------------------------------------------------
!  - 2 -  Impressions des diagnostics
!         ---------------------------

CL_FMT="(//,5x,'********************************************************************', &
        & /,5x,'* Impression des diagnostics d''utilisation numerique (s/p CAAPAR) *', &
        & /,5x,'********************************************************************',//)"
WRITE (NULOUT,CL_FMT)
IDISTT=SUM(IDIS(:,:,:))
IF ( IDISTT > 0 ) THEN
  IACUTT=SUM(IACU(:,:,:))
  ZMOYTT = REAL(IACUTT,JPRB)/REAL(IDISTT,JPRB)
  ZVARTTL=SUM(ZVARL(:,:,:))
  ZVAR = ZVARTTL/REAL(IDISTT,JPRB) - ZMOYTT**2
  WRITE (NULOUT,"(' tous messages confondus        :    ',&
    & I12,3X,I7,2X,I7,3X,F10.2,3X,F10.2)") &
    & IACUTT,IDISTT,SUM(ITOT(:,:,:)),ZMOYTT,SQRT(ZVAR) ! pas de test sur SQRT ???

  DO JT = 1,10  ! obstype
    IDISTT=SUM(IDIS(:,JT,:))
    IF ( IDISTT == 0 ) CYCLE
    CL_FMT="(//,'    Type d''observations : ',A13,/,&
      & '    -------------------              ',&
      & '  util. total  autorises  total     moy.     ec.-type')  "
    WRITE (NULOUT,CL_FMT) CLTYPO(JT)
    IACUTT=SUM(IACU(:,JT,:))
    ZMOYTT = REAL(IACUTT,JPRB)/REAL(IDISTT,JPRB)
    ZVAR = SUM(ZVARL(:,JT,:))/REAL(IDISTT,JPRB) - ZMOYTT**2
    WRITE (NULOUT,"(' tous parametres confondus      :    ',&
      & I12,3X,I7,2X,I7,3X,F10.2,3X,F10.2)") &
      & IACUTT,IDISTT,SUM(ITOT(:,JT,:)),ZMOYTT,SQRT(ZVAR) ! pas de test sur SQRT ???
    DO JVNM = 1,NVNUMAX
      IDISTT=SUM(IDIS(JVNM,JT,:))
      IF ( IDISTT == 0 ) CYCLE
      IACUTT=SUM(IACU(JVNM,JT,:))
      ZMOYT = REAL(IACUTT,JPRB)/REAL(IDISTT,JPRB)
      ZVAR = SUM(ZVARL(JVNM,JT,:))/REAL(IDISTT,JPRB) - ZMOYT**2
       
      WRITE (NULOUT,"(A34,3X,I12,3X,I7,2X,I7,3X,F10.2,3X,F14.2)") &
       & CLNOM(JVNM),IACUTT,IDISTT,SUM(ITOT(JVNM,JT,:)),&
       & ZMOYT,SQRT(ZVAR)  ! pas de test sur SQRT ???

      DO JA = 1,16
        IF ( IDIS(JVNM,JT,JA) == 0 ) CYCLE
        ZMOY = REAL(IACU(JVNM,JT,JA),JPRB)/REAL(IDIS(JVNM,JT,JA),JPRB)
        ZVAR = ZVARL(JVNM,JT,JA)/REAL(IDIS(JVNM,JT,JA),JPRB) - ZMOY**2
        WRITE (NULOUT,"(A34,3X,I12,3X,I7,2X,I7,3X,F10.2,3X,F14.2)") &
         & CLPRE(JA),IACU(JVNM,JT,JA),IDIS(JVNM,JT,JA),&
         & ITOT(JVNM,JT,JA),ZMOY,SQRT(ZVAR)   ! pas de test sur SQRT ???
      ENDDO

    ENDDO

  ENDDO
ENDIF
DEALLOCATE(MUTILW)

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAAPAR',1,ZHOOK_HANDLE)

END SUBROUTINE CAAPAR
