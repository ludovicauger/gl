! Oct-2012 P. Marguinaud 64b LFI
#include "lfisuffix.h"
! Jan-2011 P. Marguinaud Thread-safe LFI
SUBROUTINE LFILCC_MT_BB                               &
&                     (LFI, KREP, KNUMER, KREC, CDTAB,  &
&                      KNBLEC, KFACTM, KRETIN )
USE LFIMOD, ONLY : LFICOM
USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
#ifdef USE_SAMIO
USE SAMIO_MOD
#endif
USE LFI_PRECISION
IMPLICIT NONE
!****
!        Sous-programme charge des Lectures de Chaines de Caracteres
!     du logiciel LFI (articles d'index "noms").
!**
!     Arguments: KREP   (Sortie) ==> Code-reponse ( zero si OK; code-
!                                    reponse du "READ" FORTRAN sinon);
!                KNUMER (Entree) ==> NUMERo d'unite logique FORTRAN;
!                KREC   (Entree) ==> Numero d'enregistrement a lire;
!                KTAB   (Sortie) ==> Zone a lire, de Longueur
!                                    LFI%JPLARD*KFACTM *mots*;
!                KNBLEC (Entree) ==> Compteur de LECtures sur l'unite;
!                       +Sortie)
!                KFACTM (Entree) ==> FACteur Multiplicatif LFI de
!                                    l'unite logique;
!                KRETIN (Sortie) ==> Code-retour interne.
!
!
TYPE(LFICOM) :: LFI
INTEGER (KIND=JPLIKB) KREP, KNUMER, KREC, KNBLEC, KFACTM, KRETIN
!
CHARACTER CDTAB (LFI%JPNXNA*KFACTM)*(LFI%JPNCPN)
LOGICAL :: LLSAMIO
#ifdef USE_SAMIO
INTEGER (KIND=JPIM) KNUMSAM, KRECSAM, KREPSAM
#endif

!
!        LECTURE .
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('LFILCC_MT',0,ZHOOK_HANDLE)
LLSAMIO=.FALSE.
#ifdef USE_SAMIO
KNUMSAM = KNUMER
LLSAMIO = SAMIO_HAS_OPENED(KNUMSAM)
IF (LLSAMIO) THEN
   KRECSAM = KREC
   CALL SAMIO_READ (UNIT=KNUMSAM,REC=KRECSAM,ERR=901,IOSTAT=KREPSAM,  &
&        ARRAY=CDTAB)
   IF (KREPSAM /= 0) GOTO 901
ELSE
#endif
   READ (UNIT=KNUMER,REC=KREC,ERR=901,IOSTAT=KREP) CDTAB
#ifdef USE_SAMIO
ENDIF
#endif
!
IF (LFI%LMISOP) THEN
  WRITE (UNIT=LFI%NULOUT,FMT=*)                            &
&          '+++++ LFILCC - READ / ',KNUMER,', REC = ',KREC, &
&          ' +++++'
ENDIF
!
KNBLEC=KNBLEC+1
KRETIN=0
GOTO 1001
!
901 CONTINUE
KRETIN=2
!
1001 CONTINUE
!
IF (LHOOK) CALL DR_HOOK('LFILCC_MT',1,ZHOOK_HANDLE)
END SUBROUTINE



! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFILCC_BB                                          &
&           (KREP, KNUMER, KREC, CDTAB, KNBLEC, KFACTM, KRETIN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  KREC                                   ! IN   
INTEGER (KIND=JPLIKB)  KFACTM                                 ! IN   
CHARACTER (LEN=*)      CDTAB      (LFI%JPNXNA*KFACTM)         !   OUT
INTEGER (KIND=JPLIKB)  KNBLEC                                 ! INOUT
INTEGER (KIND=JPLIKB)  KRETIN                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFILCC_MT_BB                                          &
&           (LFI, KREP, KNUMER, KREC, CDTAB, KNBLEC, KFACTM, &
&           KRETIN)

END SUBROUTINE

SUBROUTINE LFILCC_MM                                          &
&           (KREP, KNUMER, KREC, CDTAB, KNBLEC, KFACTM, KRETIN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KREC                                   ! IN   
INTEGER (KIND=JPLIKM)  KFACTM                                 ! IN   
CHARACTER (LEN=*)      CDTAB      (LFI%JPNXNA*KFACTM)         !   OUT
INTEGER (KIND=JPLIKM)  KNBLEC                                 ! INOUT
INTEGER (KIND=JPLIKM)  KRETIN                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFILCC_MT_MM                                          &
&           (LFI, KREP, KNUMER, KREC, CDTAB, KNBLEC, KFACTM, &
&           KRETIN)

END SUBROUTINE

SUBROUTINE LFILCC_MT_MM                                    &
&           (LFI, KREP, KNUMER, KREC, CDTAB, KNBLEC, KFACTM, &
&           KRETIN)
USE LFIMOD, ONLY : LFICOM,              &
&                   LFICOM_DEFAULT_INIT, &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KREC                                   ! IN   
INTEGER (KIND=JPLIKM)  KFACTM                                 ! IN   
CHARACTER (LEN=*)      CDTAB      (LFI%JPNXNA*KFACTM)         !   OUT
INTEGER (KIND=JPLIKM)  KNBLEC                                 ! INOUT
INTEGER (KIND=JPLIKM)  KRETIN                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  IREC                                   ! IN   
INTEGER (KIND=JPLIKB)  INBLEC                                 ! INOUT
INTEGER (KIND=JPLIKB)  IFACTM                                 ! IN   
INTEGER (KIND=JPLIKB)  IRETIN                                 !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)
IREC       = INT (      KREC, JPLIKB)
INBLEC     = INT (    KNBLEC, JPLIKB)
IFACTM     = INT (    KFACTM, JPLIKB)

CALL LFILCC_MT_BB                                          &
&           (LFI, IREP, INUMER, IREC, CDTAB, INBLEC, IFACTM, &
&           IRETIN)

KREP       = INT (      IREP, JPLIKM)
KNBLEC     = INT (    INBLEC, JPLIKM)
KRETIN     = INT (    IRETIN, JPLIKM)

END SUBROUTINE

!INTF KREP            OUT                                                              
!INTF KNUMER        IN                                                                 
!INTF KREC          IN                                                                 
!INTF CDTAB           OUT DIMS=LFI%JPNXNA*KFACTM         LEN=*
!INTF KNBLEC        INOUT                                                              
!INTF KFACTM        IN                                                                 
!INTF KRETIN          OUT                                                              
