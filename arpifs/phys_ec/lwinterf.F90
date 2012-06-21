SUBROUTINE LWINTERF &
    &(KLON,KLEV,KIDIA,KFDIA, &
    & PENTREE,PTL,PEMIS,PEMIW, &
    & PCLDLU,PCLDLUP, &
    & PFUPNE1,PFDNNE1)

!**** *LWINTERF*   - COMPUTATION OF LW FLUXES

!     PURPOSE.
!     --------
!-- Calcul .des flux ciels clair
!--        .des flux ciels nuageux
!--        .des taux de refroidissement
!-- par une methode basee sur les reseaux de neurones
!-- ARA/LMD 
!--          07/97 ---> LMDz
!--          02/98 ---> CEPMMT

!**   INTERFACE.
!     ----------

!        *LWINTERF* IS CALLED FROM LWNEUR

!        EXPLICIT ARGUMENTS :
!        --------------------

!     INPUT PARAMETERS (REAL):

! PENTREE  : (KLON,6+3*KLEV)
! PEMIS    : (KLON)            ; SURFACE LW EMISSIVITY
! PEMIW    : (KLON)            ; SURFACE LW WINDOW EMISSIVITY
! PCLDLU   : (KLON,KLEV)       ; UPWARD EFFECTIVE CLOUD FRACTION
! PTL      : (KLON,KLEV+1)     ; HALF LEVEL TEMPERATURE

!     OUTPUT PARAMETERS (REAL):

! PFUPNE1(KLON,KLEV+1,KLEV+1)
! PFDNNE1(KLON,KLEV+1,KLEV+1)

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!        *LWPRCLAIRE*, *LWPRNUAGE*

!     REFERENCE.
!     ----------
!

!     AUTHORS.
!     --------
!        F. CHEVALLIER          *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-05
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOERAD   , ONLY : NOVLP
USE YOERDI   , ONLY : REPCLC
USE YOELW    , ONLY : TSTAND   ,XP
USE YOENEUR  , ONLY : NBNEUR,WNELN,RAPIN,ENTREEMOY,&
               &RAPOUT,SORTIEMOY,NCOU,NBR,NBNEURMAX

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON

!-------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL_B :: SIGMA, ZTTM
REAL_B :: PEMIS(KLON), PEMIW(KLON)
REAL_B :: PENTREE(KLON,6+3*KLEV)
REAL_B :: PTL(KLON,KLEV+1)
REAL_B :: PCLDLU(KLON,KLEV), PCLDLUP(KLON,KLEV)
REAL_B :: PFUPNE1(KLON,KLEV+1,KLEV+1),PFDNNE1(KLON,KLEV+1,KLEV+1)
REAL_B :: PFLUX(KLON,2,KLEV+1), PFLUC(KLON,2,KLEV+1)
REAL_B :: PEMIT(KLON)

REAL_B :: ZCLC(KLON,KLEV+2,KLEV+2),ZUNMCLC(KLON),ZCLOUD(KLON)
REAL_B :: ZYNXN1T(KLON,0:NBNEURMAX,0:NCOU)
REAL_B :: ZYNXN1N(KLON,0:NBNEURMAX,0:NCOU)
REAL_B :: ZFUPC(KLON,KLEV+1),ZFDNC(KLON,KLEV+1)
REAL_B :: ZSORTIENO1(KLON,NBNEURMAX)
REAL_B :: ZSORTIENO2(KLON,NBNEURMAX)
REAL_B :: ZRES,ZTI

INTEGER_M :: IATM,JLEV,IENT,JLEV1,JLEV2,IR
INTEGER_M :: JNU
INTEGER_M :: ICORR(KLON,KLEV),NBNU(KLEV)


DATA SIGMA / 5.6698e-8_JPRB/

!     ------------------------------------------------------------------

!*         1.     INITIALIZATION.
!                 ---------------

IR = 1
NBNU = 0
ZYNXN1T = _ONE_
ZYNXN1N = _ONE_

!     -----------------------------------------------------------------

!*         2.  1     CALCUL CIEL CLAIR - debut
!                    -------------------------

DO IENT=1,NBNEUR(0,IR)
  DO IATM = KIDIA,KFDIA
    ZYNXN1T(IATM,IENT,0)=RAPIN(IENT,IR) &
     & *(PENTREE(IATM,IENT)-ENTREEMOY(IENT,IR))
    ZTTM = 0.9_JPRB
    IF (ABS(ZYNXN1T(IATM,IENT,0)) > ZTTM) THEN
      ZYNXN1T(IATM,IENT,0)=MAX(-_ONE_*ZTTM,ZYNXN1T(IATM,IENT,0))
      ZYNXN1T(IATM,IENT,0)=MIN(ZTTM,ZYNXN1T(IATM,IENT,0))
    ENDIF
  ENDDO
ENDDO

CALL LWPRCLAIR &
      & (1,2,KIDIA,KFDIA,KLON,NCOU,NBNEURMAX,NBR, &
      &  NBNEUR,WNELN,ZYNXN1T, &
      &  ZSORTIENO1,ZSORTIENO2)

DO JLEV = 1,KLEV+1
  DO IATM = KIDIA,KFDIA
    ZFUPC(IATM,JLEV) = ZSORTIENO1(IATM,JLEV)*RAPOUT(JLEV,1) &
     &               + SORTIEMOY(JLEV,1)
    ZFDNC(IATM,JLEV) = ZSORTIENO2(IATM,JLEV)*RAPOUT(JLEV,2) &
     &               + SORTIEMOY(JLEV,2)
  ENDDO
ENDDO
DO IATM = KIDIA,KFDIA
  ZFUPC(IATM,KLEV+1) = SIGMA * PENTREE(IATM,1)
ENDDO

!-------------------------------------------------------------------
!*       2.  2    CALCUL CIEL CLAIR - fin
!                 -----------------------

!-------------------------------------------------------------------
!*       3.  1    CAS CIEL NUAGEUX - debut
!                 ------------------------

!-- Localisation des couches nuageuses

DO IATM = KIDIA,KFDIA

  DO JLEV = 1,KLEV
    IF (PCLDLU(IATM,KLEV+1-JLEV) > _ZERO_ &
     &.OR.ABS(PCLDLUP(IATM,KLEV+1-JLEV)) > _ZERO_) THEN
      NBNU(JLEV) = NBNU(JLEV) + 1
      ICORR(NBNU(JLEV),JLEV) = IATM
    ENDIF
  ENDDO

ENDDO

!-- Initialisation des flux unicouches

DO JLEV1=1,KLEV+1
  DO JLEV2 = 1,KLEV+1
    DO IATM = KIDIA,KFDIA
      PFUPNE1(IATM,JLEV2,JLEV1) = ZFUPC(IATM,KLEV + 2 - JLEV1)
      PFDNNE1(IATM,JLEV2,JLEV1) = ZFDNC(IATM,KLEV + 2 - JLEV1)
    ENDDO
  ENDDO
ENDDO

!-- Calcul, une couche de nuages, supposes opaques, a la fois

DO JNU = 1,KLEV
  IF (NBNU(JNU) > 0) THEN

    DO IATM = 1,NBNU(JNU)
      ZYNXN1N(IATM,1,0) = ZYNXN1T(ICORR(IATM,JNU),3,0)
      ZYNXN1N(IATM,2,0) = ZYNXN1T(ICORR(IATM,JNU),4,0)
      ZYNXN1N(IATM,3,0) = ZYNXN1T(ICORR(IATM,JNU),5,0)
      ZYNXN1N(IATM,4,0) = ZYNXN1T(ICORR(IATM,JNU),6,0)
    ENDDO
    
!-- Flux montants

    IF (JNU == 1) THEN
      DO IATM = 1,NBNU(JNU)
        PFUPNE1(ICORR(IATM,JNU),KLEV + 2 - JNU,KLEV+1) =&
         &SIGMA*(PTL(ICORR(IATM,JNU),KLEV+1)**4)
      ENDDO
    ELSE
      DO IENT=1,3*JNU
        DO IATM = 1,NBNU(JNU)
          ZYNXN1N(IATM,4+IENT,0) = ZYNXN1T(ICORR(IATM,JNU),6+IENT,0)
        ENDDO
      ENDDO
      IR = 2 + 2*(JNU-1)+1
      
      CALL LWPRNUAGE &
       & (KLON,IR,NBNU(JNU),NBNEUR,NCOU,NBNEURMAX,NBR, &
       &  WNELN,ZYNXN1N,ZSORTIENO1 )

      DO JLEV = 1,JNU
        DO IATM = 1,NBNU(JNU)
          PFUPNE1(ICORR(IATM,JNU),KLEV + 2 - JNU,KLEV + 2 - JLEV) =&
           & ZSORTIENO1(IATM,JLEV)*RAPOUT(JLEV,IR)&
           & +SORTIEMOY(JLEV,IR)
        ENDDO
      ENDDO
    ENDIF
    
!-- Flux descendants

    IF (JNU == KLEV) THEN
      DO IATM = 1,NBNU(JNU)
        PFDNNE1(ICORR(IATM,JNU),KLEV + 2 - JNU,1) =&
         &- SIGMA*(PTL(ICORR(IATM,JNU),1)**4)
      ENDDO
    ELSE
      DO IENT=(6+3*(JNU-1) + 1),NBNEUR(0,1)
        DO IATM = 1,NBNU(JNU)
          ZYNXN1N(IATM,4 + IENT - 6 - 3*(JNU-1),0) =&
           & ZYNXN1T(ICORR(IATM,JNU),IENT,0)
        ENDDO
      ENDDO
      IR = 2 + 2*JNU
      
      CALL LWPRNUAGE &
       & (KLON,IR,NBNU(JNU),NBNEUR,NCOU,NBNEURMAX,NBR, & 
       &  WNELN,ZYNXN1N,ZSORTIENO1 )

      DO JLEV = (JNU+1),KLEV+1
        DO IATM = 1,NBNU(JNU)
          PFDNNE1(ICORR(IATM,JNU),KLEV + 2 - JNU,KLEV + 2 - JLEV) =&
           & ZSORTIENO1(IATM,JLEV-JNU)*RAPOUT(JLEV-JNU,IR)&
           & +SORTIEMOY(JLEV-JNU,IR)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

ENDDO

!     --------------------------------------------------------------

RETURN
END SUBROUTINE LWINTERF
