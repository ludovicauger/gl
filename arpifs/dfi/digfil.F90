SUBROUTINE EDIGFIL(KSTEP,KDIGLST,PDSPA3,PDSPD2D,PDSPA1,LDIAB)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D
USE YOMCT0   , ONLY : LELAM
USE YOMSP    , ONLY : SPA3     ,SPD2D
USE YOMDFI   , ONLY : HWOPF    ,HWOPFA   ,LRECURS
USE YOMMP    , ONLY : MYSETV   ,NBSETSP

#ifdef DOC

!     PURPOSE
!     -------
!      computation of digitally filtered initial fields within
!      time loop: step-by-step summing up accumulated DFI vectors

!     INTERFACE
!     ---------
!        *CALL* EDIGFIL(...)*

!     EXPLICIT ARGUMENTS
!     ------------------
!        KSTEP: actual timestep
!        KDIGLST: number of integration steps in one direction
!        PDSPA3...: accumulation arrays of spectral state variables
!        LDIAB: diabatic path

!     IMPLICIT ARGUMENTS : none
!     ------------------

!     EXTERNALS:
!     ----------
!        EINTFAC: interface for SPA1 (specific ALADIN-glob. array)

!     REFERENCE
!     ---------
!            ARPEGE/ALADIN documentation

!     AUTHOR
!     ------
!       Gabor Radnoti GMAP/MICECO

!     MODIFICATIONS
!     -------------
!         Original: 1992.12.24
!         D. Giard: 93-07-28 PHSUM suppressed
!         D. Giard: 93-08-27 recursive filter
!         D. Giard: 93-10-15 simplification of recursive filter
!         D. Giard: 95-02-23 adiabatic timestep & corresponding weights
!         L. Isaksen : 95-06-06 reordering of spectral arrays
!         D. Giard: 96-01-18 no more filtering of boundary fields
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIGLST 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDSPA3(NFLSUR,NSPEC2,NS3D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDSPD2D(NSPEC2,NFD2D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDSPA1(NFLEVL,2) 
LOGICAL           ,INTENT(IN)    :: LDIAB 
INTEGER(KIND=JPIM) :: J, JF, JK

REAL(KIND=JPRB) :: ZH

REAL(KIND=JPRB) ::ZUVAVG(NFLEVL,2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "eintfac.intfb.h"

! Actual value of filter weights
IF (LHOOK) CALL DR_HOOK('EDIGFIL',0,ZHOOK_HANDLE)
IF (LDIAB) THEN
  IF (LRECURS) THEN
    ZH=HWOPF(KSTEP+KDIGLST+1)
  ELSE
    ZH=HWOPF(KDIGLST+1-KSTEP)
  ENDIF
ELSE
  IF (LRECURS) THEN
    ZH=HWOPFA(KSTEP+KDIGLST+1)
  ELSE
    ZH=HWOPFA(KDIGLST+1-KSTEP)
  ENDIF
ENDIF

! Sum up for spectral state vectors
IF (LELAM) THEN
  CALL EINTFAC(ZUVAVG,1)
  DO JF=1,2
    DO JK=1,NFLEVL
      PDSPA1(JK,JF) = PDSPA1(JK,JF) + ZH*ZUVAVG(JK,JF)
    ENDDO
  ENDDO
ENDIF

IF(MYSETV  ==  NBSETSP) THEN

  DO JF=1,NFD2D
    DO J=1,NSPEC2
      PDSPD2D(J,JF)= PDSPD2D(J,JF) + ZH*SPD2D(J,JF)
    ENDDO
  ENDDO

ENDIF

CALL GSTATS(1094,0)
DO JF=1,NS3D
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J,JK)
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      PDSPA3(JK,J,JF)= PDSPA3(JK,J,JF) + ZH*SPA3(JK,J,JF)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDDO
CALL GSTATS(1094,1)

IF (LHOOK) CALL DR_HOOK('EDIGFIL',1,ZHOOK_HANDLE)
END SUBROUTINE EDIGFIL
