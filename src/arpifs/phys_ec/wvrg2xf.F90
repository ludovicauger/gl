SUBROUTINE WVRG2XF(P_ZFLOCAL,K_NWVFIELDS,KGPTOT,KPROMA)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PTRGP0   , ONLY : MWAVES0
USE PTRGP9   , ONLY : MWAVES9
USE YOMDPHY  , ONLY : NGP
USE YOMGPPB  , ONLY : GPPBUF
USE YOMCOAPHY   , ONLY : PHYS_GPPBUF, NPHYINT

#ifdef DOC

!**** *WVRG2XF*  - stores charnock parameter into work array 

!     Purpose.
!     --------
!                 stores charnock parameter into work array

!**   Interface.
!     ----------
!        *CALL* *WVRG2XF(ZFLOCAL,NWVFIELDS)*

!        Explicit arguments : 
!        ------------------
!            ZFLOCAL   - The fields to be passed from WAVE to ATM
!                        It only contains the contribution for local
!                        grid points.
!            NWVFIELDS - Number of fields passed from WAVE to ATM

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        LARS ISAKSEN *ECMWF*
!        JIM DOYLE

!     Modifications:
!     --------------
!        J. Bidlot  97-06-13: Use of the wave specific parts of the work array.
!        S. Abdalla 01-11-27: Generalised interface.
!        J. Bidlot  01-11-20: work only on local grid points.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        D.Salmond     22-Nov-2005 Mods for coarser/finer physics
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: K_NWVFIELDS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZFLOCAL(KGPTOT,K_NWVFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPTOT
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM) :: IFLD

INTEGER(KIND=JPIM) :: ICHFLD, ICHFLD9, IEND, IPCT, IST, JROF, JSTGLO, IFST, IFEND

REAL(KIND=JPRB) :: ZGP(KPROMA,NGP)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

IF (LHOOK) CALL DR_HOOK('WVRG2XF',0,ZHOOK_HANDLE)
CALL GSTATS(1426,0)
!$OMP PARALLEL DO SCHEDULE(STATIC)&
!$OMP&PRIVATE(JSTGLO,IST,IEND,IFST,IFEND,IPCT,IFLD,ICHFLD,ICHFLD9,JROF,ZGP)
DO JSTGLO=1,KGPTOT,KPROMA
  IST    = 1
  IEND   = MIN(KPROMA,KGPTOT-JSTGLO+1)
  IPCT   = 1

  IFST=MWAVES0
  IFEND=MWAVES0+K_NWVFIELDS-1
  IF(NPHYINT > 0)THEN
    CALL SC2RDG(PHYS_GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP,IFST,IFEND,KPROMA=KPROMA)
  ELSE
    CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP,IFST,IFEND)
  ENDIF

!*       COPY DATA INTO WORKFILE
  DO IFLD=1, K_NWVFIELDS
    ICHFLD = MWAVES0+IFLD-1
    DO JROF =IST,IEND
      ZGP(JROF,ICHFLD) = P_ZFLOCAL(JSTGLO+JROF-1,IFLD)
    ENDDO
  ENDDO
  IF(NPHYINT > 0)THEN
    CALL SC2WRG(PHYS_GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP,IFST,IFEND,KPROMA=KPROMA)
  ELSE
    CALL SC2WRG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP,IFST,IFEND)
  ENDIF

  IFST=MWAVES9
  IFEND=MWAVES9+K_NWVFIELDS-1
  IF(NPHYINT > 0)THEN
    CALL SC2RDG(PHYS_GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP,IFST,IFEND,KPROMA=KPROMA)
  ELSE
    CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP,IFST,IFEND)
  ENDIF
!*       COPY DATA INTO WORKFILE
  DO IFLD=1, K_NWVFIELDS
    ICHFLD9 = MWAVES9+IFLD-1
    DO JROF =IST,IEND
      ZGP(JROF,ICHFLD9) = P_ZFLOCAL(JSTGLO+JROF-1,IFLD)
    ENDDO
  ENDDO
  IF(NPHYINT > 0)THEN
    CALL SC2WRG(PHYS_GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP,IFST,IFEND,KPROMA=KPROMA)
  ELSE
    CALL SC2WRG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP,IFST,IFEND)
  ENDIF

ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1426,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WVRG2XF',1,ZHOOK_HANDLE)
END SUBROUTINE WVRG2XF
