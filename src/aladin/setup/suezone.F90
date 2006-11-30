SUBROUTINE SUEZONE

!**** *SUEZONE * - Routine to initialize parallel environment

!     Purpose.
!     --------
!           Calculation of ALADIN's zone's parameters
!           Calculation of distribution of grid points to processors :
!           Splitting of grid in b direction

!**   Interface.
!     ----------
!        *CALL* *SUEZONE *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        METEO-FRANCE Research Department documentation of the ALADIN

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 95-12-01
!        Modified : 98-12-08 C.Fischer Phasing with CY20
!        C. Fischer:01-03-14 ngptota -> ngptot_cap and remove lmessp
!     R. El Khatib : Ergonomic test on NGPTOT_CAP versus NPROMA
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   08-Oct-2004 CY29 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,NPTRFRSTLAT,MYPROC   ,&
 & NFRSTLAT ,NLSTLAT  ,NPTRFLOFF  
USE YOMDIM   , ONLY : NDLUNL   ,NDLUXL   ,NDGLG    ,&
 & NDGSAG   ,NDGENG   ,&
 & NPROMA   ,NDGUNL   ,NDGUXL   ,NDLUNG   ,NDLUXG  
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NSTTYP   ,NHTYP    ,NGPTOT_CAP  ,RMUCEN   ,&
 & RLOCEN   ,RSTRET   ,RNLGINC ,REFLRHC  
USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW  ,LOUTPUT  ,LMPDIAG     ,NPROC
USE YOMLEG   , ONLY : RMU
USE YOMTAG   , ONLY : MTAGPART

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IGL, IGL1, IGL2, IGLOFF, IPROCB, JA, JB, JGL, I_K
INTEGER(KIND=JPIM) :: IDIM,IPROC,ITAG,JROC
INTEGER(KIND=JPIM) :: IGPTOT_CAP(NPROC),IPROMAX(1)

REAL(KIND=JPRB) :: REFLCAPE, REFLKUO

CHARACTER(LEN=80) :: CL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

#include "namgem.h"

!     Declarations

!      -----------------------------------------------------------------
!     Extension  to the E ZONE

IF (LHOOK) CALL DR_HOOK('SUEZONE',0,ZHOOK_HANDLE)
DO JB=1,NPRGPEW
  DO JGL=NDGSAG,NDGLG+NPRGPNS-1
    NDLUNL(JGL,JB)   = 0
    NDLUXL(JGL,JB)   = 0
  ENDDO
ENDDO

DO I_K=1,NPRGPEW
  DO JGL=1,NDGENG+NPRGPNS-1
    IF (NSTA(JGL,I_K) /= -1) THEN
      IF (NSTA(JGL,I_K) <= NDLUNG) THEN
        NDLUNL(JGL,I_K)=NDLUNG
      ELSEIF (NSTA(JGL,I_K) < NDLUXG) THEN
        NDLUNL(JGL,I_K)=NSTA(JGL,I_K)
      ELSE
        NDLUNL(JGL,I_K)=0
      ENDIF

      IF (NSTA(JGL,I_K)+NONL(JGL,I_K) > NDLUXG) THEN
        NDLUXL(JGL,I_K)=NDLUXG
      ELSEIF (NSTA(JGL,I_K)+NONL(JGL,I_K) > NDLUNG) THEN
        NDLUXL(JGL,I_K)=NSTA(JGL,I_K)+NONL(JGL,I_K)-1
      ELSE
        NDLUXL(JGL,I_K)=0
      ENDIF
    ENDIF
  ENDDO
ENDDO

NGPTOT_CAP=0
DO JGL=NDGUNL,NDGUXL
  NGPTOT_CAP=NGPTOT_CAP+NONL(NPTRFLOFF+JGL,MYSETB)
ENDDO

DO JGL=NDGSAG,NDGLG
  RMU(JGL)=0.0_JPRB
ENDDO

IF (LOUTPUT.AND.LMPDIAG) THEN
  WRITE(UNIT=NULOUT,FMT='('' OUTPUT FROM ROUTINE SUEZONE '')')
  WRITE(UNIT=NULOUT,FMT='(" NGPTOT_CAP = ",I5)')NGPTOT_CAP
  WRITE(UNIT=NULOUT,FMT='('' '')')
  WRITE(UNIT=NULOUT,FMT='('' PARTITIONING INFORMATION '')')
  WRITE(UNIT=NULOUT,FMT='('' '')')
  IPROCB=MIN(32,NPRGPEW)
  WRITE(UNIT=NULOUT,FMT='(17X," SETB=",32(1X,I3))')(JB,JB=1,IPROCB)
  DO JA=1,NPRGPNS
    WRITE(UNIT=NULOUT,FMT='('' '')')
    IGLOFF=NPTRFRSTLAT(JA)
    IGL1=NFRSTLAT(JA)
    IGL2=NLSTLAT(JA)
    DO JGL=IGL1,IGL2
      IGL=IGLOFF+JGL-IGL1
      WRITE(UNIT=NULOUT,FMT='(" SETA=",I3," LAT=",I3," NDLUNL=",&
       & 32(1X,I3))') JA,JGL,(NDLUNL(IGL,JB),JB=1,IPROCB)  
      WRITE(UNIT=NULOUT,FMT='(" SETA=",I3," LAT=",I3," NDLUXL=",&
       & 32(1X,I3))') JA,JGL,(NDLUXL(IGL,JB),JB=1,IPROCB)  
      WRITE(UNIT=NULOUT,FMT='('' '')')
    ENDDO
    WRITE(UNIT=NULOUT,FMT='('' '')')
  ENDDO
  WRITE(UNIT=NULOUT,FMT='('' '')')
  WRITE(UNIT=NULOUT,FMT='('' '')')
ENDIF

IGPTOT_CAP(MYPROC)=NGPTOT_CAP
! Broadcast my ngptot_cap / gather the others :
IDIM=1
SELECT CASE (NPROC)
CASE (2:)
  DO JROC=1,NPROC
    ITAG=MTAGPART+NPROC+JROC
    IPROC=JROC
    CALL BROADCINT(IGPTOT_CAP(IPROC),IDIM,IPROC,ITAG)
  ENDDO
END SELECT
IPROMAX(1)=MINVAL(IGPTOT_CAP)
IF (NPROMA > IPROMAX(1)) THEN
  WRITE(CL,*) 'NPROMA BIGGER THAN MINVAL(NGPTOT_CAP) : REDUCE IT TO LESS THAN ',IPROMAX(1)
  CALL ABOR1(CL)
ENDIF
IF (LHOOK) CALL DR_HOOK('SUEZONE',1,ZHOOK_HANDLE)
END SUBROUTINE SUEZONE
