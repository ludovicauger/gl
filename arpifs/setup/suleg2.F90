SUBROUTINE SULEG2(PNM)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULLEG
USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NSMAX    ,NSPOLEG  ,NTMAX    ,NLEI3
USE YOMLEG   , ONLY : RW       ,RMU      ,R1MU2    ,&
            &R1MUI    ,R1MUA    ,RSQM2    ,R1QM2    ,RACTHE   ,&
            &RLATIG   ,LWRLEG
USE YOMIOS   , ONLY : NLEI3D   ,NSPOLEGD
USE YOMGEM   , ONLY : NDGLU

#ifdef DOC

!**** *SULEG2 * - write out Leg. polynomials on workfile or LFI file

!     Purpose.
!     --------
!           write out Leg. polynomials on workfile or LFI file

!**   Interface.
!     ----------
!        *CALL* *SULEG2*

!        Explicit arguments :
!        --------------------
!               PNM : Leg. polynomials for internal IO's

!        Implicit arguments :
!        --------------------
!              COMMON YOMLUN
!              COMMON YOMCT0
!              COMMON YOMCT0B
!              COMMON YOMDIM
!              COMMON YOMLEG
!              COMMON YOMIOS
!              COMMON YOMGEM

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        LFI routines for external IO's
!        MIO routines for internal IO's
!        Called by SUGEM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad el Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 94-02-03
!     ------------------------------------------------------------------

#endif


IMPLICIT NONE


!     ------------------------------------------------------------------
CHARACTER CLLFI *10
CHARACTER CLART *16
REAL_B :: PNM(NLEI3D,NSPOLEGD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IC, ILEN, ILONG, INBARI, IREC, IRECS,&
             &IREP, ISL, JGL, JM, JN

!     LOCAL REAL SCALARS
REAL_B :: ZDUM

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       7.    WRITE OUT LEGENDRE POLONOMIALS ON EXTERNAL LFI FILE.
!              ----------------------------------------------------

IF (LWRLEG) THEN
  CALL ABOR1('THIS NO LONGER WORKS WITH NEW TRANSFORM PACKAGE')
  WRITE(UNIT=CLLFI,FMT='(''PNM'',I3.3,''_'',I3.3)') NTMAX,NSMAX
  WRITE(UNIT=NULOUT,FMT='('' LEGENDRE POLYNOMIALS WRITTEN ON FILE '')')

!*    7.1   Gaussian latitudes, weights and related quantities

  CALL LFIOUV(IREP,NULLEG,.TRUE.,CLLFI,'NEW',.TRUE.,.FALSE.,0,31,INBARI)
  ILONG=NDGL
  CLART='LATITUDES       '
  CALL LFIECR(IREP,NULLEG,CLART,RLATIG(1),ILONG)
  CLART='POIDS.QUADRATURE'
  CALL LFIECR(IREP,NULLEG,CLART,RW(1),ILONG)
  CLART='SIN.LATITUDES   '
  CALL LFIECR(IREP,NULLEG,CLART,RMU(1),ILONG)
  CLART='COS.LATITUDES   '
  CALL LFIECR(IREP,NULLEG,CLART,RSQM2(1),ILONG)
  CLART='COS2.LATITUDES  '
  CALL LFIECR(IREP,NULLEG,CLART,R1MU2(1),ILONG)
  CLART='1/COS.LATITUDES '
  CALL LFIECR(IREP,NULLEG,CLART,R1QM2(1),ILONG)
  CLART='1/COS2.LATITUDES'
  CALL LFIECR(IREP,NULLEG,CLART,R1MUI(1),ILONG)
  CLART='1/RCO2.LATITUDES'
  CALL LFIECR(IREP,NULLEG,CLART,R1MUA(1),ILONG)
  CLART='1/RSI.LATITUDES '
  CALL LFIECR(IREP,NULLEG,CLART,RACTHE(1),ILONG)

!*    7.2 Legendre Polynomials
  ILONG=NLEI3*NSPOLEG
  CLART='LEGENDRE POLY.  '
!!!!!!!  CALL LFIECR(IREP,NULLEG,CLART,RPNM,ILONG)

!*    7.3 Close the file
  CALL LFIFER(IREP,NULLEG,'KEEP')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SULEG2
