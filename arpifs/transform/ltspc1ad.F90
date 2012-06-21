SUBROUTINE LTSPC1AD(LDDERR,LDORCTV,KM,PEPSNM,PIA)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NTMAX    ,&
            &NLEI1    ,NLEI2    ,LGRAQ    ,LADER
USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *LTSPC1AD* - Compute U,V and N-S derivatives in spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the winds
!        from vorticity and divergence.Also compute derivatives
!        of thermodynamic, passiv scalar varaibles and surface
!        pressure (and orography).

!**   Interface.
!     ----------
!        *CALL* *LTSPC1AD(LDDERR,LDORCTV,KM,PEPSNM,PIA)*

!        Explicit arguments :  LDDERR - derivatives requested or not
!        --------------------  LDORCTV- orography requested or not
!                              KM - zonal wavenumber
!                              PEPSNM - REPSNM for wavenumber KM
!                              PIA(NLEI1,NLEI2) - spectral fields

!        Organisation within NLEI1:
!        NLEI1 = NSMAX+4+mod(NSMAX+4+1,2)
!                        overdimensioning
!        1        : n=NSMAX+2
!        2        : n=NSMAX+1
!        3        : n=NSMAX
!        .        :
!        .        :
!        NSMAX+3  : n=0
!        NSMAX+4  : n=-1

!        Organisation within NLEI2:
!        NLEI2=2*NFLEVL+2*NFLEVL+2*NFLEVL+2*NFLEVL+2+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER+
!               vor     div      u        v    ps    p.s.v      thermodynamic

!                                              2+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER
!                           derivatives/theta: ps    p.s.v      thermodynamic

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   VDTUVAD  - vorticity,divergence to u and v
!     ----------   SPNSDEAD - derivatives/theta

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 93-04-15 L.Labbe - orography as control variable -
!        Modified : 96-02-20 L.Isaksen - Adapted for Message Passing
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM

!     DUMMY LOGICAL SCALARS
LOGICAL LDDERR
LOGICAL LDORCTV


REAL_B :: PEPSNM(0:NTMAX+2)
REAL_B :: PIA(NLEI1,NLEI2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IFLDS, IFTHER, IPS, IPSD, IU, IV, IVOR

!     LOCAL REAL SCALARS
REAL_B :: ZKM



!     ------------------------------------------------------------------

!*       1.    COMPUTE U V AND N-S DERIVATIVES.
!              --------------------------------

ZKM=KM

!*       1.1      U AND V.

IVOR=1
IDIV=2*NFLEVL+1
IU=4*NFLEVL+1
IV=6*NFLEVL+1

CALL VDTUVAD(KM,NFLEVL,PEPSNM,PIA(1,IVOR),PIA(1,IDIV),PIA(1,IU),PIA(1,IV))

!*       1.2   NORTH-SOUTH DERIVATIVES.

IF(LADER.AND.LDDERR)THEN
  IF(LGRAQ) THEN
    IFTHER=NFTHER
  ELSE
    IFTHER=MIN(1,NFTHER)
  ENDIF
  IPS=8*NFLEVL+1
  IPSD=8*NFLEVL+2*NPSP+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER+1
  IFLDS=NPSP+NFPASS*NFLEVL+IFTHER*NFLEVL
  IF(LDORCTV)THEN
    IPSD=IPSD+2
    IFLDS=IFLDS+1
  ENDIF
  CALL SPNSDEAD(KM,IFLDS,PEPSNM,PIA(1,IPS),PIA(1,IPSD))
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LTSPC1AD
