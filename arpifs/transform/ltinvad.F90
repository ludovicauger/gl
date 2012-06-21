SUBROUTINE LTINVAD(CDCONF,KM,KMLOC,PIA,PLEPO,PEPSNM,PSOA1,PAOA1,&
                   &PLPBUF,KLENB,PBUF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NFLEVL   ,NFTHER   ,&
            &NFPASS   ,NSPEC2   ,NTMAX    ,NLEI1    ,NLEI2    ,&
            &NLEI3    ,NLEI4    ,NLEI6    ,NLEI7    ,LADER
USE YOMCT0   , ONLY : LIOFOU1  ,LIOFOU15, NPRTRW
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,&
            &SP7VOR   ,SP7DIV   ,SPHV     ,SP5HV    ,SP7HV    ,&
            &SPSV     ,SP5SV    ,SP7SV    ,SPSP     ,SP5SP    ,&
            &SP7SP
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
USE YOMGTXB  , ONLY : GTXBUF
USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *LTINVAD* - Inverse Legendre transform

!     Purpose.
!     --------
!        Tranform from Laplace space to Fourier space, compute U and V
!        and derivatives of state variables.

!**   Interface.
!     ----------
!        *CALL* *LTINVAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KM - Zonal wavenumber
!                              KMLOC - Local numbering of KM
!                              PLEPO - work space
!                              PEPSNM- work space
!                              PIA   - work space
!                              PAOA1 - work space
!                              PSOA1 - work space
!                              PLPBUF- IO buffer for Legendre pol.
!                              KLENB - first dimension of PBUF
!                              PBUF  - IO buffer

!        Implicit arguments :  The Laplace arrays of the model.
!        --------------------  The values of the Legendre polynomials
!                              The grid point arrays of the model
!     Method.
!     -------

!     Externals.
!     ----------
!         PRLE1AD - prepares the Legendre polonymials
!         PREPSNM - prepare REPSNM for wavenumber KM
!         PRFI1AD - prepares the spectral fields
!         LTSPC1AD- spectral computations
!         LEINVAD - Inverse Legendre transform
!         ASRE1AD - recombination of symmetric/antisymmetric part

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 93-04-15 Laurent Labbe - Orography as control var.
!        Modified : 94-03-11 R. El Khatib Computation of IFC independant of
!                            the dimension NLEI2 to implement Full-POS
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 96-02-20 L.Isaksen - Adapted for Message Passing
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of call to LTPOLEAD.
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KM
INTEGER_M :: KMLOC



REAL_B :: PIA(NLEI1,NLEI2),           PLEPO(0:NLEI3,NLEI4)
REAL_B :: PEPSNM(0:NTMAX+2)
REAL_B :: PSOA1(NLEI2,0:NLEI3),       PAOA1(NLEI2,0:NLEI3)
REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: PBUF(KLENB,NDGL)

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFC, ISTA

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABC, LLADGJ, LLBEHK, LLCFIL, LLDEF, LLDERR,&
           &LLGHI, LLIO, LLJKL, LLTRAJ


INTERFACE
#include "asre1ad.h"
#include "prfi1ad.h"
END INTERFACE


!     ------------------------------------------------------------------

!*       1.    PREPARE LEGENDRE POLONOMIALS AND PEPSNM.
!              ----------------------------------------

CALL PRLE1AD(KM,PLEPO,PLPBUF)

CALL PREPSNM(KM,KMLOC,PEPSNM)

!     ------------------------------------------------------------------


!*       5.    RECOMBINATION SYMMETRIC/ANTISYMMETRIC PART.
!              --------------------------------------------

LLDERR=LLE(CDCONF,'F')
LLABC=CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'
LLDEF=CDCONF == 'D'.OR.CDCONF == 'E'.OR.CDCONF == 'F'
LLGHI=CDCONF == 'G'.OR.CDCONF == 'H'.OR.CDCONF == 'I'
LLJKL=CDCONF == 'J'.OR.CDCONF == 'K'.OR.CDCONF == 'L'

IF (NPRTRW > 1) THEN

  IF(LLABC.OR.LLGHI) THEN
    LLIO=LIOFOU1
    LLTRAJ=.FALSE.
    CALL ASRE1AD(LLDERR,LLIO,KM,KMLOC,NSTAGT0B,PAOA1,PSOA1,&
     &GTXBUF,NLENGT0B,KLENB,PBUF,LLTRAJ)
  ELSEIF(LLDEF.OR.LLJKL) THEN
    LLIO=LIOFOU15
    LLTRAJ=.TRUE.
    CALL ASRE1AD(LLDERR,LLIO,KM,KMLOC,NSTAGT5B,PAOA1,PSOA1,&
     &GTXBUF,NLENGT5B,KLENB,PBUF,LLTRAJ)
  ELSE
    CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
  ENDIF

ELSE

  IF(LLABC.OR.LLGHI) THEN
    LLIO=LIOFOU1
    LLTRAJ=.FALSE.
    CALL ASRE1AD(LLDERR,LLIO,KM,KMLOC,NSTAGT0B,PAOA1,PSOA1,&
     &GT0BUF,NLENGT0B,KLENB,PBUF,LLTRAJ)
  ELSEIF(LLDEF.OR.LLJKL) THEN
    LLIO=LIOFOU15
    LLTRAJ=.TRUE.
    CALL ASRE1AD(LLDERR,LLIO,KM,KMLOC,NSTAGT5B,PAOA1,PSOA1,&
     &GT5BUF,NLENGT5B,KLENB,PBUF,LLTRAJ)
  ELSE
    CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.    INVERSE LEGENDRE TRANSFORM.
!              ---------------------------

IF(LADER.AND..NOT.LLDERR) THEN
  ISTA=4*NFLEVL+1
  IFC=2*NFLEVL*(4+NFTHER+NFPASS)+2*NPSP-ISTA+1
ELSE
  ISTA=NLEI6+1
  IFC=NLEI7
ENDIF

PIA(:,:)=_ZERO_

CALL LEINVAD(KM,IFC,PIA(1,ISTA),PAOA1(ISTA,0),PSOA1(ISTA,0),PLEPO)

!     ------------------------------------------------------------------

!*       3.    SPECTRAL COMPUTATIONS FOR U,V AND DERIVATIVES.
!              ----------------------------------------------

CALL LTSPC1AD(LLDERR,KM,PEPSNM,PIA)



!     ------------------------------------------------------------------

!*       2.    PREPARE SPECTRAL FIELDS.
!              ------------------------

LLADGJ=CDCONF == 'A'.OR.CDCONF == 'D'.OR.CDCONF == 'G'.OR.CDCONF == 'J'
LLBEHK=CDCONF == 'B'.OR.CDCONF == 'E'.OR.CDCONF == 'H'.OR.CDCONF == 'K'
LLCFIL=CDCONF == 'C'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.CDCONF == 'L'

IF(LLADGJ) THEN
  CALL PRFI1AD(KM,PIA,SPVOR,SPDIV,SPHV,SPSV,SPSP)
ELSEIF(LLBEHK) THEN
  CALL PRFI1AD(KM,PIA,SP5VOR,SP5DIV,SP5HV,SP5SV,SP5SP)
ELSEIF(LLCFIL)THEN
  CALL PRFI1AD(KM,PIA,SP7VOR,SP7DIV,SP7HV,SP7SV,SP7SP)
ELSE
  CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LTINVAD
