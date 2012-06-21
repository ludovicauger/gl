SUBROUTINE LTDIRAD(CDCONF,KM,KMLOC,PSIA,PAIA,PLEPO,PEPSNM,POA1,&
                   &POA2,PLPBUF,KLENB,PBUF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NG3D1N   ,NTMAX    ,&
            &NLED1    ,NLED2    ,NLED3    ,NLED4    ,NLED5
USE YOMCT0   , ONLY : LIOFOU1
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
USE YOMPPW   , ONLY : NG3D1P
USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *LTDIRAD* - Control of Direct Legendre transform step

!     Purpose.
!     --------
!        Tranform from Fourier space to spectral space, compute
!        vorticity and divergence.

!**   Interface.
!     ----------
!     *CALL* *LTDIRAD(CDCONF,KM,KMLOC,PSIA,PAIA,PLEPO,POA1,POA2,PLPBUF,KLENB,PBUF)*

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KM     - zonal wavenumber
!                              KMLOC  - local zonal wavenumber
!                              PSIA   - work space
!                              PAIA   - work space
!                              PLEPO  - work space
!                              PEPSNM - work space
!                              POA1   - work space
!                              POA2   - work space
!                              PLPBUF - IO buffer for PRLE2AD
!                              KLENB  - first dimension of PBUF
!                              PBUF   - IO buffer for PRFI2AD

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         PRLE2AD - prepares the Legendre polonymials
!         PRFI2AD - prepares the Fourier work arrays
!         LDFOU2AD- computations in Fourier space
!         LEDIRAD - direct Legendre transform
!         LDSPC2AD- computations in spectral space
!         UPDSPAD - updating of spectral arrays (fields)
!         UPDSPTAD- updating of spectral arrays (tendencies)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 93-04-05 D. Giard - CDCONF='T'
!        Modified : 93-11-18 M. Hamrud - use only one Fourier buffer
!        M.Hamrud : 94-11-01 New conf 'G' - vor,div->vor,div
!                            instead of u,v->vor,div
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KM
INTEGER_M :: KMLOC


REAL_B :: PSIA(NLED2,0:NLED1),       PAIA(NLED2,0:NLED1)
REAL_B :: PLEPO(NLED3,0:NLED1),      PEPSNM(0:NTMAX+2)
REAL_B :: POA1(NLED4,NLED2),         POA2(NLED4,NLED2)
REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: PBUF(KLENB,NDGL)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFC


!     ------------------------------------------------------------------

!*       1.    PREPARE LEGENDRE POLONOMIALS AND EPSNM
!              --------------------------------------

CALL PRLE2AD(KM,PLEPO,PLPBUF)

CALL PREPSNM(KM,KMLOC,PEPSNM)

!     ------------------------------------------------------------------

!*       6.    UPDATE SPECTRAL ARRAYS.
!              -----------------------

IF (CDCONF == 'T') THEN
  CALL UPDSPTAD(CDCONF,KM,POA1,POA2)
ELSE
  CALL UPDSPAD(CDCONF,KM,POA1,POA2)
ENDIF

!     ------------------------------------------------------------------

!*       5.    COMPUTE VORTICITY AND DIVERGENCE.
!              ---------------------------------

CALL LDSPC2AD(CDCONF,KM,PEPSNM,POA1,POA2)

!     ------------------------------------------------------------------

!*       4.    DIRECT LEGENDRE TRANSFORM.
!              --------------------------

IF(CDCONF == 'A' .OR. CDCONF == 'T'.OR.CDCONF == 'G') THEN
  IFC=NG3D1N*2*NFLEVL+2*NPSP
ELSEIF (CDCONF == 'B')THEN
  IFC=NG3D1P*2*NFLEVL+2*NPSP
ELSE
  CALL ABOR1(' LTDIRAD - UNKNOWN CONFIGURATION ')
ENDIF
CALL LEDIRAD(KM,IFC,PAIA,PSIA,POA1,PLEPO)

!     ------------------------------------------------------------------

!*       3.    FOURIER SPACE COMPUTATIONS.
!              ---------------------------

CALL LDFOU2AD(CDCONF,KM,PAIA,PSIA)

!     ------------------------------------------------------------------

!*       2.    PREPARE WORK ARRAYS.
!              --------------------

CALL PRFI2AD(CDCONF,KM,KMLOC,LIOFOU1,PAIA,PSIA,KLENB,PBUF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LTDIRAD


