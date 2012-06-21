SUBROUTINE LTINV(CDCONF,KM,KMLOC,PIA,PIATC &
                &,PLEPO,PEPSNM,PSOA1,PAOA1,PSOATC1,PAOATC1,PLPBUF &
                &,KLENB,KLENTCB,PBUF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NFLEVL   ,&
            &NFTHER   ,NFPASS   ,NSMAX    ,NTCMAX   ,NTMAX    ,&
            &NLEI1    ,NLEI2    ,NLEI3    ,NLEI4    ,NLEI6    ,&
            &NLEI7    ,NLEITC1  ,NLEITC2  ,NLEITC4  ,LADER
USE YOMCT0   , ONLY : LIOFOU1  ,LIOFOU15 ,LRETC, NPRTRW
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,&
            &SP7VOR   ,SP7DIV   ,SPHV     ,SP5HV    ,SP7HV    ,&
            &SPSV     ,SP5SV    ,SP7SV    ,SPSP     ,SP5SP    ,&
            &SP7SP
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
USE YOMGTXB  , ONLY : GTXBUF
USE YOMFP4   , ONLY : NGT0FPB
USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
USE YOMMP    , ONLY : NPSP
USE YOMGEM   , ONLY : NDGLU
USE YOMSPTC  , ONLY : SPRAB3C  ,SPRAB4C  ,SPRAB6C  ,SPRAB3N  ,&
            &SPRAB4N  ,SPRAB6N  ,SPRAT1C  ,SPRAT2C  ,SPRAT3C  ,&
            &SPRAT4C  ,SPRAT5C  ,SPRAT1N  ,SPRAT2N  ,SPRAT3N  ,&
            &SPRAT4N  ,SPRAT5N  ,SPCOR    ,SPAC
USE YOMGTCB  , ONLY : NLENGTCB ,GTCBUF   ,NSTAGTCB

#ifdef DOC

!**** *LTINV* - Inverse Legendre transform

!     Purpose.
!     --------
!        Tranform from Laplace space to Fourier space, compute U and V
!        and north/south derivatives of state variables.

!**   Interface.
!     ----------
!        *CALL* *LTINV(...)

!        Explicit arguments :
!        --------------------
!          CDCONF    - configuration of work (see doc.)
!          KM        - Zonal wavenumber
!          KMLOC - local zonal wavenumber
!          PLEPO   - work space
!          PEPSNM  - work space
!          PIA     - work space
!          PIATC   - work space
!          PAOA1   - work space
!          PSOA1   - work space
!          PAOATC1 - work space
!          PSOATC1 - work space
!          PLPBUF  - IO buffer for Legendre pol. of truncation NSMAX.
!          KLENB   - first dimension of PBUF
!          PBUF    - IO buffer

!        Implicit arguments :  The Laplace arrays of the model.
!        --------------------  The values of the Legendre polynomials
!                              The grid point arrays of the model
!     Method.
!     -------

!     Externals.
!     ----------
!         PRLE1   - prepares the Legendre polonymials
!         PREPSNM - prepare REPSNM for wavenumber KM
!         PRFI1   - prepares the spectral fields
!         PRFITC1 - prepares the spectral fields for 
!                   transmission coefficients.
!         LTSPC1  - spectral computations
!         LEINV   - Inverse Legendre transform
!         LETCINV - Inverse Legendre transform for transmission coefficients.
!         ASRE1   - recombination of symmetric/antisymmetric part
!         ASRECT1 - recombination of symmetric/antisymmetric part
!                   for transmission coefficients.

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
!        Modified : 92-12-20 Mats Hamrud - Remove fourier space compution
!        Modified : 93-04-13 L. Labbe - Number of fields IFC for LEINV
!        Modified : 94-03-11 R. El Khatib Computation of IFC independant of
!                            the dimension NLEI2 to implement Full-POS
!        Modified : 94-04-06 R. El Khatib Full-POS implementation
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        Modified : 95-09-26 R. El Khatib Full-POS no poles rows
!        Modified : AUGUST96 K. YESSAD: Leg transf for radiation coef.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of YOMPOLE.
!          - removal of call to LTPOLE.
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KLENTCB
INTEGER_M :: KM
INTEGER_M :: KMLOC



REAL_B :: PIA(NLEI1,NLEI2)
REAL_B :: PIATC(NLEITC1,NLEITC2)
REAL_B :: PLEPO(0:NLEI3,NLEI4)
REAL_B :: PEPSNM(0:NTMAX+2)
REAL_B :: PSOA1(NLEI2,0:NLEI3),       PAOA1(NLEI2,0:NLEI3)
REAL_B :: PSOATC1(0:NLEI3,NLEITC2),   PAOATC1(0:NLEI3,NLEITC2)
REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: PBUF(KLENB,NDGL)

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDGLU, IFC, IFCTC, ISTA

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABC, LLADGJ, LLBEHK, LLCFIL, LLDEF, LLDERR,&
           &LLGHI, LLIO, LLJKL, LLRETC, LLTRAJ

!     LOCAL REAL SCALARS
REAL_B :: ZTCBUF


INTERFACE
#include "asre1.h"
#include "prfi1.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    PREPARE LEGENDRE POLONOMIALS AND PEPSNM.
!              ----------------------------------------

CALL PRLE1(KM,PLEPO,PLPBUF)

CALL PREPSNM(KM,KMLOC,PEPSNM)

!     ------------------------------------------------------------------

!*       2.    PREPARE SPECTRAL FIELDS.
!              ------------------------

LLADGJ=CDCONF == 'A'.OR.CDCONF == 'D'.OR.CDCONF == 'G'.OR.&
       &CDCONF == 'J'.OR.CDCONF == 'M'
LLBEHK=CDCONF == 'B'.OR.CDCONF == 'E'.OR.CDCONF == 'H'.OR.CDCONF == 'K'
LLCFIL=CDCONF == 'C'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.CDCONF == 'L'
LLRETC=LRETC.AND.(CDCONF == 'A'.OR.CDCONF == 'E').AND.(KM <= NTCMAX)

IF(LLADGJ) THEN
  CALL PRFI1(KM,PIA,SPVOR,SPDIV,SPHV,SPSV,SPSP)
ELSEIF(LLBEHK) THEN
  CALL PRFI1(KM,PIA,SP5VOR,SP5DIV,SP5HV,SP5SV,SP5SP)
ELSEIF(LLCFIL)THEN
  CALL PRFI1(KM,PIA,SP7VOR,SP7DIV,SP7HV,SP7SV,SP7SP)
ELSEIF(CDCONF == 'P') THEN
  CALL PRFIP(KM,PIA)
ELSE
  CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
ENDIF

IF(LLRETC) THEN
  CALL PRFITC1(KM &
   &,SPRAB3C,SPRAB4C,SPRAB6C,SPRAB3N,SPRAB4N,SPRAB6N &
   &,SPRAT1C,SPRAT2C,SPRAT3C,SPRAT4C,SPRAT5C &
   &,SPRAT1N,SPRAT2N,SPRAT3N,SPRAT4N,SPRAT5N &
   &,SPCOR,SPAC,PIATC)
ENDIF

!     ------------------------------------------------------------------

!*       3.    SPECTRAL COMPUTATIONS FOR U,V AND DERIVATIVES.
!              ----------------------------------------------

CALL LTSPC1(CDCONF,KM,PEPSNM,PIA)

!     LLRETC=.T.: derivatives are useless.

!     ------------------------------------------------------------------


!*       4.    INVERSE LEGENDRE TRANSFORM.
!              ---------------------------

IF (CDCONF /= 'P') THEN
  LLDERR=LLE(CDCONF,'F')
  IF(LADER.AND..NOT.LLDERR) THEN
    ISTA=4*NFLEVL+1
    IFC=2*NFLEVL*(4+NFTHER+NFPASS)+2*NPSP-ISTA+1
  ELSE
    ISTA=NLEI6+1
    IFC=NLEI7
  ENDIF
ELSE
  IF (LFIT3) THEN
    ISTA=4*NLEVUMOM+1
  ELSE
    ISTA=1
  ENDIF
  IFC=2*NGT0FPB
ENDIF

CALL LEINV(KM,IFC,PIA(1,ISTA),PAOA1(ISTA,0),PSOA1(ISTA,0),PLEPO)

IF (LLRETC) THEN
  IFCTC=NLEITC2
  IDGLU=NDGLU(KM)
  CALL LETCINV(KM,IFCTC,NTCMAX,NDGNH,NLEITC1,NLEI3,NLEITC4 &
   &,IDGLU &
   &,PLEPO(0,1+(NSMAX-NTCMAX)),PIATC,PAOATC1,PSOATC1)
ENDIF

!     ------------------------------------------------------------------

!*       5.    RECOMBINATION SYMMETRIC/ANTISYMMETRIC PART.
!              --------------------------------------------

LLABC=CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'
LLDEF=CDCONF == 'D'.OR.CDCONF == 'E'.OR.CDCONF == 'F'
LLGHI=CDCONF == 'G'.OR.CDCONF == 'H'.OR.CDCONF == 'I'
LLJKL=CDCONF == 'J'.OR.CDCONF == 'K'.OR.CDCONF == 'L'

IF (NPRTRW > 1) THEN

IF(LLABC.OR.LLGHI.OR.(CDCONF == 'P')) THEN
  LLIO=LIOFOU1
  LLTRAJ=.FALSE.
  CALL ASRE1(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,PAOA1,PSOA1,&
   &GTXBUF,NLENGT0B,KLENB,PBUF,LLTRAJ)
ELSEIF(LLDEF.OR.LLJKL) THEN
  LLIO=LIOFOU15
  LLTRAJ=.TRUE.
  CALL ASRE1(CDCONF,LLIO,KM,KMLOC,NSTAGT5B,PAOA1,PSOA1,&
   &GTXBUF,NLENGT5B,KLENB,PBUF,LLTRAJ)
ELSEIF(CDCONF == 'M') THEN
  LLIO=.FALSE.
  LLTRAJ=.FALSE.
  CALL ASRE1(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,PAOA1,PSOA1,&
   &GTXBUF,NLENGT0B,KLENB,PBUF,LLTRAJ)
ELSE
  CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
ENDIF

ELSE

IF(LLABC.OR.LLGHI.OR.(CDCONF == 'P')) THEN
  LLIO=LIOFOU1
  LLTRAJ=.FALSE.
  CALL ASRE1(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,PAOA1,PSOA1,&
   &GT0BUF,NLENGT0B,KLENB,PBUF,LLTRAJ)
ELSEIF(LLDEF.OR.LLJKL) THEN
  LLIO=LIOFOU15
  LLTRAJ=.TRUE.
  CALL ASRE1(CDCONF,LLIO,KM,KMLOC,NSTAGT5B,PAOA1,PSOA1,&
   &GT5BUF,NLENGT5B,KLENB,PBUF,LLTRAJ)
ELSEIF(CDCONF == 'M') THEN
  LLIO=.FALSE.
  LLTRAJ=.FALSE.
  CALL ASRE1(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,PAOA1,PSOA1,&
   &GT0BUF,NLENGT0B,KLENB,PBUF,LLTRAJ)
ELSE
  CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
ENDIF

ENDIF

IF (LLRETC) THEN
!        ------------------------
!        IO scheme not yet coded.
  LLIO=.FALSE.
!        ------------------------
  CALL ASRETC1(LLIO,KM,NSTAGTCB,KLENTCB,NLENGTCB &
   &,PAOATC1,PSOATC1,GTCBUF,ZTCBUF)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LTINV
