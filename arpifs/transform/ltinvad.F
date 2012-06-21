      SUBROUTINE LTINVAD(CDCONF,KM,KMLOC,PIA,PLEPO,PEPSNM,PSOA1,PAOA1,
     &                   PLPBUF,KLENB,PBUF)


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NFLEVL   ,NFTHER   ,
     &            NFPASS   ,NSPEC2   ,NTMAX    ,NLEI1    ,NLEI2    ,
     &            NLEI3    ,NLEI4    ,NLEI6    ,NLEI7    ,LADER
      USE YOMCT0   , ONLY : LIOFOU1  ,LIOFOU15 ,LRPOLE
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SP7VOR   ,SP7DIV   ,SPHV     ,SP5HV    ,SP7HV    ,
     &            SPSV     ,SP5SV    ,SP7SV    ,SPSP     ,SP5SP    ,
     &            SP7SP    ,SPOR
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
      USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
      USE YOMSENS  , ONLY : LOROCTV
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
!         LTPOLEAD- special computations for the pole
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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PIA(NLEI1,NLEI2),           PLEPO(0:NLEI3,NLEI4)
      REAL PEPSNM(0:NTMAX+2)
      REAL PSOA1(0:NLEI3,NLEI2),       PAOA1(0:NLEI3,NLEI2)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL PBUF(KLENB,NDGL)
      REAL ZSP0(NSPEC2)

      CHARACTER*1 CDCONF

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


!*       6.    RECOMBINATION SYMMETRIC/ANTISYMMETRIC PART.
!              --------------------------------------------

      LLDERR=LLE(CDCONF,'F')
      LLPOLE=LRPOLE.AND.NDGSA.LT.1
      LLABC=CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'
      LLDEF=CDCONF.EQ.'D'.OR.CDCONF.EQ.'E'.OR.CDCONF.EQ.'F'
      LLGHI=CDCONF.EQ.'G'.OR.CDCONF.EQ.'H'.OR.CDCONF.EQ.'I'
      LLJKL=CDCONF.EQ.'J'.OR.CDCONF.EQ.'K'.OR.CDCONF.EQ.'L'

      IF(LLABC.OR.LLGHI) THEN
        LLIO=LIOFOU1
        LLTRAJ=.FALSE.
        CALL ASRE1AD(LLDERR,LLIO,KM,KMLOC,NSTAGT0B,PAOA1,PSOA1,
     &    GT0BUF,NLENGT0B,KLENB,PBUF,LLTRAJ,LOROCTV)
      ELSEIF(LLDEF.OR.LLJKL) THEN
        LLIO=LIOFOU15
        LLTRAJ=.TRUE.
        CALL ASRE1AD(LLDERR,LLIO,KM,KMLOC,NSTAGT5B,PAOA1,PSOA1,
     &    GT5BUF,NLENGT5B,KLENB,PBUF,LLTRAJ,.FALSE.)
      ELSE
        CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
      ENDIF

!     ------------------------------------------------------------------

!*       5.    COMPUTATIONS FOR THE POLE.
!              --------------------------

!     IF(LLPOLE) THEN
!       CALL LTPOLEAD(LLDERR,KM,PIA,PAOA1,PSOA1,PAOA2,PSOA2)
!     ENDIF

!     ------------------------------------------------------------------


!*       4.    INVERSE LEGENDRE TRANSFORM.
!              ---------------------------

      IF(LADER.AND..NOT.LLDERR) THEN
        ISTA=4*NFLEVL+1
        IFC=2*NFLEVL*(4+NFTHER+NFPASS)+2*NPSP-ISTA+1
        IF(LOROCTV)THEN
          IFC=IFC+4
        ENDIF
      ELSE
        ISTA=NLEI6+1
        IFC=NLEI7
      ENDIF

      PIA(:,:)=0.0

      CALL LEINVAD(KM,IFC,PIA(1,ISTA),PAOA1(0,ISTA),PSOA1(0,ISTA),
     &             PLEPO)

!     ------------------------------------------------------------------

!*       3.    SPECTRAL COMPUTATIONS FOR U,V AND DERIVATIVES.
!              ----------------------------------------------

      CALL LTSPC1AD(LLDERR,LOROCTV,KM,PEPSNM,PIA)



!     ------------------------------------------------------------------

!*       2.    PREPARE SPECTRAL FIELDS.
!              ------------------------

      LLADGJ=CDCONF.EQ.'A'.OR.CDCONF.EQ.'D'.OR.CDCONF.EQ.'G'.OR.
     &       CDCONF.EQ.'J'
      LLBEHK=CDCONF.EQ.'B'.OR.CDCONF.EQ.'E'.OR.CDCONF.EQ.'H'.OR.
     &       CDCONF.EQ.'K'
      LLCFIL=CDCONF.EQ.'C'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'I'.OR.
     &       CDCONF.EQ.'L'

      IF(LLADGJ) THEN
        CALL PRFI1AD(LOROCTV,KM,PIA,SPVOR,SPDIV,SPHV,SPSV,SPSP,SPOR)
      ELSEIF(LLBEHK) THEN
        CALL PRFI1AD(.FALSE.,KM,PIA,SP5VOR,SP5DIV,SP5HV,SP5SV,SP5SP,
     &                              ZSP0)
      ELSEIF(LLCFIL)THEN
        CALL PRFI1AD(.FALSE.,KM,PIA,SP7VOR,SP7DIV,SP7HV,SP7SV,SP7SP,
     &                              ZSP0)
      ELSE
        CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTINVAD
