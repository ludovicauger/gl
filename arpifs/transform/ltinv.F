      SUBROUTINE LTINV(CDCONF,KM,KMLOC,PIA,PIATC
     &                ,PLEPO,PEPSNM,PSOA1,PAOA1,PSOATC1,PAOATC1,PLPBUF
     &                ,KLENB,KLENTCB,PBUF)


      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NFLEVL   ,
     &            NFTHER   ,NFPASS   ,NSMAX    ,NTCMAX   ,NTMAX    ,
     &            NLEI1    ,NLEI2    ,NLEI3    ,NLEI4    ,NLEI6    ,
     &            NLEI7    ,NLEITC1  ,NLEITC2  ,NLEITC4  ,LADER
      USE YOMCT0   , ONLY : LIOFOU1  ,LIOFOU15 ,LRPOLE   ,LRETC
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SP7VOR   ,SP7DIV   ,SPHV     ,SP5HV    ,SP7HV    ,
     &            SPSV     ,SP5SV    ,SP7SV    ,SPSP     ,SP5SP    ,
     &            SP7SP
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
      USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
      USE YOMPOLE  , ONLY : RPOLE0   ,RPOLE1   ,RPOLE2   ,RPOLE05  ,
     &            RPOLE15  ,RPOLE25
      USE YOMFP4   , ONLY : NGT0FPB
      USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
      USE YOMMP    , ONLY : NPSP
      USE YOMGEM   , ONLY : NDGLU
      USE YOMSPTC  , ONLY : SPRAB3C  ,SPRAB4C  ,SPRAB6C  ,SPRAB3N  ,
     &            SPRAB4N  ,SPRAB6N  ,SPRAT1C  ,SPRAT2C  ,SPRAT3C  ,
     &            SPRAT4C  ,SPRAT5C  ,SPRAT1N  ,SPRAT2N  ,SPRAT3N  ,
     &            SPRAT4N  ,SPRAT5N  ,SPCOR    ,SPAC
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
!         LTPOLE  - special computations for the pole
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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PIA(NLEI1,NLEI2)
      REAL PIATC(NLEITC1,NLEITC2)
      REAL PLEPO(0:NLEI3,NLEI4)
      REAL PEPSNM(0:NTMAX+2)
      REAL PSOA1(0:NLEI3,NLEI2),       PAOA1(0:NLEI3,NLEI2)
      REAL PSOATC1(0:NLEI3,NLEITC2),   PAOATC1(0:NLEI3,NLEITC2)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL PBUF(KLENB,NDGL)

      CHARACTER*1 CDCONF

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

      LLADGJ=CDCONF.EQ.'A'.OR.CDCONF.EQ.'D'.OR.CDCONF.EQ.'G'.OR.
     &       CDCONF.EQ.'J'.OR.CDCONF.EQ.'M'
      LLBEHK=CDCONF.EQ.'B'.OR.CDCONF.EQ.'E'.OR.CDCONF.EQ.'H'.OR.
     &       CDCONF.EQ.'K'
      LLCFIL=CDCONF.EQ.'C'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'I'.OR.
     &       CDCONF.EQ.'L'
      LLRETC=LRETC.AND.(CDCONF.EQ.'A'.OR.CDCONF.EQ.'E').AND.
     &       (KM.LE.NTCMAX)

      IF(LLADGJ) THEN
        CALL PRFI1(KM,PIA,SPVOR,SPDIV,SPHV,SPSV,SPSP)
      ELSEIF(LLBEHK) THEN
        CALL PRFI1(KM,PIA,SP5VOR,SP5DIV,SP5HV,SP5SV,SP5SP)
      ELSEIF(LLCFIL)THEN
        CALL PRFI1(KM,PIA,SP7VOR,SP7DIV,SP7HV,SP7SV,SP7SP)
      ELSEIF(CDCONF.EQ.'P') THEN
        CALL PRFIP(KM,PIA)
      ELSE
        CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
      ENDIF

      IF(LLRETC) THEN
        CALL PRFITC1(KM
     &   ,SPRAB3C,SPRAB4C,SPRAB6C,SPRAB3N,SPRAB4N,SPRAB6N
     &   ,SPRAT1C,SPRAT2C,SPRAT3C,SPRAT4C,SPRAT5C
     &   ,SPRAT1N,SPRAT2N,SPRAT3N,SPRAT4N,SPRAT5N
     &   ,SPCOR,SPAC,PIATC)
      ENDIF

!     ------------------------------------------------------------------

!*       3.    SPECTRAL COMPUTATIONS FOR U,V AND DERIVATIVES.
!              ----------------------------------------------

      CALL LTSPC1(CDCONF,KM,PEPSNM,PIA)

!     LLRETC=.T.: derivatives are useless.

!     ------------------------------------------------------------------


!*       4.    INVERSE LEGENDRE TRANSFORM.
!              ---------------------------

      IF (CDCONF.NE.'P') THEN
        LLDERR=LLE(CDCONF,'F')
        IF(LADER.AND..NOT.LLDERR) THEN
          ISTA=4*NFLEVL+1
          IFC=2*NFLEVL*(4+NFTHER+NFPASS)+2*NPSP-ISTA+1
          IF(LOROCTV)THEN
            IFC=IFC+4
          ENDIF
        ELSE
          ISTA=NLEI6+1
          IF(LOROCTV)THEN
            IFC=NLEI7-4
          ELSE
            IFC=NLEI7
          ENDIF
        ENDIF
      ELSE
        IF (LFIT3) THEN
          ISTA=4*NLEVUMOM+1
        ELSE
          ISTA=1
        ENDIF
        IFC=2*NGT0FPB
      ENDIF

      CALL LEINV(KM,IFC,PIA(1,ISTA),PAOA1(0,ISTA),PSOA1(0,ISTA),
     &            PLEPO)

      IF (LLRETC) THEN
        IFCTC=NLEITC2
        IDGLU=NDGLU(KM)
        CALL LETCINV(KM,IFCTC,NTCMAX,NDGNH,NLEITC1,NLEI3,NLEITC4
     &   ,IDGLU
     &   ,PLEPO(0,1+(NSMAX-NTCMAX)),PIATC,PAOATC1,PSOATC1)
      ENDIF

!     ------------------------------------------------------------------


!*       5.    COMPUTATIONS FOR THE POLE.
!              --------------------------


      LLABC=CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'
      LLDEF=CDCONF.EQ.'D'.OR.CDCONF.EQ.'E'.OR.CDCONF.EQ.'F'
      LLGHI=CDCONF.EQ.'G'.OR.CDCONF.EQ.'H'.OR.CDCONF.EQ.'I'
      LLJKL=CDCONF.EQ.'J'.OR.CDCONF.EQ.'K'.OR.CDCONF.EQ.'L'

      LLPOLE=LRPOLE.AND.NDGSA.LT.1
      IF(LLPOLE) THEN

!***   N.B. THE USE OF SPECIFIC ELEMENT OF THE RPOLE.. ARRAYS
!           IS NECESSARY TO AVOID PROBLEMS WITH POINTER ARRAYS
!           IN CONJUNCTION WITH MULTI-TASKING (ALT. INTERFACE BLOCK)

        IF(LLABC.OR.LLGHI) THEN
          CALL LTPOLE(LLDERR,KM,PIA,
     &    RPOLE0(1,1),RPOLE1(1,1),RPOLE2(1,1))
        ELSEIF(LLDEF.OR.LLJKL) THEN
          CALL LTPOLE(LLDERR,KM,PIA,
     &    RPOLE05(1,1),RPOLE15(1,1),RPOLE25(1,1))
!       ELSEIF(CDCONF.EQ.'M') THEN
!         CALL LTPOLE(LLDERR,KM,PIA,
!     &   RPOLE01(1,1),RPOLE11(1,1),RPOLE21(1,1))
        ELSEIF(CDCONF.NE.'P') THEN
          CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
        ENDIF
      ENDIF

!     LRPOLE=.T. not coded for option LLRETC=.T.

!     ------------------------------------------------------------------

!*       6.    RECOMBINATION SYMMETRIC/ANTISYMMETRIC PART.
!              --------------------------------------------


      IF(LLABC.OR.LLGHI.OR.(CDCONF.EQ.'P')) THEN
        LLIO=LIOFOU1
        LLTRAJ=.FALSE.
        CALL ASRE1(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,PAOA1,PSOA1,
     &   GT0BUF,NLENGT0B,KLENB,PBUF,LLTRAJ)
      ELSEIF(LLDEF.OR.LLJKL) THEN
        LLIO=LIOFOU15
        LLTRAJ=.TRUE.
        CALL ASRE1(CDCONF,LLIO,KM,KMLOC,NSTAGT5B,PAOA1,PSOA1,
     &   GT5BUF,NLENGT5B,KLENB,PBUF,LLTRAJ)
      ELSEIF(CDCONF.EQ.'M') THEN
        LLIO=.FALSE.
        LLTRAJ=.FALSE.
        CALL ASRE1(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,PAOA1,PSOA1,
     &   GT0BUF,NLENGT0B,KLENB,PBUF,LLTRAJ)
      ELSE
        CALL ABOR1(' LTINV - CONFIGURATION NOT SUPPORTED ')
      ENDIF

      IF (LLRETC) THEN
!        ------------------------
!        IO scheme not yet coded.
        LLIO=.FALSE.
!        ------------------------
        CALL ASRETC1(LLIO,KM,NSTAGTCB,KLENTCB,NLENGTCB
     &   ,PAOATC1,PSOATC1,GTCBUF,ZTCBUF)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTINV
