SUBROUTINE LEGVINAD(KM,KMLOC,KFLSUR,KFIELD,PSPVOR,PSPDIV,PREELU,&
                    &PREELV,PLPBUF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NSPEC2   ,NTMAX    ,&
            &NLEI1    ,NLEI2    ,NLEI3    ,NLEI4
USE YOMLEG   , ONLY : RACTHE
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
USE YOMGEM   , ONLY : NDGLU    ,NBDYSZ

#ifdef DOC

!**** *LEGVINAD -  Inverse Legendre transform for winds, adjoint

!     Purpose.
!     --------
!     To go from vorticity/divergence in spectral space to u and v
!     in Fourier space.

!**   Interface.
!     ----------
!     *CALL* LEGVINAD(...)

!        Explicit arguments :
!        --------------------
!           KM                         : zonal wave number
!           KMLOC                      : local numbering of zonal wave number
!           KFLSUR                     : first dimension of spctral arrays
!           KFIELD                     : number of fields to be transformed
!           PSPVOR                     : spectral vorticity (input)
!           PSPDIV                     : spectral divergence(input)
!           PREELU                     : fourier space u wind (output)
!           PREELV                     : fourier space v wind (output)
!           PLPBUF(NBLIOLP,NIOBFLP)    : IO buffer

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        F. Bouttier   created 95-04-13 according to LEGVIN and LTINVAD
!        L.Isaksen    modified 95-06-06 Reordering of spectral arrays
!        MPP Group    modified 95-10-01 Adapted for Message Passing
!        M.Hamrud     modified 95-12-22 Change of PREELx layout
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of dummy argument LDPOLE, and code under LDPOLE.
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KFLSUR
INTEGER_M :: KM
INTEGER_M :: KMLOC



!     ------------------------------------------------------------------
REAL_B :: PSPVOR(KFLSUR,NSPEC2),   PSPDIV(KFLSUR,NSPEC2)
REAL_B :: PREELU(NBDYSZ,KFIELD)
REAL_B :: PREELV(NBDYSZ,KFIELD)
REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: ZLEPO(0:NLEI3,NLEI4),    ZEPSNM(0:NTMAX+2)
REAL_B :: ZIA(NLEI1,8*KFIELD)
REAL_B :: ZSOA(NLEI2,0:NLEI3),  ZAOA(NLEI2,0:NLEI3)
REAL_B :: ZBUF(1,NDGL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IFC, IFIRST, ILAST, ISL, ISTA, IU, IV, IVOR, J, JGL


INTERFACE
#include "prfi1bad.h"
END INTERFACE

!     ------------------------------------------------------------------

!*        1.    LEGENDRE POLYNOMIALS AND EPSNM.
!               -------------------------------

CALL PRLE1(KM,ZLEPO,PLPBUF)

CALL PREPSNM(KM,KMLOC,ZEPSNM)

!     ------------------------------------------------------------------

!*       5.    DIVISION BY A*COS(THETA) SYMMETRIC/ANTISYMMETRIC RECOMBINATION.
!              --------------------------------------

!*       5.2   ASSYMETRIC/SYMMETRIC RECOMBINATION.
CALL ASRE1BOAD(KFIELD,KM,ZAOA,ZSOA,PREELU)
IV=2*KFIELD+1
CALL ASRE1BOAD(KFIELD,KM,ZAOA(IV,0),ZSOA(IV,0),PREELV)

!*       5.1   DIVISON BY A*COS(THETA)
ISL=NDGNH-NDGLU(KM)+1
ISL=MAX(ISL,1)
DO JGL=ISL,NDGNH
  DO J=1,4*KFIELD
    ZAOA(J,JGL)=ZAOA(J,JGL)*RACTHE(JGL)
    ZSOA(J,JGL)=ZSOA(J,JGL)*RACTHE(JGL)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       4.    INVERSE LEGENDRE TRANSFORM.
!              ---------------------------

ISTA=4*KFIELD+1
IFC=4*KFIELD
CALL LEINVAD(KM,IFC,ZIA(1,ISTA),ZAOA,ZSOA,ZLEPO)

!     ------------------------------------------------------------------

!*       3.    COMPUTE U AND V IN SPECTRAL SPACE.
!              ----------------------------------

IVOR=1
IDIV=2*KFIELD+1
IU  =4*KFIELD+1
IV  =6*KFIELD+1
CALL VDTUVAD(KM,KFIELD,ZEPSNM,ZIA(1,IVOR),ZIA(1,IDIV),ZIA(1,IU),ZIA(1,IV))

!     ------------------------------------------------------------------

!*       2.    PREPARE THE FIELDS.
!              -------------------

IFIRST=1
ILAST=KFIELD
CALL PRFI1BAD(KM,ZIA(1,1),PSPVOR,IFIRST,ILAST)
IDIV=2*KFIELD+1
CALL PRFI1BAD(KM,ZIA(1,IDIV),PSPDIV,IFIRST,ILAST)
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LEGVINAD
