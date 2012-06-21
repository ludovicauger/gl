SUBROUTINE SULEG(PNM)


#include "tsmbkind.h"
#include "hugekind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULLEG
USE YOMCT0B  , ONLY : LECMWF
USE YOMCST   , ONLY : RPI      ,RA
USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGENG   ,&
            &NSMAX    ,NTMAX    ,NLEI3    ,&
            &NUMP     ,NSPOLEG
USE YOMLEG   , ONLY : RW       ,RMU      ,R1MU2    ,&
            &R1MUI    ,R1MUA    ,RSQM2    ,R1QM2    ,RACTHE   ,&
            &RLATIG   ,LRELEG   ,&
            &LWRLEG
USE YOMLAP   , ONLY : MYMS
USE YOMIOS   , ONLY : NLEI3D   ,NSPOLEGD
USE YOMMP    , ONLY : MYSETA

#ifdef DOC

!**** *SULEG * - initialize the Legendre polynomials

!     Purpose.
!     --------
!           Initialize COMMON YOMLEG

!**   Interface.
!     ----------
!        *CALL* *SULEG*

!        Explicit arguments :
!        --------------------
!               PNM : Leg. polynomials for internal IO's

!        Implicit arguments :
!        --------------------
!              COMMON YOMLEG

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        SUGAW  (Gaussian latitudes)
!        SUPOLM (polynomials)
!        LFI routines for external IO's
!        Called by SUGEM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        MODIFICATION : 91-04  J.M. Piriou:
!                       - Read gaussian latitudes and PNM on LFI
!                       - If file missing, computes
!                       91-04 M.Hamrud:
!                       - IO Scheme introduced
!        MODIFICATION : 91-07-03 P.Courtier suppress derivatives
!        MODIFICATION : 91-07-03 P.Courtier computes RATATH and RACTHE
!        MODIFICATION : 91-07-03 P.Courtier change upper limit (NSMAX+1)
!        MODIFICATION : 91-07-03 P.Courtier change ordering
!     Order of the PNM in the file, as in the model :
!         - increasing wave numbers m
!         - for a given m, from n=NSMAX+1 to m
!        MODIFICATION : 92-07-02 R. Bubnova: shift RATATH calculation
!                                            to SUGEM1
!        MODIFICATION : 92-12-17 P.Courtier multitask computations
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        MODIFICATION : 93-03-19 D.Giard : n <= NTMAX
!        K. YESSAD    : 93-05-11 : DLMU --> global array DRMU(NDGSAG:NDGENG).
!                       (not stored currently on LFI files).
!        MODIFICATION : 94-02-03 R. El Khatib : subroutine SULEG2 to write out
!                       the Leg. polynomials on workfile or LFI file
!        Modification : 94-08-31 M. Tolstykh: Setup for CUD interpolation
!        Modified by K. YESSAD (MARCH 1995): Extra-latitudes computations
!                 according to value of NDGSUR and LRPOLE only.
!                 + change fancy loop numbering.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of code under LRPOLE.
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'nrlatx', 'nindlat' and 'rdllat' become useless.
!         - 'ndgl' becomes 'ndglg'.
!         - 'ndgsa' becomes 'ndgsag'.
!         - 'ndgen' becomes 'ndgeng'.
!     ------------------------------------------------------------------

#endif


IMPLICIT NONE


#include "namleg.h"
!     ------------------------------------------------------------------

REAL_H :: DLSTRET

!     ------------------------------------------------------------------
CHARACTER CLLFI *10
CHARACTER CLART *16
REAL_B :: PNM(NLEI3D,NSPOLEGD)
REAL_B,ALLOCATABLE :: ZPNMG(:,:)
#include "fcdble.h"
!     ------------------------------------------------------------------

INTEGER_M :: KKN, KKM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDT, IGLLOC, ILONG, IMLOC, INBARI, INM, IREP,&
             &JGL, JGLSUR, JJ, JM, JMLOC, JN, JNM, JROC

!     LOCAL REAL SCALARS
REAL_B :: ZINVLAT, ZLAT, ZLATD, ZSC

INTERFACE
#include "trans_inq.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       0.    Some initializations.
!              ---------------------





!     ------------------------------------------------------------------

!*       1.    Initialize YOMLEG.
!              ------------------

!*       1.1 SET DEFAULT VALUES.

!        1.1.1 Set implicit default values

LRELEG=.FALSE.
LWRLEG=.FALSE.

!        1.1.2 Modify default values according to LECMWF


IF (LECMWF) THEN
ELSE
ENDIF


!*       1.2 READ NAMELIST.
CALL POSNAM(NULNAM,'NAMLEG')
READ(NULNAM,NAMLEG)
IF(LRELEG)THEN
  LWRLEG=.FALSE.
ENDIF
IF(LRELEG .OR. LWRLEG) THEN
! DOES ANYONE USE THIS? /MH
  CALL ABOR1('LRELEG AND LWRLEG TRUE NO LONGER SUPPORTED')
ENDIF
!     ------------------------------------------------------------------

!*       2.    If yes, read.
!              -------------


!IF (LRELEG) THEN
!  WRITE(UNIT=CLLFI,FMT='(''PNM'',I3.3,''_'',I3.3)') NTMAX,NSMAX
!  WRITE(UNIT=NULOUT,FMT='('' LEGENDRE POLYNOMIALS READ ON FILE '')')

!*       2.1   Gaussian latitudes, weights and related quantities
!  CALL LFIOUV(IREP,NULLEG,.TRUE.,CLLFI,'OLD',.TRUE.,.FALSE.,0,31,INBARI)
!  ILONG=NDGLG
!  CLART='LATITUDES       '
!  CALL LFILEC(IREP,NULLEG,CLART,RLATIG(1),ILONG)
!  CLART='POIDS.QUADRATURE'
!  CALL LFILEC(IREP,NULLEG,CLART,RW(1),ILONG)
!  CLART='SIN.LATITUDES   '
!  CALL LFILEC(IREP,NULLEG,CLART,RMU(1),ILONG)
!  CLART='COS.LATITUDES   '
!  CALL LFILEC(IREP,NULLEG,CLART,RSQM2(1),ILONG)
!  CLART='COS2.LATITUDES  '
!  CALL LFILEC(IREP,NULLEG,CLART,R1MU2(1),ILONG)
!  CLART='1/COS.LATITUDES '
!  CALL LFILEC(IREP,NULLEG,CLART,R1QM2(1),ILONG)
!  CLART='1/COS2.LATITUDES'
!  CALL LFILEC(IREP,NULLEG,CLART,R1MUI(1),ILONG)
!  CLART='1/RCO2.LATITUDES'
!  CALL LFILEC(IREP,NULLEG,CLART,R1MUA(1),ILONG)
!  CLART='1/RSI.LATITUDES '
!  CALL LFILEC(IREP,NULLEG,CLART,RACTHE(1),ILONG)

!*    2.2 Legendre Polynomials
!  ILONG=NLEI3*NSPOLEG
!  CLART='LEGENDRE POLY.  '
!  ALLOCATE(ZPNMG(NLEI3,NSPOLEGD))
!  ZPNMG=0._JPRB
!  CALL LFILEC(IREP,NULLEG,CLART,ZPNMG,ILONG)

!*    2.3 Close the files
!  CALL LFIFER(IREP,NULLEG,'KEEP')

!  DO JGL=NLATLS(MYSETA),NLATLE(MYSETA)
!    IGLLOC = JGL-NLATLS(MYSETA)+1
!    DO JN=1,NSPOLEGD
!      PNM(IGLLOC,JN)=ZPNMG(JGL,JN)
!    ENDDO
!  ENDDO
!  IF (ALLOCATED(ZPNMG))  DEALLOCATE(ZPNMG)
!     ------------------------------------------------------------------

!*       3.    ELSE, compute.
!              --------------


!ELSE


!*       3.1   Gaussian latitudes and weights
  CALL TRANS_INQ(PMU=RMU(1:),PGW=RW)

!*       3.2   Computes related arrays
  DO JGL=1,NDGLG
    R1MU2(JGL) = _ONE_ - RMU(JGL)*RMU(JGL)
    R1MUI(JGL) = _ONE_/(_ONE_ - RMU(JGL)*RMU(JGL))
    R1MUA(JGL) = _ONE_/(_ONE_ - RMU(JGL)*RMU(JGL))/RA
    RSQM2(JGL) = SQRT(_ONE_ - RMU(JGL)*RMU(JGL))
    R1QM2(JGL) = _ONE_/SQRT(_ONE_ - RMU(JGL)*RMU(JGL))
    RACTHE(JGL) = _ONE_/SQRT(_ONE_ - RMU(JGL)*RMU(JGL))/RA
    RLATIG(JGL) = ASIN(RMU(JGL))
  ENDDO

!ENDIF
!     ------------------------------------------------------------------

!*       4.    Computes poles values.
!              ---------------------


IF(NDGSUR >= 1)THEN

!DIR$ IVDEP
!OCL NOVREC
  DO JGLSUR=1,NDGSUR
    RMU(1-JGLSUR)=RMU(JGLSUR)
    R1MU2(1-JGLSUR)=R1MU2(JGLSUR)
    R1MUI(1-JGLSUR)=R1MUI(JGLSUR)
    R1MUA(1-JGLSUR)=R1MUA(JGLSUR)
    RSQM2(1-JGLSUR)=RSQM2(JGLSUR)
    R1QM2(1-JGLSUR)=R1QM2(JGLSUR)
    RACTHE(1-JGLSUR)=RACTHE(JGLSUR)
    RLATIG(1-JGLSUR)=RPI-RLATIG(JGLSUR)
  ENDDO

!DIR$ IVDEP
!OCL NOVREC
  DO JGLSUR=1,NDGSUR
    RMU(NDGLG+JGLSUR)=RMU(NDGLG+1-JGLSUR)
    R1MU2(NDGLG+JGLSUR)=R1MU2(NDGLG+1-JGLSUR)
    R1MUI(NDGLG+JGLSUR)=R1MUI(NDGLG+1-JGLSUR)
    R1MUA(NDGLG+JGLSUR)=R1MUA(NDGLG+1-JGLSUR)
    RSQM2(NDGLG+JGLSUR)=RSQM2(NDGLG+1-JGLSUR)
    R1QM2(NDGLG+JGLSUR)=R1QM2(NDGLG+1-JGLSUR)
    RACTHE(NDGLG+JGLSUR)=RACTHE(NDGLG+1-JGLSUR)
    RLATIG(NDGLG+JGLSUR)=-RPI-RLATIG(NDGLG+1-JGLSUR)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SULEG

