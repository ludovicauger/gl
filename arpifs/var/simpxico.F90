SUBROUTINE SIMPXICO(KM,KSMAX,KFLEV,KFLSUR,PDENIM,&  
 &                  PFPLUS,PFMINUS,PSIVP,PRLAPIN,PY,PX)


!**** *SIMPXICO* - Resolution of the set of complex pentadiagonal systems
!                  generated in the case of implicit Coriolis terms

!     Purpose.    Resolution of a set of complex pentadiagonal systems.
!                 Modified to give solution of omega equation.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SIMPXICO(KM,KSMAX,KFLEV,KFLSUR,PALPHA,PDENIM,
!                         PFPLUS,PFMINUS,PSIVP,PRLAPIN,PY,PX)

!        Explicit arguments :
!        --------------------
!         KM :        - Zonal wavenumber                            (input)
!         KSMAX :     - Truncation limit                            (input)
!         KFLEV :     - Number of levels                            (input)
!         KFLSUR :    - Surdimension corresponding to KFLEV         (input)
!         PALPHA :    - Help array                                  (input)
!         PDENIM :    - Help array                                  (input)
!         PFPLUS :    - Help array                                  (input)
!         PFMINUS :   - Help array                                  (input)
!         PSIVP :     - Eigenvalues of vertical structure matrix    (input)
!         PRLAPIN :   - Eigenvalues of inverse Laplacian            (input)
!         PY:         - known vector.                               (input)
!         PX:         - unknown vector.                             (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.
!        Called by SPC.  

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        C. TEMPERTON 94/06/28

!     Modifications.
!     --------------
!       L. Isaksen 96-12-12 : Spectral data layout changed
!       M. Cullen  99-05-20 : Modified from SIMPLICO to solve equation
!         required for balance operator
!       O.Spaniel    : 03-04-15 cleaning-ordering of declaration

!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE

!      INTEGER ARGUMENTS

INTEGER_M KM,KSMAX,KFLEV,KFLSUR

!     INPUT:
REAL_B PDENIM(KM:KSMAX+1)
REAL_B PFPLUS(KM:KSMAX+1)
REAL_B PFMINUS(KM:KSMAX+1)
REAL_B PSIVP(KFLEV)
REAL_B PRLAPIN(0:KSMAX)
REAL_B PY(KFLSUR,2,KM:KSMAX)
!     OUTPUT:
REAL_B PX(KFLSUR,2,KM:KSMAX)
!     WORK ARRAY:
REAL_B ZWORK(KFLSUR,KM:KSMAX)

!  LOCAL REALS
REAL_B ZGAM,ZSUPR,ZGAMMA,ZMU,ZSUBR,&
 & ZGR,ZGI,ZWR

!  LOCAL INTEGERS

INTEGER_M ITIMES,JLPAR,ILO,IHI,JN,JLEV

!      ----------------------------------------------------------------

!*       1.    FILL IN ZERO PARTS IF NEEDED
!              ----------------------------
IF (KM.EQ.0) THEN
  PY(:,2,KM:KSMAX)=0.0
  PX(:,1,KM)=0.0
  PX(:,2,KM:KSMAX)=0.0
ENDIF

!     Solve "even" tridiagonal systems, then "odd" ones

IF (KM.EQ.KSMAX) THEN
  ITIMES=1
ELSE
  ITIMES=2
ENDIF

ODD_EVEN_LOOP : DO JLPAR=1,ITIMES

!       ----------------------------------------------------------------

!*       2.    FORWARD SWEEP
!              -------------

  ILO=KM+JLPAR-1
  IF (KM.EQ.0.AND.JLPAR.EQ.1) ILO=2
  ZGAM=PDENIM(ILO+1)*PFPLUS(ILO)*PFMINUS(ILO+1)
  IF (KM.EQ.0.OR.JLPAR.EQ.2) THEN
    ZGAM=ZGAM+PDENIM(ILO-1)*PFMINUS(ILO)*PFPLUS(ILO-1)
  ENDIF
  ZSUPR=PDENIM(ILO+1)*PFPLUS(ILO)*PFPLUS(ILO+1)
  
  DO JLEV=1,KFLEV
    ZGAMMA=ZGAM-4.E-10*PRLAPIN(ILO)+PSIVP(JLEV)
    ZMU=-1.0/ZGAMMA
    PX(JLEV,1,ILO)=ZMU*PY(JLEV,1,ILO)
    PX(JLEV,2,ILO)=ZMU*PY(JLEV,2,ILO)
    ZWORK(JLEV,ILO)=ZMU*ZSUPR
  ENDDO

  DO JN=ILO+2,KSMAX,2
    ZGAM=PDENIM(JN-1)*PFMINUS(JN)*PFPLUS(JN-1)&
     &            +PDENIM(JN+1)*PFPLUS(JN)*PFMINUS(JN+1)
    ZSUPR=PDENIM(JN+1)*PFPLUS(JN)*PFPLUS(JN+1)
    ZSUBR=PDENIM(JN-1)*PFMINUS(JN-1)*PFMINUS(JN)
    DO JLEV=1,KFLEV
      ZGAMMA=ZGAM-4.E-10*PRLAPIN(JN)+PSIVP(JLEV)&
       &             +ZSUBR*ZWORK(JLEV,JN-2)
      ZMU=-1.0/ZGAMMA
      ZGR=ZSUBR*PX(JLEV,1,JN-2)+PY(JLEV,1,JN)
      ZGI=ZSUBR*PX(JLEV,2,JN-2)+PY(JLEV,2,JN)
      PX(JLEV,1,JN)=ZMU*ZGR
      PX(JLEV,2,JN)=ZMU*ZGI
      ZWORK(JLEV,JN)=ZMU*ZSUPR
    ENDDO
  ENDDO
 
!       ----------------------------------------------------------------

!*       3.    BACKWARD SWEEP
!              --------------

  IHI=KSMAX-MOD(KSMAX-KM+JLPAR-1,2)
  DO JLEV=1,KFLEV
    PX(JLEV,1,IHI)=-PX(JLEV,1,IHI)
    PX(JLEV,2,IHI)=-PX(JLEV,2,IHI)
  ENDDO

  DO JN=IHI-2,ILO,-2
    DO JLEV=1,KFLEV
      ZWR=ZWORK(JLEV,JN)
      PX(JLEV,1,JN)=ZWR*PX(JLEV,1,JN+2) -PX(JLEV,1,JN)
      PX(JLEV,2,JN)=ZWR*PX(JLEV,2,JN+2) -PX(JLEV,2,JN)
    ENDDO
  ENDDO

ENDDO ODD_EVEN_LOOP

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SIMPXICO



