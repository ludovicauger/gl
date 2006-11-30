SUBROUTINE SIMPXICO(KM,KSMAX,KFLEV,KFLSUR,PDENIM,  &
 & PFPLUS,PFMINUS,PSIVP,PRLAPIN,PY,PX)  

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

!      INTEGER ARGUMENTS

INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDENIM(KM:KSMAX+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLUS(KM:KSMAX+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFMINUS(KM:KSMAX+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIVP(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRLAPIN(0:KSMAX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PY(KFLSUR,2,KM:KSMAX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PX(KFLSUR,2,KM:KSMAX) 
!     INPUT:
!     OUTPUT:
!     WORK ARRAY:
REAL(KIND=JPRB) :: ZWORK(KFLSUR,KM:KSMAX)

REAL(KIND=JPRB) :: ZGAM,ZSUPR,ZGAMMA,ZMU,ZSUBR,&
 & ZGR,ZGI,ZWR  


INTEGER(KIND=JPIM) :: ITIMES,JLPAR,ILO,IHI,JN,JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

!*       1.    FILL IN ZERO PARTS IF NEEDED
!              ----------------------------
IF (LHOOK) CALL DR_HOOK('SIMPXICO',0,ZHOOK_HANDLE)
IF (KM == 0) THEN
  PY(:,2,KM:KSMAX)=0.0
  PX(:,1,KM)=0.0
  PX(:,2,KM:KSMAX)=0.0
ENDIF

!     Solve "even" tridiagonal systems, then "odd" ones

IF (KM == KSMAX) THEN
  ITIMES=1
ELSE
  ITIMES=2
ENDIF

ODD_EVEN_LOOP : DO JLPAR=1,ITIMES

!       ----------------------------------------------------------------

!*       2.    FORWARD SWEEP
!              -------------

  ILO=KM+JLPAR-1
  IF (KM == 0.AND.JLPAR == 1) ILO=2
  ZGAM=PDENIM(ILO+1)*PFPLUS(ILO)*PFMINUS(ILO+1)
  IF (KM == 0.OR.JLPAR == 2) THEN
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
     & +PDENIM(JN+1)*PFPLUS(JN)*PFMINUS(JN+1)  
    ZSUPR=PDENIM(JN+1)*PFPLUS(JN)*PFPLUS(JN+1)
    ZSUBR=PDENIM(JN-1)*PFMINUS(JN-1)*PFMINUS(JN)
    DO JLEV=1,KFLEV
      ZGAMMA=ZGAM-4.E-10*PRLAPIN(JN)+PSIVP(JLEV)&
       & +ZSUBR*ZWORK(JLEV,JN-2)  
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

IF (LHOOK) CALL DR_HOOK('SIMPXICO',1,ZHOOK_HANDLE)
END SUBROUTINE SIMPXICO

