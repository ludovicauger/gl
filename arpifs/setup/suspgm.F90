SUBROUTINE SUSPGM(KNSMAX,KULOUT,PSTRET,KSE0,PD,PE)

#ifdef DOC

!**** *SUSPGM*   - Initialisation of coefficients allowing spectral
!                  multiplication by the mapping factor M.

!     Purpose.    Initialisation of coefficients PD,PE allowing spectral
!     --------    multiplication by the mapping factor M.

!     (M*SPX)(m,n)=+PE(m,n-1)*SPX(m,n-1)
!                  +PD(m,n  )*SPX(m,n  )
!                  +PE(m,n  )*SPX(m,n+1)
!     M = 0.5(c+1/c) + 0.5 (c-1/c) mu
!     (mu = sinus of latitude)

!**   Interface.
!     ----------
!        *CALL* *SUSPGM( ... )

!        Explicit arguments :
!        --------------------
!        INPUT:
!         KNSMAX:    - Troncature.
!         KULOUT:    - Output logical unit.
!         PSTRET:    - Stretching coefficient.
!         KSE0:      - Index array (see NSE0 in YOMLAP, SULAP) for
!                      storing output coefficients.

!        OUTPUT:
!         PD,PE:     - Coefficients to be computed (see above).

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation about horizontal diffusion.

!     Externals.
!     ----------
!        None.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD: DEC 2003.

!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRET
INTEGER(KIND=JPIM),INTENT(IN)    :: KSE0(0:KNSMAX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD((KNSMAX+1)*(KNSMAX+2)/2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PE((KNSMAX+1)*(KNSMAX+2)/2) 

!      ----------------------------------------------------------------

REAL(KIND=JPRB) :: ZEE(0:KNSMAX+2)

INTEGER(KIND=JPIM) :: ISE, ISE0, JM, JN

REAL(KIND=JPRB) :: ZM2, ZN2
REAL(KIND=JPRB) :: ZGMRA0 
REAL(KIND=JPRB) :: ZGMRA1 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUSPGM',0,ZHOOK_HANDLE)

!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF PD,PE.
!              ---------------------

WRITE (KULOUT,*)
WRITE (KULOUT,'(A)') ' ROUTINE SUSPGM:'

ZGMRA0=0.5_JPRB*(PSTRET + 1.0_JPRB/PSTRET)
ZGMRA1=0.5_JPRB*(PSTRET - 1.0_JPRB/PSTRET)

DO JM=0,KNSMAX
  ZM2=REAL(JM*JM,JPRB)
  DO JN=JM,KNSMAX+2
    ZN2=REAL(JN*JN,JPRB)
    ZEE(JN)=SQRT(MAX(0.0_JPRB,(ZN2-ZM2)/(4._JPRB*ZN2-1.0_JPRB)))
  ENDDO
  ISE0=KSE0(JM)
  DO JN=JM,KNSMAX
    ISE=ISE0+JN+1-JM
    PD(ISE)=ZGMRA0
  ENDDO
  DO JN=JM,KNSMAX-1
    ISE=ISE0+JN+1-JM
    PE(ISE)=ZGMRA1*ZEE(JN+1)
  ENDDO
  ISE=ISE0+KNSMAX+1-JM
  PE(ISE)=0.0_JPRB
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSPGM',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPGM

