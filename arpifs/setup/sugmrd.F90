SUBROUTINE SUGMRD(LDNEWHDU,PSTRET,PSTRETE,PDGMRPC,PNEXPDH,KDGL,PMU,&
 & KULOUT,PGMRA0,PGMRA1,PGMRA2)  

#ifdef DOC

!**** *SUGMRD*   - Unified horizontal diffusion scheme.
!                  Approximation of (map factor)**r by a second order
!                  polynomial.

!     Purpose.    Approximation of (map factor)**r by a second order
!     --------    polynomial.
!                 Computes coefficients a0, a1 and a2 of this polynomial.
!                 Prints these coefficients.
!                 Prints values of this polynomial and of the (map factor)**r.
!                 Prints values of this polynomial**(1/r) and of the map factor.
!                 Subroutine used for unified horizontal diffusion scheme
!                 if variable NOPGMR of namelist NAMCT0 is 2.

!                 c is the stretching coefficient.

!                 a0, a1, a2 satisfy to:
!                 a2 + a1 + a0 = ce**r
!                 a2 - a1 + a0 = (1/c)**r
!                 -2*a2 + a1   = d
!                 "ce" and "d" are previously computed in subroutine SUGMRA.

!**   Interface.
!     ----------
!        *CALL* *SUGMRD(LDNEWHDU,PSTRET,PSTRETE,PDGMRPC,PNEXPDH,KDGL,PMU
!                      ,KULOUT,PGMRA0,PGMRA1,PGMRA2)

!        Explicit arguments :
!        --------------------
!         LDNEWHDU     - ideal (T) / approx (F) stretched diffusion (input)
!         PSTRET:      - stretching coefficient c.                  (input)
!         PSTRETE:     - value of polynomial**(1/r) at stretching   (input)
!                        pole.
!         PDGMRPC      - derivative of polynomial at contraction    (input)
!                        pole.
!         PNEXPDH:     - exponent r (> or equal 2 and not           (input)
!                        necessary integer).
!         KDGL:        - number of latitudes.                       (input)
!         PMU:         - array containing sinus of gaussian         (input)
!                        latitudes.
!         KULOUT:      - Output logical unit.                       (input)

!         PGMRA0:      - researched coefficient a0                  (output)
!         PGMRA1:      - researched coefficient a1                  (output)
!         PGMRA2:      - researched coefficient a2                  (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation about horizontal diffusion.

!     Externals.
!     ----------
!        None.
!        Called by SUDYN.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD: APRIL 1994.

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDGL 
LOGICAL           ,INTENT(IN)    :: LDNEWHDU 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRETE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDGMRPC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNEXPDH 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMU(KDGL) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMRA0 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMRA1 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMRA2 
!     INPUT:
INTEGER(KIND=JPIM) :: JGL

REAL(KIND=JPRB) :: ZA, ZA0C, ZA0D, ZA0U, ZA1C, ZA1U, ZA2C, ZA2D,&
 & ZA2U, ZB, ZGM, ZGMAP, ZGMR, ZGMRAP, ZMU  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF VALUES OF PGMRA0, PGMRA1, PGMRA2.
!              ------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGMRD',0,ZHOOK_HANDLE)
ZA0C=0.25_JPRB*PSTRETE**PNEXPDH
ZA0U=0.75_JPRB*(1.0_JPRB/PSTRET)**PNEXPDH
ZA0D=0.5_JPRB*PDGMRPC
ZA1C=0.5_JPRB*PSTRETE**PNEXPDH
ZA1U=-0.5_JPRB*(1.0_JPRB/PSTRET)**PNEXPDH
ZA2C=0.25_JPRB*PSTRETE**PNEXPDH
ZA2U=-0.25_JPRB*(1.0_JPRB/PSTRET)**PNEXPDH
ZA2D=-0.5_JPRB*PDGMRPC

IF(LDNEWHDU) THEN
  PGMRA0=0.5_JPRB*(PSTRET + 1.0_JPRB/PSTRET)
  PGMRA1=0.5_JPRB*(PSTRET - 1.0_JPRB/PSTRET)
  PGMRA2=0.0_JPRB
ELSE
  PGMRA0=ZA0C+ZA0U+ZA0D
  PGMRA1=ZA1C+ZA1U
  PGMRA2=ZA2C+ZA2U+ZA2D
ENDIF

WRITE (KULOUT,*)
WRITE (KULOUT,'(A)') ' SUBROUTINE SUGMRD:'
WRITE (KULOUT,'(A,E20.14)') '  GMRA0=',PGMRA0
WRITE (KULOUT,'(A,E20.14)') '  GMRA1=',PGMRA1
WRITE (KULOUT,'(A,E20.14)') '  GMRA2=',PGMRA2

!      ----------------------------------------------------------------

!*       2.    COMPUTATION OF VALUES OF POLYNOMIAL FOR EACH LATITUDE.
!              COMPARISON WITH (map factor)**r
!              ------------------------------------------------------

IF (.NOT.LDNEWHDU) THEN
  WRITE (KULOUT,*)
  ZA=0.5_JPRB*(PSTRET+1.0_JPRB/PSTRET)
  ZB=0.5_JPRB*(PSTRET-1.0_JPRB/PSTRET)
  DO JGL=1,KDGL
    ZMU=PMU(JGL)
    ZGM    =ZA+ZB*ZMU
    ZGMR   =ZGM**PNEXPDH
    ZGMRAP =(ZA2C*ZMU*ZMU+ZA1C*ZMU+ZA0C)&
     & +(ZA2U*ZMU*ZMU+ZA1U*ZMU+ZA0U)&
     & +(ZA2D*ZMU*ZMU         +ZA0D)  
    ZGMAP  =ZGMRAP**(1.0_JPRB/PNEXPDH)
    WRITE (KULOUT,'(A,I3,A,F8.5,A,F5.2,A,F8.4,A,F8.4,A,F5.2,A,&
     & F12.6)')&
     & '  JGL=',JGL,'; mu=',ZMU,&
     & '; (a2 mu**2 + a1 mu + a0)**(1/',PNEXPDH,')=',ZGMAP,&
     & '; GM=',ZGM,&
     & '; RATIO**',PNEXPDH,' =',ZGMRAP/ZGMR  
  ENDDO
  WRITE (KULOUT,*)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGMRD',1,ZHOOK_HANDLE)
END SUBROUTINE SUGMRD

