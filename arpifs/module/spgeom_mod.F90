MODULE SPGEOM_MOD

! Module for spectral geometry structures.

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMGEM   , ONLY : YRGEM
USE YOMDIM   , ONLY : YRDIM
USE YOMLAP   , ONLY : YRLAP
USE YOMLUN   , ONLY : NULOUT
USE YEMGEO   , ONLY : YREGEO
USE YOMCST   , ONLY : RPI, RA
USE YOMCT0   , ONLY : LELAM, NPRINTLEV, LALLOPR

!     ------------------------------------------------------------------

IMPLICIT NONE

SAVE

! GMR     : coefficients for spectral multiplication by GM.
! SCGMAP  : coefficients for multiplication by (GM**2) in spectral space (global model).
! ESCGMAP : coefficients for multiplication by (GM**2) in spectral space (LAM model).

REAL(KIND=JPRB),ALLOCATABLE :: GMR(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: SCGMAP(:,:)
REAL(KIND=JPRB) :: ESCGMAP(3)

!     ------------------------------------------------------------------

CONTAINS

SUBROUTINE SUSPGEOM

!--------------------------------------------------------------------------
! Sets-up and allocates spectral geometry structures
!--------------------------------------------------------------------------

IMPLICIT NONE
LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------
ASSOCIATE( &
 & RSTRET=>YRGEM%RSTRET, NUMP=>YRDIM%NUMP, &
 & NSPEC=>YRDIM%NSPEC, NSMAX=>YRDIM%NSMAX, &
 & ELY=>YREGEO%ELY )
! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUSPGEOM',0,ZHOOK_HANDLE)
!*       1.    ALLOCATION OF ARRAYS.
!              ---------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
ALLOCATE(GMR(NSPEC,2))
IF (LLP) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'GMR      ',SIZE(GMR),SHAPE(GMR)
ALLOCATE(SCGMAP(NSPEC,3))
IF (LLP) WRITE(NULOUT,"(1X,'ARRAY ',A10,' DECLARED  ',8I8)") 'SCGMAP   ',SIZE(SCGMAP),SHAPE(SCGMAP)

!*       2.    INITIALIZATION OF ARRAYS.
!              -------------------------

IF (.NOT. LELAM) THEN
  CALL SUSPGM(NULOUT,GMR(1,1),GMR(1,2))
  CALL SUSMAP(NULOUT,SCGMAP(1,1),SCGMAP(1,2),SCGMAP(1,3))
ELSE
  CALL SUESMAP(NULOUT,ESCGMAP(1),ESCGMAP(2),ESCGMAP(3))
ENDIF


IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUSPGEOM',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUSPGEOM

SUBROUTINE DEALLO_SPGEOM
!--------------------------------------------------------------------------
! Deallocates spectral geometry structures
!--------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:DEALLO_SPGEOM',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & RSTRET=>YRGEM%RSTRET, &
 & NUMP=>YRDIM%NUMP, NSPEC=>YRDIM%NSPEC, NSMAX=>YRDIM%NSMAX,  &
 & ELY=>YREGEO%ELY)
IF (ALLOCATED(GMR)) DEALLOCATE(GMR)
IF (ALLOCATED(SCGMAP)) DEALLOCATE(SCGMAP)

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:DEALLO_SPGEOM',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE DEALLO_SPGEOM

! ----------------------------------------------------------------------
! Inner subroutines
! ----------------------------------------------------------------------

SUBROUTINE SUSMAP(KULOUT,PD,PE,PF)

!**** *SUSMAP*   - Initialisation of coefficients allowing spectral
!                  multiplication by GM**2 (GM is the map factor).
!                  Caution! Only valid with a triangular truncation.

!    ((GM**2)*SPX)(m,n)=PD(m,n  )*SPX(m,n  )
!     +PE(m,n-1)*SPX(m,n-1)+PE(m,n  )*SPX(m,n+1)
!     +PF(m,n-2)*SPX(m,n-2)+PF(m,n  )*SPX(m,n+2)
!    where:
!         a=0.5*(c+1/c); b=0.5*(c-1/c); c=RSTRET: stretching coefficient.
!         e(m,n)=sqrt((n**2-m**2)/(4n**2-1))
!         PD(m,n)=(a**2)+(b**2)[(e(m,n)**2)+(e(m,n+1)**2)]
!         PE(m,n)=(2ab)[e(m,n+1)]
!         PF(m,n)=(b**2)[e(m,n+1)][e(m,n+2)]

!    Explicit arguments :
!    --------------------
!     INPUT:
!      KULOUT:    - Output logical unit.

!     OUTPUT:
!      PD,PE,PF:  - Coefficients to be computed (see above).

!    Author.
!    -------
!      K. YESSAD: OCTOBER 1993.
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD(YRDIM%NSPEC) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PE(YRDIM%NSPEC) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF(YRDIM%NSPEC) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: Z2AB, ZA, ZA2, ZB, ZB2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE( &
 & RSTRET=>YRGEM%RSTRET,  &
 & NUMP=>YRDIM%NUMP, NSPEC=>YRDIM%NSPEC, NSMAX=>YRDIM%NSMAX, &
 & ELY=>YREGEO%ELY)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUSMAP',0,ZHOOK_HANDLE)
!*       1.    COMPUTATION OF PD,PE,PF.
!              ------------------------

WRITE (KULOUT,*)
WRITE (KULOUT,'(A,A)') ' SUSMAP: CALL TO SUGMRE TO ',&
 & 'INITIALIZE COEFFICIENTS FOR SPECTRAL MULT. BY GM**2.'  

ZA=0.5_JPRB*(RSTRET+1.0_JPRB/RSTRET)
ZB=0.5_JPRB*(RSTRET-1.0_JPRB/RSTRET)
ZA2=ZA*ZA
ZB2=ZB*ZB
Z2AB=2.0_JPRB*ZA*ZB
CALL SUGMRE(KULOUT,ZA2,Z2AB,ZB2,PD,PE,PF)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUSMAP',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUSMAP

SUBROUTINE SUGMRE(KULOUT,PGMRA0,PGMRA1,PGMRA2,PD,PE,PF)

!**** *SUGMRE*   - Initialisation of coefficients allowing spectral
!                  multiplication by a second-order polynomial of "mu"
!                  (for example (map factor)**2).

!    ((PGMR)*SPX)(m,n)=PD(m,n  )*SPX(m,n  )
!     +PE(m,n-1)*SPX(m,n-1)+PE(m,n  )*SPX(m,n+1)
!     +PF(m,n-2)*SPX(m,n-2)+PF(m,n  )*SPX(m,n+2)

!    where:
!         pgmr = a2 mu**2 + a1 mu + a0
!         (mu = sinus of latitude)

!    Explicit arguments :
!    --------------------
!     INPUT:
!      KULOUT:    - Output logical unit.
!      PGMRA0:    - Coefficient a0 of second order polynomial.
!      PGMRA1:    - Coefficient a1 of second order polynomial.
!      PGMRA2:    - Coefficient a2 of second order polynomial.

!     OUTPUT:
!      PD,PE,PF:  - Coefficients to be computed (see above).

!    Author.
!    -------
!      K. YESSAD: APRIL 1994.
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMRA0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMRA1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMRA2 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD(YRDIM%NSPEC) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PE(YRDIM%NSPEC) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF(YRDIM%NSPEC) 

!      ----------------------------------------------------------------

REAL(KIND=JPRB) :: ZEE(0:YRDIM%NSMAX+2)
INTEGER(KIND=JPIM) :: ISE, ISE0, JMLOC, IM, JN
REAL(KIND=JPRB) :: ZM2, ZN2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------
ASSOCIATE( &
 & RSTRET=>YRGEM%RSTRET, &
 & NUMP=>YRDIM%NUMP, NSPEC=>YRDIM%NSPEC, NSMAX=>YRDIM%NSMAX,  &
 & ELY=>YREGEO%ELY)
!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUGMRE',0,ZHOOK_HANDLE)
!*       1.    COMPUTATION OF PD,PE,PF.
!              ------------------------

DO JMLOC=1,NUMP
  IM=YRLAP%MYMS(JMLOC)
  ZM2=REAL(IM*IM,JPRB)
  DO JN=IM,NSMAX+2
    ZN2=REAL(JN*JN,JPRB)
    ZEE(JN)=SQRT(MAX(0.0_JPRB,(ZN2-ZM2)/(4._JPRB*ZN2-1.0_JPRB)))
  ENDDO
  ISE0=YRLAP%NSE0L(JMLOC)
  DO JN=IM,NSMAX
    ISE=ISE0+JN+1-IM
    PD(ISE)=PGMRA0+PGMRA2*(ZEE(JN)**2+ZEE(JN+1)**2)
  ENDDO
  DO JN=IM,NSMAX-1
    ISE=ISE0+JN+1-IM
    PE(ISE)=PGMRA1*ZEE(JN+1)
  ENDDO
  ISE=ISE0+NSMAX+1-IM
  PE(ISE)=0.0_JPRB
  DO JN=IM,NSMAX-2
    ISE=ISE0+JN+1-IM
    PF(ISE)=PGMRA2*ZEE(JN+1)*ZEE(JN+2)
  ENDDO
  DO JN=NSMAX-1,NSMAX
    ISE=ISE0+JN+1-IM
    PF(ISE)=0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUGMRE',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUGMRE

SUBROUTINE SUSPGM(KULOUT,PD,PE)

!**** *SUSPGM*   - Initialisation of coefficients allowing spectral
!                  multiplication by the mapping factor M.

!     (M*SPX)(m,n)=PD(m,n  )*SPX(m,n  )
!      +PE(m,n-1)*SPX(m,n-1)+PE(m,n  )*SPX(m,n+1)

!     M = 0.5(c+1/c) + 0.5 (c-1/c) mu
!     (mu = sinus of latitude)

!    Explicit arguments :
!    --------------------
!     INPUT:
!      KULOUT:    - Output logical unit.

!     OUTPUT:
!      PD,PE:     - Coefficients to be computed (see above).

!    Author.
!    -------
!        K. YESSAD: DEC 2003.
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD(YRDIM%NSPEC) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PE(YRDIM%NSPEC) 

!      ----------------------------------------------------------------

REAL(KIND=JPRB) :: ZEE(0:YRDIM%NSMAX+2)
INTEGER(KIND=JPIM) :: ISE, ISE0, JMLOC, IM, JN
REAL(KIND=JPRB) :: ZM2, ZN2
REAL(KIND=JPRB) :: ZGMRA0 
REAL(KIND=JPRB) :: ZGMRA1 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------
ASSOCIATE( &
 & RSTRET=>YRGEM%RSTRET, &
 & NUMP=>YRDIM%NUMP, NSPEC=>YRDIM%NSPEC, NSMAX=>YRDIM%NSMAX,  &
 & ELY=>YREGEO%ELY)
!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUSPGM',0,ZHOOK_HANDLE)
!*       1.    COMPUTATION OF PD,PE.
!              ---------------------

WRITE (KULOUT,*)
WRITE (KULOUT,'(A)') ' ROUTINE SUSPGM:'

ZGMRA0=0.5_JPRB*(RSTRET + 1.0_JPRB/RSTRET)
ZGMRA1=0.5_JPRB*(RSTRET - 1.0_JPRB/RSTRET)

DO JMLOC=1,NUMP
  IM=YRLAP%MYMS(JMLOC)
  ZM2=REAL(IM*IM,JPRB)
  DO JN=IM,NSMAX+2
    ZN2=REAL(JN*JN,JPRB)
    ZEE(JN)=SQRT(MAX(0.0_JPRB,(ZN2-ZM2)/(4._JPRB*ZN2-1.0_JPRB)))
  ENDDO
  ISE0=YRLAP%NSE0L(JMLOC)
  DO JN=IM,NSMAX
    ISE=ISE0+JN+1-IM
    PD(ISE)=ZGMRA0
  ENDDO
  DO JN=IM,NSMAX-1
    ISE=ISE0+JN+1-IM
    PE(ISE)=ZGMRA1*ZEE(JN+1)
  ENDDO
  ISE=ISE0+NSMAX+1-IM
  PE(ISE)=0.0_JPRB
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUSPGM',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUSPGM

SUBROUTINE SUESMAP(KULOUT,PD,PE,PF)

!**** *SUESMAP*   - Initialisation of coefficients PD,PE,PF allowing spectral
!                   multiplication by GM**2 (GM is the map factor), used for
!                   the RTM variable map factor.

!     ((GM**2)*SPX)(m,n)=PD*SPX(m,n  )
!      +PE*SPX(m,n-1)+PE*SPX(m,n+1)
!      +PF*SPX(m,n-2)+PF*SPX(m,n+2)

!     where:
!      PD=(1/2f)(exp(f)-exp(-f))+1
!      PE=(-f/2)*(exp(f)-exp(-f))/(pi**2+f**2)
!      PF=(f/2)*(exp(f)-exp(-f))/((2*pi)**2+f**2)
!     are the Fourier coefficients for the RTM map factor and:
!      f=factor=Ly/a
!      Ly=size of the area
!      a=radius of the earth
 
!    Explicit arguments :
!    --------------------
!     INPUT:
!      KULOUT:    - Output logical unit.
 
!     OUTPUT:
!      PD,PE,PF:  - Coefficients to be computed (see above).
 
!    Author.
!    -------
!        I. Santos and I. Martinez (MARCH 2010)
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PE
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZFACTOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE( &
 & RSTRET=>YRGEM%RSTRET, &
 & NUMP=>YRDIM%NUMP, NSPEC=>YRDIM%NSPEC, NSMAX=>YRDIM%NSMAX,  &
 & ELY=>YREGEO%ELY)
!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUESMAP',0,ZHOOK_HANDLE)
!*             COMPUTATION OF PD,PE,PF.
!              ------------------------

WRITE (KULOUT,*) ' SUESMAP: INITIALIZE COEFFICIENTS FOR SPECTRAL MULT. BY GM**2.'

ZFACTOR = ELY/RA
PD=(EXP(ZFACTOR)-EXP(-ZFACTOR))/(2.0_JPRB*ZFACTOR)+1.0_JPRB
PE=-ZFACTOR/2.0_JPRB*(EXP(ZFACTOR)-EXP(-ZFACTOR))/(RPI**2+ZFACTOR**2)
PF=ZFACTOR/2.0_JPRB*(EXP(ZFACTOR)-EXP(-ZFACTOR))/((RPI*2.0_JPRB)**2+ZFACTOR**2)

PD = PD/2.0_JPRB
PE = PE/2.0_JPRB
PF = PF/2.0_JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGEOM_MOD:SUESMAP',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUESMAP

END MODULE SPGEOM_MOD
