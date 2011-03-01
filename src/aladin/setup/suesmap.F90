SUBROUTINE SUESMAP(&
! --- INPUT -----------------------------------------------------------------
 & KULOUT,&
! --- OUTPUT -----------------------------------------------------------------
 & PD,PE,PF)

!**** *SUESMAP*   - Initialisation of coefficients allowing spectral
!                  multiplication by GM**2 (GM is the map factor).
 
!     Purpose.    Initialisation of coefficients PD,PE,PF allowing spectral
!     --------    multiplication by GM**2 (GM is the map factor), used for 
!                 the RTM variable map factor.

!                 Interaction of a horizontal field with GM**2: 
!                       ((GM**2)*SPX)(m,n)= PF*SPX(m,n-2)
!                                          +PE*SPX(m,n-1)
!                                          +PD*SPX(m,n  )
!                                          +PE*SPX(m,n+1)
!                                          +PF*SPX(m,n+2)

!                 where:
!                       PD=(1/2f)(exp(f)-exp(-f))+1
!                       PE=(-f/2)*(exp(f)-exp(-f))/(pi**2+f**2)
!                       PF=(f/2)*(exp(f)-exp(-f))/((2*pi)**2+f**2)

!                 are the Fourier coefficients for the RTM map factor and:
!                       f=factor=Ly/a
!                       Ly=size of the area
!                       a=radius of the earth
 
!**   Interface.
!     ----------
!        *CALL* *SUESMAP
 
!        Explicit arguments :
!        --------------------
!        INPUT:
!         KULOUT:    - Output logical unit.
 
!        OUTPUT:
!         PD,PE,PF:  - Coefficients to be computed (see above).
 
!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SUEDYN.
 
!     Reference.
!     ----------
 
!     Author.
!     -------
!        I. Santos and I. Martinez (MARCH 2010)
                                                                                                                                                             
!     Modifications.
!     --------------
     
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE YEMGEO    , ONLY : ELY
USE YOMCST    , ONLY : RPI     ,RA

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

IF (LHOOK) CALL DR_HOOK('SUESMAP',0,ZHOOK_HANDLE)

!      ----------------------------------------------------------------

!*             COMPUTATION OF PD,PE,PF.
!              ------------------------

WRITE (KULOUT,*) ' SUESMAP: ',&
 & 'INITIALIZE COEFFICIENTS FOR SPECTRAL MULT. BY GM**2.'
WRITE (KULOUT,*)'  USED BY SEMI-IMPLICIT SCHEME IF LESIDG=.T.'

ZFACTOR = ELY/RA

PD=(EXP(ZFACTOR)-EXP(-ZFACTOR))/(2.0_JPRB*ZFACTOR)+1.0_JPRB
PE=-ZFACTOR/2.0_JPRB*(EXP(ZFACTOR)-EXP(-ZFACTOR))/(RPI**2+ZFACTOR**2)
PF=ZFACTOR/2.0_JPRB*(EXP(ZFACTOR)-EXP(-ZFACTOR))/((RPI*2.0_JPRB)**2 &
 & +ZFACTOR**2)

PD = PD/2.0_JPRB
PE = PE/2.0_JPRB
PF = PF/2.0_JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUESMAP',1,ZHOOK_HANDLE)
END SUBROUTINE SUESMAP

