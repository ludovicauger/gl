SUBROUTINE GPVERDIA(&
 ! ----- INPUT ---------------------------------------------------------------
 & KPROMA,KSTART,KPROF,&
 & PUF,PVF,PDIV,PVVEL,PGPHL,PGPHM,&
 & PLNPR,PALPH,PRT,PKAP,&
 ! ----- OUTPUT --------------------------------------------------------------
 & PDVERV)

USE glkind, ONLY: jpim,jprb
USE MOD_AUX, ONLY: NFLEVG

!**** *GPVERDIA* - vertical divergence diagnostics in hydrostatic dynamics

!     Purpose.
!     --------
!      This routine computes the virtual vertical divergence "dverv"
!       dverv = (Rd/R) dver
!      where "dver" is the vertical divergence, in an hydrostatic model.
!      In an hydrostatic model:
!       dverv = -D -X +D3hyd
!       and
!       D3hyd=-(cv/cp)(omega/prehyd)

!      Currently not properly coded for the finite element vertical
!       discretization (LVERTFE=T).

!**   Interface.
!     ----------
!        *CALL* *GPVERDIA(...)

!        Explicit arguments :
!        --------------------

!        * INPUT:
!          KPROMA   : Horizontal dimension.
!          KSTART   : Start of work.
!          KPROF    : End of work.
!          PUF      : U-wind at full levels.
!          PVF      : V-wind at full levels.
!          PDIV     : Divergence at full levels.
!          PVVEL    : (omega/prehyd) at full levels.
!          PGPHL    : zonal component of grad(gz) at half levels.
!          PGPHM    : merid component of grad(gz) at half levels.
!          PLNPR    : "delta" at full levels.
!          PALPH    : "alpha" at full levels.
!          PRT      : R*T at full levels.
!          PKAP     : kappa=R/cp at full levels.

!        * OUTPUT:
!          PDVERV   : virtual vertical divergence "dverv" at full levels.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MRE*

! Modifications
! -------------
!   Original : 94-01-28
!   Modified:  97-06-24 J.Boutahar (FULL-POS NH)
!   Modified:  98-12-04 L. Gerard: unused args for GPHLUV
!        requires to check LVSLWBC
!   01-Oct-2003 M. Hamrud   CY28 Cleaning.
!   12-Dec-2003 R. Zaaboul  CY28 phasing to call GPHLUV.
!   09-Jun-2004 J. Masek    NH cleaning (LVSLWBC).
!   24-Jan-2005 K. Yessad   Renaming EVERDIA into GPVERDIA; cleanings.
!   02-Jan-2006 J. Masek    Adapted for use with flux.
! End Modifications
!------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=jpim),INTENT(IN)    :: KPROMA
INTEGER(KIND=jpim),INTENT(IN)    :: KSTART
INTEGER(KIND=jpim),INTENT(IN)    :: KPROF
REAL(KIND=jprb)   ,INTENT(IN)    :: PUF(KPROMA,NFLEVG)
REAL(KIND=jprb)   ,INTENT(IN)    :: PVF(KPROMA,NFLEVG)
REAL(KIND=jprb)   ,INTENT(IN)    :: PDIV(KPROMA,NFLEVG)
REAL(KIND=jprb)   ,INTENT(IN)    :: PVVEL(KPROMA,NFLEVG)
REAL(KIND=jprb)   ,INTENT(IN)    :: PGPHL(KPROMA,0:NFLEVG)
REAL(KIND=jprb)   ,INTENT(IN)    :: PGPHM(KPROMA,0:NFLEVG)
REAL(KIND=jprb)   ,INTENT(IN)    :: PLNPR(KPROMA,NFLEVG)
REAL(KIND=jprb)   ,INTENT(IN)    :: PALPH(KPROMA,NFLEVG)
REAL(KIND=jprb)   ,INTENT(IN)    :: PRT(KPROMA,NFLEVG)
REAL(KIND=jprb)   ,INTENT(IN)    :: PKAP(KPROMA,NFLEVG)
REAL(KIND=jprb)   ,INTENT(OUT)   :: PDVERV(KPROMA,NFLEVG)

!     ------------------------------------------------------------------

REAL(KIND=jprb) :: ZX(KPROMA,NFLEVG)
REAL(KIND=jprb) :: ZD3HYD(KPROMA,NFLEVG)
REAL(KIND=jprb) :: ZLHU(KPROMA,0:NFLEVG),ZLHV(KPROMA,0:NFLEVG)
REAL(KIND=jprb) :: ZWWW(KPROMA,NFLEVG)
REAL(KIND=jprb) :: ZUNITE(KPROMA,NFLEVG)

INTEGER(KIND=jpim) :: JLEV, JROF

!     ------------------------------------------------------------------

!*       1.    Computes the horizontal wind at half levels.

CALL GPHLWI(KPROMA,KSTART,KPROF,PLNPR,PALPH,ZWWW,'GPHLWI')
CALL GPHLUV(KPROMA,KSTART,KPROF,ZWWW,PUF,PVF,ZLHU,ZLHV,'GPHLUV')  

!*       2.    X - Term

ZUNITE(KSTART:KPROF,1:NFLEVG)=1.0_jprb
CALL GPXX( &
 ! --- INPUT -------------------------------------------------------------
 & NFLEVG,KPROMA,KSTART,KPROF,PGPHL,PGPHM, &
 & PLNPR,ZUNITE,ZUNITE,PRT, &
 & PUF,PVF,ZLHU,ZLHV, &
 ! --- OUTPUT ------------------------------------------------------------
 & ZX &
 & )

!*       3.    Computes D3hyd=-(cv/cp)(omega/prehyd)=(kappa-1)(omega/prehyd)

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZD3HYD(JROF,JLEV)=(PKAP(JROF,JLEV)-1.0_jprb)*PVVEL(JROF,JLEV)
  ENDDO
ENDDO

!*       4.    Computes "dverv" and "dver".

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PDVERV(JROF,JLEV)=-PDIV(JROF,JLEV)-ZX(JROF,JLEV)+ZD3HYD(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE GPVERDIA
