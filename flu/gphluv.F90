SUBROUTINE GPHLUV(&
 ! --- INPUT -----------------------------------------------------------------
 & KPROMA,KSTART,KPROF,PWW0,PUT0,PVT0,&
 ! --- OUTPUT ----------------------------------------------------------------
 & PLHU0,PLHV0,&
 ! --- INPUT-TEST ------------------------------------------------------------
 & CDLOCK )  

!**** *GPHLUV* - wind components calculation in half-levels

!     Purpose.
!     --------
!           Compute wind components in half-levels (PLHU0,PLHV0)

!**   Interface.
!     ----------
!        *CALL* *GPHLUV()

!        Explicit arguments :
!        --------------------
!        * INPUT:
!          KPROMA  - length of work
!          KSTART  - start of work
!          KPROF   - end of work
!          PWW0    - vertical weight
!          PUT0    - U-wind at full levels
!          PVT0    - V-wind at full levels

!        * OUTPUT:
!          PLHU0   - U-wind at half levels
!          PLHV0   - V-wind at half levels

!        * INPUT-TEST:
!          CDLOCK  - control character

!        Implicit arguments : none.use glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments : none.use glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments : none.use glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments : none.use glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments : none.use glkind, only: jpim,jprb
!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        Interpolation from full-levels using logaritmic pressure profile
!        Then modify values on the top and bottom using boundary condition
!        (at the bottom free-slip condition)
!        Store also the weights of vertical interpolation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Radmila Bubnova & Martin Janousek,  CNRM/GMAP/EXT

! Modifications
! -------------
!   Original : February 1996
!   10-11-97 : making more general module
!   Modified : JUNE  1998 by Danijel Cemas (Lower boundary 
!              condition for pseudo vertical divergence)
!   Modified 02-07-02 by C. Fischer : intents for dummy arrays
!   Modified 08-2002 C. Smith and K. YESSAD:
!    - make optional the vertical averaging.
!    - some cleanings and optimisations.
!   01-Oct-2003 M. Hamrud   CY28 Cleaning.
!   09-Jun-2004 J. Masek    NH cleaning (LVSLWBC).
!   21-Jan-2005 K. Yessad   Remove useless dummy arguments.
!   02-Jan-2006 J. Masek    Adapted for use with flux, cpp macro PALADIN
!                           introdced for better portability.
! End Modifications
!------------------------------------------------------------------

USE MOD_AUX, ONLY: NFLEVG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=jpim),INTENT(IN)    :: KPROMA 
INTEGER(KIND=jpim),INTENT(IN)    :: KSTART 
INTEGER(KIND=jpim),INTENT(IN)    :: KPROF 
REAL(KIND=jprb)   ,INTENT(IN)    :: PWW0(KPROMA,NFLEVG) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PUT0(KPROMA,NFLEVG) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PVT0(KPROMA,NFLEVG) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PLHU0(KPROMA,0:NFLEVG) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PLHV0(KPROMA,0:NFLEVG) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=jpim) :: JLEV

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

# ifdef PALADIN
IF(CDLOCK /= 'GPHLUV') CALL ABOR2('GPHLUV: BAD NUMBER OF ARGUMENTS!')
#else
IF(CDLOCK /= 'GPHLUV') CALL ABOR1('GPHLUV: BAD NUMBER OF ARGUMENTS!')
#endif

!     ------------------------------------------------------------------

!*    1. General case:

DO JLEV=1, NFLEVG - 1
  PLHU0(KSTART:KPROF,JLEV) = &
   & PWW0(KSTART:KPROF,JLEV)*PUT0(KSTART:KPROF,JLEV) &
   & +(1.0_jprb-PWW0(KSTART:KPROF,JLEV))*PUT0(KSTART:KPROF,JLEV+1)  
  PLHV0(KSTART:KPROF,JLEV) = &
   & PWW0(KSTART:KPROF,JLEV)*PVT0(KSTART:KPROF,JLEV) &
   & +(1.0_jprb-PWW0(KSTART:KPROF,JLEV))*PVT0(KSTART:KPROF,JLEV+1)  
ENDDO

!     ------------------------------------------------------------------

!*    2. Top half levels: wind

!* 0:
PLHU0(KSTART:KPROF,0) = PUT0(KSTART:KPROF,1)
PLHV0(KSTART:KPROF,0) = PVT0(KSTART:KPROF,1)

!     ------------------------------------------------------------------

!*    3. Bottom half levels: wind

!* NFLEVG:
PLHU0(KSTART:KPROF,NFLEVG) = PUT0(KSTART:KPROF,NFLEVG)
PLHV0(KSTART:KPROF,NFLEVG) = PVT0(KSTART:KPROF,NFLEVG)

!     ------------------------------------------------------------------

END SUBROUTINE GPHLUV
