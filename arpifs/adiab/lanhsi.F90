SUBROUTINE LANHSI( &
 ! --- INPUT ------------------------------------------------------------------
 & KPROMA,KSTART,KPROF,KFLEV,&
 & LDTWOTL,LDSPRT,LDIMPF,LDGWADV,&
 & PRD,PRG,PSITR,PSITRA,&
 & PUT0,PVT0,PDIVT0,PQT0,PLT0,PIT0,PRT0,PST0,PGT0,PSVDT0,PSPDT0,&
 & PUT9,PVT9,PDIVT9,PQT9,PLT9,PIT9,PRT9,PST9,PGT9,PSVDT9,PSPDT9,& 
 & PTT0L,PTT0M,PSPT0L,PSPT0M,PSPD0L,PSPD0M,&
 & PTT9L,PTT9M,PSPT9L,PSPT9M,PSPD9L,PSPD9M,&
 & PRCORI,PREDIV,&
 ! --- OUTPUT -----------------------------------------------------------------
 & PSDIV0,PSDIV9,PTOD0,PTOD9,&
 & PGAGT0L,PGAGT0M,PGAGT9L,PGAGT9M,&
 & PSPDS0,PSPDS9,PLPD0,PLPD9,PDPD0,PDPD9,&
 ! --- INPUT-TEST -------------------------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LANHSI*   Semi-Lagrangian scheme.
!                Computation of linear terms used in the semi-implicit scheme. 
!                Non hydrostatic scheme.

!     Purpose.
!     --------
!        Computation of linear terms used in the semi-implicit scheme
!        for U,V (momentum) equation, T (temperature) equation,
!        ps or ln(ps) (continuity) equation, P-hat (rescaled pressure
!        departure) equation and d (rescaled "pseudo" vertical divergence)
!        equation.

!**   Interface.
!     ----------
!        *CALL* *LANHSI(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - number of model layers.
!          LDTWOTL  - .T./.F.: two-time/three-time level semi-lag. scheme.
!          LDSPRT   - .T./.F.: RT / T in spectral space.
!          LDIMPF   - .T./.F.: Coriolis term/no Coriolis term in the SI scheme.
!          LDGWADV  - simply set linear terms to 0 (usefull for "gw" scheme)
!          PRD      - dry air constant.
!          PRG      - constant g (gravity acceleration).
!          PSITR    - reference temperature Tref for SI scheme.
!          PSITRA   - reference acoustic temperature Tref for SI scheme.
!          PUT0     - U-component of the wind at t.
!          PVT0     - V-component of the wind at t.
!          PDIVT0   - divergence at t.
!          PQT0     - humidity at t.
!          PLT0     - cloud liquid water at t.
!          PIT0     - cloud ice at t.
!          PRT0     - rain at t.
!          PST0     - snow at t.
!          PGT0     - graupel at t.
!          PSVDT0   - rescaled vertical divergence at time t.
!          PSPDT0   - rescaled pressure departure at time t.
!          PUT9     - U-component of the wind at t-dt.
!          PVT9     - V-component of the wind at t-dt.
!          PDIVT9   - divergence at t-dt.
!          PQT9     - humidity at t-dt.
!          PLT9     - liquid water at t-dt.
!          PIT9     - ice at t-dt.
!          PRT9     - rain at t-dt.
!          PST9     - snow at t-dt.
!          PGT9     - graupel at t-dt.
!          PSVDT9   - rescaled vertical divergence at time t-dt.
!          PSPDT9   - rescaled pressure departure at time t-dt.
!          PTT0L    - zonal derivative of the t temperature.
!          PTT0M    - meridian derivative of the t temperature.
!          PSPT0L   - zonal derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PSPT0M   - meridian derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PSPD0L   - zonal derivative of the rescaled pressure
!                     departure at time t.
!          PSPD0M   - meridian derivative of the rescaled pressure
!                     departure at time t.
!          PTT9L    - zonal derivative of the t-dt temperature.
!          PTT9M    - meridian derivative of the t-dt temperature.
!          PSPT9L   - zonal derivative of the pressure
!                     prognostic variable at t-dt (ps or ln(ps)).
!          PSPT9M   - meridian derivative of the pressure
!                     prognostic variable at t-dt (ps or ln(ps)).
!          PSPD9L   - zonal derivative of the rescaled pressure
!                     departure at time t-dt.
!          PSPD9M   - meridian derivative of the rescaled pressure
!                     departure at time t-dt.
!          PRCORI   - Coriolis parameter 2.OMEGA .
!          PREDIV   - (c**2)/(M**2).

!        OUTPUT:
!          PSDIV0   - semi-implicit term at time t for continuity equation.
!          PSDIV9   - semi-implicit term at time t-dt for continuity equation.
!          PTOD0    - semi-implicit term at time t for temperature equation.
!          PTOD9    - semi-implicit term at time t-dt for temperature equation.
!          PGAGT0L  - semi-implicit term at time t for U-wind equation.
!          PGAGT0M  - semi-implicit term at time t for V-wind equation.
!          PGAGT9L  - semi-implicit term at time t-dt for U-wind equation.
!          PGAGT9M  - semi-implicit term at time t-dt for V-wind equation.
!          PSPDS0   - semi-implicit term at time t for P-hat equation.
!          PSPDS9   - semi-implicit term at time t-dt for P-hat equation.
!          PLPD0    - semi-implicit term at time t for d equation.
!          PLPD9    - semi-implicit term at time t-dt for d equation.
!          PDPD0    - semi-implicit term at time t for "gw" equation.
!          PDPD9    - semi-implicit term at time t-dt for "gw" equation.

!        INPUT-TEST:
!          CDLOCK   - contains the name of the current subroutine;
!                     is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.
!     ----------
!           Calls GPRCP,SIPTP,SIDD,SEVE.
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after routine LASSIE and 
!        code introduced by M. JANOUSEK and R. BUBNOVA.

!     Modifications.
!     --------------
!        Original : APRIL 1996.
!        Modified NOV 1999 by K. YESSAD:
!         - rewrite according the Eulerian code using SITNU and SIGAM.
!         - additional cleaning.
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!       Modified 04-02-06: Y. Seity : new arg to GPRCP (rain, snow and graupel)
!       20-Feb-2005 J. Vivoda GWADV scheme (no L term for "gw" formulation)
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDSPRT 
LOGICAL           ,INTENT(IN)    :: LDIMPF 
LOGICAL           ,INTENT(IN)    :: LDGWADV 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRG 
REAL(KIND=JPRB)                  :: PSITR ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSITRA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PST0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT0(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PST9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT9(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD9M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREDIV(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDIV0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDIV9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT9M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDS0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDS9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLPD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLPD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDPD0(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDPD9(KPROMA,0:KFLEV) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZCP9 (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZR9  (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZKAP9(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZSVDT(KPROMA,KFLEV)

REAL(KIND=JPRB) :: ZDUM(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gprcp.intfb.h"
#include "seve.intfb.h"
#include "sidd.intfb.h"
#include "siptp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LANHSI',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LANHSI') CALL ABOR1('LANHSI: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

IF( LDGWADV )THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PGAGT0L(JROF,JLEV)=0.0_JPRB
      PGAGT0M(JROF,JLEV)=0.0_JPRB
      PTOD0  (JROF,JLEV)=0.0_JPRB
      PSPDS0 (JROF,JLEV)=0.0_JPRB
      PLPD0  (JROF,JLEV)=0.0_JPRB
      PDPD0  (JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDDO
  DO JROF=KSTART,KPROF
    PSDIV0 (JROF)     =0.0_JPRB
    PDPD0  (JROF,0)   =0.0_JPRB
  ENDDO

  IF(.NOT.LDTWOTL)THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PGAGT9L(JROF,JLEV)=0.0_JPRB
        PGAGT9M(JROF,JLEV)=0.0_JPRB
        PTOD9  (JROF,JLEV)=0.0_JPRB
        PSPDS9 (JROF,JLEV)=0.0_JPRB
        PLPD9  (JROF,JLEV)=0.0_JPRB
        PDPD9  (JROF,JLEV)=0.0_JPRB
      ENDDO
    ENDDO
    DO JROF=KSTART,KPROF
      PSDIV9 (JROF)     =0.0_JPRB
      PDPD9  (JROF,0)   =0.0_JPRB
    ENDDO
  ENDIF

ELSE

  IPROFS=KPROF-KSTART+1

  ! * Variables at time 0 (SL3TL and SL2TL).

  !   - Computation of SI terms for continuity, T and Pcha equations.
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZSVDT(JROF,JLEV)=PSVDT0(JROF,JLEV)/PREDIV(JROF)
    ENDDO
  ENDDO
  CALL SIPTP(KPROMA,1,PDIVT0(KSTART,1),ZSVDT(KSTART,1),&
   & PSPDS0(KSTART,1),PTOD0(KSTART,1),PSDIV0(KSTART),IPROFS)  
  !   - Computation of SI terms for momentum equation.
  CALL SIDD(KPROMA,1,PGAGT0L(KSTART,1),ZDUM(KSTART,1),&
   & PSPD0L(KSTART,1),PTT0L(KSTART,1),PSPT0L(KSTART),IPROFS)  
  CALL SIDD(KPROMA,1,PGAGT0M(KSTART,1),ZDUM(KSTART,1),&
   & PSPD0M(KSTART,1),PTT0M(KSTART,1),PSPT0M(KSTART),IPROFS)  
  !   - Computation of SI terms for rescaled "pseudo" vertical divergence eqn.
  CALL SEVE(KPROMA,1,PSPDT0(KSTART,1),PLPD0(KSTART,1),IPROFS)
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PLPD0(JROF,JLEV)=(PRG*PRG/(PRD*PSITRA))*PLPD0(JROF,JLEV)
    ENDDO
  ENDDO

  ! * Variables at time 9 (SL3TL only).

  IF (.NOT.LDTWOTL) THEN
  !   - Computation of SI terms for continuity, T and Pcha equations.
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZSVDT(JROF,JLEV)=PSVDT9(JROF,JLEV)/PREDIV(JROF)
      ENDDO
    ENDDO
    CALL SIPTP(KPROMA,1,PDIVT9(KSTART,1),ZSVDT(KSTART,1),&
     & PSPDS9(KSTART,1),PTOD9(KSTART,1),PSDIV9(KSTART),IPROFS)  
    !   - Computation of SI terms for momentum equation.
    CALL SIDD(KPROMA,1,PGAGT9L(KSTART,1),ZDUM(KSTART,1),&
     & PSPD9L(KSTART,1),PTT9L(KSTART,1),PSPT9L(KSTART),IPROFS)  
    CALL SIDD(KPROMA,1,PGAGT9M(KSTART,1),ZDUM(KSTART,1),&
     & PSPD9M(KSTART,1),PTT9M(KSTART,1),PSPT9M(KSTART),IPROFS)  
    !   - Computation of SI terms for rescaled "pseudo" vertical divergence eqn.
    CALL SEVE(KPROMA,1,PSPDT9(KSTART,1),PLPD9(KSTART,1),IPROFS)
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PLPD9(JROF,JLEV)=(PRG*PRG/(PRD*PSITRA))*PLPD9(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF

  ! * For "spectral RT" option, adjust semi-implicit term in
  !   T-equation to compensate for later multiplication by R/Rd

  IF (LDSPRT) THEN
    IF (LDTWOTL) THEN
      CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQT0,PIT0,PLT0,PRT0,PST0,PGT0,&
       & ZCP9,ZR9,ZKAP9)
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PTOD0(JROF,JLEV)=PRD*PTOD0(JROF,JLEV)/ZR9(JROF,JLEV)
        ENDDO
      ENDDO
    ELSE
      CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQT9,PIT9,PLT9,PRT9,PST9,PGT9,&
       & ZCP9,ZR9,ZKAP9)
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
        PTOD0(JROF,JLEV)=PRD*PTOD0(JROF,JLEV)/ZR9(JROF,JLEV)
        PTOD9(JROF,JLEV)=PRD*PTOD9(JROF,JLEV)/ZR9(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  ! * Add semi-implicit Coriolis terms to momentum eqn SI terms
  !   if required (LDIMPF=.T.).

  IF (LDIMPF) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PGAGT0L(JROF,JLEV)=PGAGT0L(JROF,JLEV)-PRCORI(JROF)*PVT0(JROF,JLEV)
        PGAGT0M(JROF,JLEV)=PGAGT0M(JROF,JLEV)+PRCORI(JROF)*PUT0(JROF,JLEV)
      ENDDO
    ENDDO
    IF (.NOT.LDTWOTL) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PGAGT9L(JROF,JLEV)=PGAGT9L(JROF,JLEV)-PRCORI(JROF)*PVT9(JROF,JLEV)
          PGAGT9M(JROF,JLEV)=PGAGT9M(JROF,JLEV)+PRCORI(JROF)*PUT9(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LANHSI',1,ZHOOK_HANDLE)
END SUBROUTINE LANHSI

