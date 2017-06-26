SUBROUTINE GPVCTS(YDDYN,KPROMA,KD,KF,KFLEV,PRTGR,PREHYDF,PREHYDSL,PREHYDSM,PVCTSF)

!**** *GPVCTS* - Computes the reference profile of temperature Ts
!                 used in the definition of the pseudo-radius
!                 and its "semi-reduced" horizontal gradient on model layers.
!                 (White and Bromley formulation od deep-layer equations)

!**   Purpose.
!     --------

!      For WB deep-layer equations, the model needs
!      a pseudo-radius "rs" which is not equal to the mean radius "a"
!      except for a reference pressure "prehydref". 
!      "rs" depends on the hydrostatic pressure "prehyd" and its expression is

!                  -- prehyd'=prehydref 
!                  |                       Rd Ts
!       rs = a +   |                     ----------  d prehyd'
!                  |                      g prehyd'
!                 --  prehyd'=prehyd

!      Reference pressure "prehydref" is assumed to be equal to the 
!      standard atmosphere surface temperature "prehydRST_surf".

!      Its expression involves a reference temperature Ts which only depends
!      on the hydrostatic pressure "prehyd". On assumes that this reference
!      temperature is computed in an analytic manner:

!       log(Ts/T1) = alpha_K (Rd/cpd) log(prehyd/prehydRST_surf)

!      where:
!      - T1 is a parametrable reference temperature.
!      - alpha_K is a parametrable constant.
!        For alpha_K=0 the profile of Ts is vertically constant: Ts=T1.
!        For alpha_K=1 the profile of Ts is a dry adiabatic one.
!      - Rd is the dry air constant.
!      - cpd is the constant pressure calorific capacity of dry air.

!      The semi-reduced horizontal gradient ("rssavnabla") of Ts is computed
!      as follows:

!       rssavnabla Ts = alpha_K (Rd Ts)/cpd (rssavnabla prehyd)/prehyd

!**   Interface.
!     ----------
!        *CALL* *GPVCTS( ... )

!        Explicit arguments :
!        --------------------
!        INPUT :
!           KPROMA    - horizontal dimensioning.
!           KD        - start of work.
!           KF        - depth of work.
!           KFLEV     - vertical dimensioning (number of layers).
!           PRTGR     - scalar ratio of vectors "(rssavnabla prehyd)/prehyd"
!                       and "rssavnabla prehyds" (computed in GPXYB).
!           PREHYDF   - hydrostatic pressure on layers.
!           PREHYDSL  - zonal component of "rssavnabla prehyds"
!                       ("prehyds" is surface hydrostatic pressure).
!           PREHYDSM  - meridian component of "rssavnabla prehyds".

!        OUTPUT :
!           PVCTSF    - reference temperature Ts and its derivatives at full levels.

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------

!     Externals.
!     ----------
!        none.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP).

!     Modifications.
!     --------------
!        Original: AUGUST 2000.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad (Jan 2011): gather output quantities in PVCTSF
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RD       ,RCPD
USE YOMDYN   , ONLY : TDYN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTGR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREHYDF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREHYDSL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREHYDSM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCTSF(KPROMA,KFLEV,3) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF,JLEV,IFI,IFIL,IFIM

REAL(KIND=JPRB) :: ZVCPOW
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPVCTS',0,ZHOOK_HANDLE)
ASSOCIATE(VCAK=>YDDYN%VCAK, VCPR=>YDDYN%VCPR, VCTR=>YDDYN%VCTR)
!     ------------------------------------------------------------------

! * Preliminary initialisations:

ZVCPOW=VCAK*RD/RCPD

IFI=1  ! index for field itself
IFIL=2 ! index for zonal derivative
IFIM=3 ! index for meridian derivative

! ------------------------------------------------------------------

! * Computation of "Ts" and "rssavnabla Ts" at full levels:

DO JLEV=1,KFLEV
!DEC$ IVDEP
  DO JROF=KD,KF
    PVCTSF(JROF,JLEV,IFI )=VCTR*(PREHYDF(JROF,JLEV)/VCPR)**ZVCPOW
    PVCTSF(JROF,JLEV,IFIL)=ZVCPOW*PVCTSF(JROF,JLEV,IFI)*PRTGR(JROF,JLEV)*PREHYDSL(JROF)  
    PVCTSF(JROF,JLEV,IFIM)=ZVCPOW*PVCTSF(JROF,JLEV,IFI)*PRTGR(JROF,JLEV)*PREHYDSM(JROF)  
  ENDDO
ENDDO

! ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPVCTS',1,ZHOOK_HANDLE)
END SUBROUTINE GPVCTS
