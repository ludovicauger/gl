SUBROUTINE GPGRVCRS(KPROMA,KD,KF,KFLEV &
 &,PRTGR,PREHYDF,PREHYDSL,PREHYDSM &
 &,PVCRSSAFL,PVCRSSAFM &
 &,CDLOCK)

#include "tsmbkind.h"

USE YOMCST   , ONLY : RA       ,RD       ,RCPD     ,RG
USE YOMDYN   , ONLY : VCAK     ,VCTR     ,VCPR

!**** *GPGRVCRS* - Computes the quantity "rssavnabla (rs/a)" on model layers.

!**   Purpose.
!     --------
!
!      When no thin layer hypothesis is applied, the model needs
!      a pseudo-radius "rs" which is not equal to the mean radius "a"
!      except for a reference pressure "prehydref". 
!      "rs" depends on the hydrostatic pressure "prehyd" and its expression is
!
!                  -- prehyd'=prehydref 
!                  |                       Rd Ts
!       rs = a +   |                     ----------  d prehyd'
!                  |                      g prehyd'
!                 --  prehyd'=prehyd
!
!      Reference pressure "prehydref" is assumed to be equal to the 
!      standard atmosphere surface temperature "prehydRST_surf".
!
!      Its expression involves a reference temperature Ts which only depends
!      on the hydrostatic pressure "prehyd". On assumes that this reference
!      temperature is computed in an analytic manner:
!
!       log(Ts/T1) = alpha_K (Rd/cpd) log(prehyd/prehydRST_surf)
!
!      where:
!      - T1 is a parametrable reference temperature.
!      - alpha_K is a parametrable constant.
!        For alpha_K=0 the profile of Ts is vertically constant: Ts=T1.
!        For alpha_K=1 the profile of Ts is a dry adiabatic one.
!      - Rd is the dry air constant.
!      - cpd is the constant pressure calorific capacity of dry air.
!
!      Combination of the previous equations for "Ts" and "rs" and application
!      of the operator semi-reduced horizontal gradient "rssavnabla"
!      ( rssavnabla X = [rs/a] vnabla X ) leads to
!      the following analytic expression for " rssavnabla (rs/a) " to be coded:
!
!                   rs      Rd T1       prehyd**vcpow      rssavnabla prehyd
!        rssavnabla -- = - -------  ---------------------  -----------------
!                    a       a g    prehydRST_surf**vcpow       prehyd
!
!        where: vcpow = alpha_K (Rd/cpd)
!

!**   Interface.
!     ----------
!        *CALL* *GPGRVCRS( ... )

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
!           PVCRSSAFL - zonal component of "rssavnabla (rs/a)" on layers.
!           PVCRSSAFM - meridian component of "rssavnabla (rs/a)" on layers.

!        INPUT-TEST :
!           CDLOCK    - contains the name of the current subroutine;
!                       is used to check the number of dummy arguments.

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
!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER_M, INTENT(IN) :: KPROMA
INTEGER_M, INTENT(IN) :: KD
INTEGER_M, INTENT(IN) :: KF
INTEGER_M, INTENT(IN) :: KFLEV
REAL_B, INTENT(IN) :: PRTGR(KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PREHYDF(KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PREHYDSL(KPROMA)
REAL_B, INTENT(IN) :: PREHYDSM(KPROMA)

! * OUTPUT:
REAL_B, INTENT(OUT) :: PVCRSSAFL(KPROMA,KFLEV)
REAL_B, INTENT(OUT) :: PVCRSSAFM(KPROMA,KFLEV)

! * INPUT-TEST
CHARACTER*8,INTENT(IN) :: CDLOCK

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV

! * LOCAL REAL SCALARS:
REAL_B :: ZVCPOW

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPGRVCRS') CALL ABOR1('GPGRVCRS: BAD NUMBER OF ARGUMENTS!')

! ------------------------------------------------------------------

! * Preliminary initialisations:

ZVCPOW=VCAK*RD/RCPD

! ------------------------------------------------------------------

! * Computation of "rssavnabla (rs/a)" on layers:

DO JLEV=1,KFLEV
  PVCRSSAFL(KD:KF,JLEV)= &
   & - ((RD*VCTR)/(RA*RG)) * ( PREHYDF(KD:KF,JLEV)/VCPR )**ZVCPOW * &
   & PRTGR(KD:KF,JLEV) * PREHYDSL(KD:KF)
  PVCRSSAFM(KD:KF,JLEV)= &
   & - ((RD*VCTR)/(RA*RG)) * ( PREHYDF(KD:KF,JLEV)/VCPR )**ZVCPOW * &
   & PRTGR(KD:KF,JLEV) * PREHYDSM(KD:KF)
ENDDO

! ------------------------------------------------------------------

RETURN
END SUBROUTINE GPGRVCRS
