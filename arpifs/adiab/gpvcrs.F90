SUBROUTINE GPVCRS(YDDYN,KPROMA,KD,KF,KFLEV,&
 & PREHYDF,PREHYDH,PVCRS,PRTGR,PREHYDSL,PREHYDSM)

!**** *GPVCRS* - Computes the ratio "rs/a" and its inverse at model
!                full and half levels (White & Bromley, 1995).
!                Optional computation of grad(rs/a).

!**   Purpose.
!     --------

!      When White & Bromley deep layer effects are taken into account, the model
!      needs a pseudo-radius "rs" which is not equal to the mean radius "a"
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

!      Combination of the previous equations for "Ts" and "rs" leads to
!       the following analytic expression for "rs" to be coded:

!       a/ if alpha_K = 0 (alpha_K < zeps in the code):

!                    Rd T1
!          rs = a - ------- log (prehyd/prehydRST_surf)
!                      g

!       b/ if alpha_K > 0 (alpha_K >= zeps in the code):

!                      cpd T1   
!          rs = a + ----------- ( 1 - (prehyd/prehydRST_surf)**vcpow )
!                    g alpha_K  

!          where: vcpow = alpha_K (Rd/cpd)

!       rs(top) is set to rs(layer=1) for consistency with some choices
!       made in the non-hydrostatic dynamics.

!      Combination of the previous equations for "Ts" and "rs" and application
!      of the operator semi-reduced horizontal gradient "rssavnabla"
!      ( rssavnabla X = [rs/a] vnabla X ) leads to
!      the following analytic expression for " rssavnabla (rs/a) " to be coded:

!                   rs      Rd T1       prehyd**vcpow      rssavnabla prehyd
!        rssavnabla -- = - -------  ---------------------  -----------------
!                    a       a g    prehydRST_surf**vcpow       prehyd

!        where: vcpow = alpha_K (Rd/cpd)

!**   Interface.
!     ----------
!        *CALL* *GPVCRS( ... )

!        Explicit arguments :
!        --------------------
!        INPUT :
!           KPROMA    - horizontal dimensioning.
!           KD        - start of work.
!           KF        - depth of work.
!           KFLEV     - vertical dimensioning (number of layers).
!           PREHYDF   - hydrostatic pressure at full levels.
!           PREHYDH   - hydrostatic pressure at half levels 1 to kflev.

!        OUTPUT :
!           PVCRS     - array containing quantities for LVERCOR=T (for ex. rs/a).

!        OPTIONAL INPUT :
!           PRTGR     - scalar ratio of vectors "(rssavnabla prehyd)/prehyd"
!                       and "rssavnabla prehyds" (computed in GPXYB).
!           PREHYDSL  - zonal component of "rssavnabla prehyds"
!                       ("prehyds" is surface hydrostatic pressure).
!           PREHYDSM  - meridian component of "rssavnabla prehyds".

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
!        K. Yessad (Jan 2011): merge GPVCRS and GPGRVCRS
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK

USE YOMCST    , ONLY : RA       ,RD       ,RCPD     ,RG
USE YOMDYN    , ONLY : TDYN
USE INTDYN_MOD, ONLY : YYTVC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDYN)        ,INTENT(IN)           :: YDDYN
INTEGER(KIND=JPIM),INTENT(IN)           :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)           :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)           :: KD 
INTEGER(KIND=JPIM),INTENT(IN)           :: KF 
REAL(KIND=JPRB)   ,INTENT(IN)           :: PREHYDF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)           :: PREHYDH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)          :: PVCRS(KPROMA,0:KFLEV,YYTVC%NDIM)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PRTGR(KPROMA,KFLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PREHYDSL(KPROMA) 
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PREHYDSM(KPROMA) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF,JLEV

REAL(KIND=JPRB) :: ZVCRSSAF(KPROMA,KFLEV),ZVCRSSAH(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZEPS, ZVCPOW
LOGICAL :: LLDER

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPVCRS',0,ZHOOK_HANDLE)
ASSOCIATE(VCAK=>YDDYN%VCAK, VCPR=>YDDYN%VCPR, VCTR=>YDDYN%VCTR)
!     ------------------------------------------------------------------

! * Preliminary initialisations:

ZVCPOW=VCAK*RD/RCPD
ZEPS=1.E-12

! ------------------------------------------------------------------

! * Computation of "rs/a" and "a/rs" at full levels:

IF (VCAK >= ZEPS) THEN
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZVCRSSAF(JROF,JLEV)= 1.0_JPRB + ((RCPD*VCTR)/(RA*RG*VCAK)) *&
       & ( 1.0_JPRB - ( PREHYDF(JROF,JLEV)/VCPR )**ZVCPOW )  
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZVCRSSAF(JROF,JLEV)= 1.0_JPRB - ((RD*VCTR)/(RA*RG)) *&
       & ( LOG( PREHYDF(JROF,JLEV)/VCPR ) )  
    ENDDO
  ENDDO
ENDIF

DO JLEV=1,KFLEV
  DO JROF=KD,KF
    PVCRS(JROF,JLEV,YYTVC%M_VCRSSAF)=ZVCRSSAF(JROF,JLEV)
    PVCRS(JROF,JLEV,YYTVC%M_VCASRSF)= 1.0_JPRB / ZVCRSSAF(JROF,JLEV)
  ENDDO
ENDDO

! ------------------------------------------------------------------

! * Computation of "rs/a" and "a/rs" at half levels 1 to kflev:

IF (VCAK >= ZEPS) THEN
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZVCRSSAH(JROF,JLEV)= 1.0_JPRB + ((RCPD*VCTR)/(RA*RG*VCAK)) *&
       & ( 1.0_JPRB - ( PREHYDH(JROF,JLEV)/VCPR )**ZVCPOW )  
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZVCRSSAH(JROF,JLEV)= 1.0_JPRB - ((RD*VCTR)/(RA*RG)) *&
       & ( LOG( PREHYDH(JROF,JLEV)/VCPR ) )  
    ENDDO
  ENDDO
ENDIF

DO JLEV=1,KFLEV
  DO JROF=KD,KF
    PVCRS(JROF,JLEV,YYTVC%M_VCRSSAH)=ZVCRSSAH(JROF,JLEV)
    PVCRS(JROF,JLEV,YYTVC%M_VCASRSH)= 1.0_JPRB / ZVCRSSAH(JROF,JLEV)
  ENDDO
ENDDO

! ------------------------------------------------------------------

! * Computation of "rs/a" and "a/rs" at the top of the model:

DO JROF=KD,KF
  ZVCRSSAH(JROF,0)=ZVCRSSAF(JROF,1)
  PVCRS(JROF,0,YYTVC%M_VCRSSAH)=ZVCRSSAH(JROF,0)
  PVCRS(JROF,0,YYTVC%M_VCASRSH)= 1.0_JPRB / ZVCRSSAH(JROF,0)
ENDDO

! ------------------------------------------------------------------

! * Computation of "rssavnabla (rs/a)" at full levels:

LLDER=PRESENT(PRTGR).AND.PRESENT(PREHYDSL).AND.PRESENT(PREHYDSM)

IF (LLDER) THEN
  DO JLEV=1,KFLEV
!DEC$ IVDEP
    DO JROF=KD,KF
      PVCRS(JROF,JLEV,YYTVC%M_VCRSSAFL)=&
       & - ((RD*VCTR)/(RA*RG)) * ( PREHYDF(JROF,JLEV)/VCPR )**ZVCPOW *&
       & PRTGR(JROF,JLEV) * PREHYDSL(JROF)  
      PVCRS(JROF,JLEV,YYTVC%M_VCRSSAFM)=&
       & - ((RD*VCTR)/(RA*RG)) * ( PREHYDF(JROF,JLEV)/VCPR )**ZVCPOW *&
       & PRTGR(JROF,JLEV) * PREHYDSM(JROF)   
    ENDDO
  ENDDO
ENDIF

! ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPVCRS',1,ZHOOK_HANDLE)
END SUBROUTINE GPVCRS
