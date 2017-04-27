SUBROUTINE GPVCMUS(YDEGEO, KPROMA,KD,KF,KFLEV,&
 & PRCORIC,PGNORDL,PGNORDM,PVCASRSF,PUF,PVF,&
 & PVCMUSF, &
 & PGNORDLCL,PGNORDMCL,PGNORDMCM,PRATATH,PRATATX,&
 & PUFL,PVFL,PDIVF,PVORF,&
 & PVCRSSAFL,PVCRSSAFM,&
 & PVCMUSFL,PVCMUSFM)

!**** *GPVCMUS* - Computes the coefficient "mu_s" linked to the contribution
!                 of the vertical velocity on Coriolis term, on model layers.
!                 grad(mu_s) can be optionally computed.

!**   Purpose.
!     --------

!      When taking account of the contribution of the vertical velocity
!      on Coriolis term and removing the thin layer hypothetis, additional
!      terms involving a quantity "mu_s" appear in some equations.

!      Expression of "mu_s" writes:

!                 2 rs Omega cos(theta) (Gnordm U - Gnordl V) + U**2 + V**2
!       mu_s = - -----------------------------------------------------------
!                                        rs g

!      which can be rewritten:

!                2 Omega cos(theta)                          2  U**2 + V**2 a
!       mu_s = - ------------------ (Gnordm U - Gnordl V) - --- ----------- --
!                        g                                  a g      2      rs

!      where:
!       - "g" is the gravitation constant.
!       - "Omega" is the Earth rotation angular velocity.
!       - "theta" is the geographical latitude
!       - (Gnordl,Gnordm) is the compass, ie the apparent coordinates of a unit
!         vector directed towards the true North pole.
!       - "a" is the mean Earth radius.
!       - "rs" is the radius.
!       - (U,V) are the components of the horizontal wind in the local repere.

!      "rssavnabla mu_s" writes T1 + T2 + T3 + T4 + T5 where:

!       T1 = (2 Omega/g) * cos(theta) *
!            ( Gnordl [ rssavnabla V ] - Gnordm [ rssavnabla U ] )

!       T2 = - (2 /(a*g)) * (a/rs) * ( U [ rssavnabla U ] + V [ rssavnabla V ] )

!               2  a**2  U**2 + V**2
!       T3 = + --- ----- ----------- [ rssavnabla (rs/a) ]
!              a g rs**2      2

!       T4 = zero for plane geometry
!       T4 = (2 Omega/g) * ( V [ rssavnabla (Gnordl cos(theta)) ] -
!            U [ rssavnabla (Gnordm cos(theta)) ] ) 
!            for spherical geometry 

!       T5 = ((2*Omega*K_L)/(a*g)) * vect(-V,U)
!            - (4/(g*(a**2))) * (a/rs) * ((U**2 + V**2)/2) *
!            ( (sin(theta) - K_L)/(cos(theta)) ) * vect(-S,C)
!            for plane geometry
!       T5 = zero for spherical geometry

!      where:
!       - "K_L" is the projection constant (between 0 and 1).
!       - vector "(-S,C)" is the compass and is equivalent to vector
!         "(Gnordl,Gnordm)" in spherical geometry.

!**   Interface.
!     ----------
!        *CALL* *GPVCMUS( ... )

!        Explicit arguments :
!        --------------------
!        INPUT :
!           KPROMA    - horizontal dimensioning.
!           KD        - start of work.
!           KF        - depth of work.
!           KFLEV     - vertical dimensioning (number of layers).
!           PRCORIC   - 2 Omega cos(theta).
!           PGNORDL   - zonal component of the unit vector
!                       directed towards the true North pole.
!           PGNORDM   - meridian component of the unit vector
!                       directed towards the true North pole.
!           PVCASRSF  - "a/rs" at full levels.
!           PUF       - zonal component of horizontal wind, at full levels.
!           PVF       - meridian component of horizontal wind, at full levels.

!        OUTPUT :
!           PVCMUSF   - "mu_s" at full levels.

!        OPTIONAL INPUT :
!           PGNORDLCL - zonal component of "rssavnabla (Gnordl cos(theta))".
!           PGNORDMCL - zonal component of "rssavnabla (Gnordm cos(theta))".
!           PGNORDMCM - meridian component of "rssavnabla (Gnordm cos(theta))".
!           PRATATH   - spherical geometry: 2 tan(theta_bne)/a 
!                        (theta_bne = tilted but not stretched sphere latitude)
!                       plane geometry: 2 C (sin(theta) - K_L)/(a cos(theta))
!           PRATATX   - spherical geometry: zero
!                       plane geometry: 2 S (sin(theta) - K_L)/(a cos(theta))
!           PUFL      - zonal component of "rssavnabla U", at full levels.
!           PVFL      - zonal component of "rssavnabla V", at full levels.
!           PDIVF     - semi-reduced horizontal divergence (M**2 D'=a/rs D),
!                       at full levels.
!           PVORF     - semi-reduced vorticity (M**2 zeta'=a/rs zeta),
!                       at full levels.
!           PVCRSSAFL - zonal component of "rssavnabla (rs/a)", at full levels.
!           PVCRSSAFM - meridian component of "rssavnabla (rs/a)", at full levels.

!        OPTIONAL OUTPUT :
!           PVCMUSFL  - zonal component of "rssavnabla mu_s", at full levels.
!           PVCMUSFM  - meridian component of "rssavnabla mu_s", at full levels.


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
!        K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!        K. Yessad (Jan 2011): merge GPVCMUS and GPGRVCMUS.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

USE YEMGEO   , ONLY : TEGEO
USE YOMCST   , ONLY : RA       ,RG       ,ROMEGA
USE YOMCT0   , ONLY : LRPLANE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEGEO), INTENT(IN)                 :: YDEGEO
INTEGER(KIND=JPIM),INTENT(IN)           :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)           :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)           :: KD 
INTEGER(KIND=JPIM),INTENT(IN)           :: KF 
REAL(KIND=JPRB)   ,INTENT(IN)           :: PRCORIC(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)           :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)           :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)           :: PVCASRSF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)           :: PUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)           :: PVF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)          :: PVCMUSF(KPROMA,KFLEV) 
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PGNORDLCL(KPROMA)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PGNORDMCL(KPROMA)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PGNORDMCM(KPROMA)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PRATATH(KPROMA)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PRATATX(KPROMA)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PUFL(KPROMA,KFLEV) 
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PVFL(KPROMA,KFLEV)
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PDIVF(KPROMA,KFLEV) 
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PVORF(KPROMA,KFLEV) 
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PVCRSSAFL(KPROMA,KFLEV) 
REAL(KIND=JPRB),OPTIONAL ,INTENT(IN)    :: PVCRSSAFM(KPROMA,KFLEV) 
REAL(KIND=JPRB),OPTIONAL ,INTENT(OUT)   :: PVCMUSFL(KPROMA,KFLEV) 
REAL(KIND=JPRB),OPTIONAL ,INTENT(OUT)   :: PVCMUSFM(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZPLA, ZSPH, ZUSG, Z2OMEGAKSAG, Z2OMEGASG, Z2SAG, Z4SAAG

REAL(KIND=JPRB) :: ZKENE(KPROMA)
REAL(KIND=JPRB) :: ZT1L(KPROMA),ZT1M(KPROMA)
REAL(KIND=JPRB) :: ZT2L(KPROMA),ZT2M(KPROMA)
REAL(KIND=JPRB) :: ZT3L(KPROMA),ZT3M(KPROMA)
REAL(KIND=JPRB) :: ZT4L(KPROMA),ZT4M(KPROMA)
REAL(KIND=JPRB) :: ZT5L(KPROMA),ZT5M(KPROMA)
REAL(KIND=JPRB) :: ZUFL(KPROMA),ZUFM(KPROMA),ZVFL(KPROMA),ZVFM(KPROMA)

LOGICAL :: LLDER

REAL(KIND=JPRB) :: ZHOOK_HANDLE 

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPVCMUS',0,ZHOOK_HANDLE)
ASSOCIATE(ERPK=>YDEGEO%ERPK)
! * Computation of "mu_s" at full levels:

ZUSG=1.0_JPRB/RG
Z2SAG=2.0_JPRB/(RA*RG)
DO JLEV=1,KFLEV
  DO JROF=KD,KF
    ZKENE(JROF)=0.5_JPRB*( PUF(JROF,JLEV)*PUF(JROF,JLEV) &
     & + PVF(JROF,JLEV)*PVF(JROF,JLEV) )  
    PVCMUSF(JROF,JLEV)= - ZUSG * PRCORIC(JROF) * &
     & ( PGNORDM(JROF)*PUF(JROF,JLEV) - PGNORDL(JROF)*PVF(JROF,JLEV) ) &
     & - Z2SAG * ZKENE(JROF) * PVCASRSF(JROF,JLEV)  
  ENDDO
ENDDO

! * Computation of "rssavnabla mu_s":

LLDER=PRESENT(PGNORDLCL).AND.PRESENT(PGNORDMCL).AND.PRESENT(PGNORDMCM) &
 & .AND.PRESENT(PRATATH).AND.PRESENT(PRATATX) &
 & .AND.PRESENT(PUFL).AND.PRESENT(PVFL).AND.PRESENT(PDIVF).AND.PRESENT(PVORF) &
 & .AND.PRESENT(PVCRSSAFL).AND.PRESENT(PVCRSSAFM) &
 & .AND.PRESENT(PVCMUSFL).AND.PRESENT(PVCMUSFM)

IF (LLDER) THEN

  ZUSG=1.0_JPRB/RG
  Z2OMEGASG=(2.0_JPRB*ROMEGA)/RG
  Z2OMEGAKSAG=(2.0_JPRB*ROMEGA*ERPK)/(RA*RG)
  Z2SAG=2.0_JPRB/(RA*RG)
  Z4SAAG=4._JPRB/(RA*RA*RG)
  IF (LRPLANE) THEN
    ZSPH=0.0_JPRB
    ZPLA=1.0_JPRB
  ELSE
    ZSPH=1.0_JPRB
    ZPLA=0.0_JPRB
  ENDIF

  DO JLEV=1,KFLEV
    DO JROF=KD,KF

      ! - "rssavnabla U":

      ZUFL(JROF)=PUFL(JROF,JLEV)
      ZUFM(JROF)=-PVORF(JROF,JLEV)+PVFL(JROF,JLEV) &
       & +0.5_JPRB*ZSPH*PUF(JROF,JLEV)*PRATATH(JROF)  

      ! - "rssavnabla V":

      ZVFL(JROF)=PVFL(JROF,JLEV)
      ZVFM(JROF)=PDIVF(JROF,JLEV)-PUFL(JROF,JLEV) &
       & +0.5_JPRB*ZSPH*PVF(JROF,JLEV)*PRATATH(JROF)  

      ! - kinetic energy:

      ZKENE(JROF)=0.5_JPRB*( PUF(JROF,JLEV)*PUF(JROF,JLEV)&
       & + PVF(JROF,JLEV)*PVF(JROF,JLEV) )  

      ! - "T1":
      ZT1L(JROF)=ZUSG*PRCORIC(JROF)&
       & *(PGNORDL(JROF)*ZVFL(JROF)-PGNORDM(JROF)*ZUFL(JROF))  
      ZT1M(JROF)=ZUSG*PRCORIC(JROF)&
       & *(PGNORDL(JROF)*ZVFM(JROF)-PGNORDM(JROF)*ZUFM(JROF))  

      ! - "T2":
      ZT2L(JROF)=-Z2SAG*PVCASRSF(JROF,JLEV)&
       & *(PUF(JROF,JLEV)*ZUFL(JROF)+PVF(JROF,JLEV)*ZVFL(JROF))  
      ZT2M(JROF)=-Z2SAG*PVCASRSF(JROF,JLEV)&
       & *(PUF(JROF,JLEV)*ZUFM(JROF)+PVF(JROF,JLEV)*ZVFM(JROF))  

      ! - "T3":
      ZT3L(JROF)=Z2SAG*PVCASRSF(JROF,JLEV)*PVCASRSF(JROF,JLEV) &
       & *ZKENE(JROF)*PVCRSSAFL(JROF,JLEV)  
      ZT3M(JROF)=Z2SAG*PVCASRSF(JROF,JLEV)*PVCASRSF(JROF,JLEV)&
       & *ZKENE(JROF)*PVCRSSAFM(JROF,JLEV)  

      ! - "T4":
      IF (LRPLANE) THEN
        ZT4L(JROF)=0.0_JPRB
        ZT4M(JROF)=0.0_JPRB
      ELSE
        ZT4L(JROF)=Z2OMEGASG&
         & *(PVF(JROF,JLEV)*PGNORDLCL(JROF)-PUF(JROF,JLEV)*PGNORDMCL(JROF))  
        ZT4M(JROF)=-Z2OMEGASG*PUF(JROF,JLEV)*PGNORDMCM(JROF)
      ENDIF

      ! - "T5":
      ZT5L(JROF)=ZPLA*(-Z2OMEGAKSAG*PVF(JROF,JLEV)&
       & +Z4SAAG*PVCASRSF(JROF,JLEV)*ZKENE(JROF)*PRATATX(JROF))  
      ZT5M(JROF)=ZPLA*(Z2OMEGAKSAG*PUF(JROF,JLEV)&
       & -Z4SAAG*PVCASRSF(JROF,JLEV)*ZKENE(JROF)*PRATATH(JROF))  

      ! - compute "rssavnabla mu_s = T1+T2+T3+T4+T5":

      PVCMUSFL(JROF,JLEV)= &
       & ZT1L(JROF)+ZT2L(JROF)+ZT3L(JROF)+ZT4L(JROF)+ZT5L(JROF)  
      PVCMUSFM(JROF,JLEV)= &
       & ZT1M(JROF)+ZT2M(JROF)+ZT3M(JROF)+ZT4M(JROF)+ZT5M(JROF)  

    ENDDO
  ENDDO

ENDIF

! ------------------------------------------------------------------


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPVCMUS',1,ZHOOK_HANDLE)
END SUBROUTINE GPVCMUS
