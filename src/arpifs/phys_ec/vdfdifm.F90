SUBROUTINE VDFDIFM(KIDIA,KFDIA,KLON,KLEV,KTOP,&
 & PTMST,PUM1,PVM1,PAPHM1,PCFM,PTODC,&
 & PSOTEU,PSOTEV,PSOC,&
 & PVOM,PVOL,PUCURR,PVCURR,&
 & PUDIF,PVDIF,PDTUTOFD,PDTVTOFD,PDTUSO,PDTVSO,PDTUVDF,PDTVVDF)
  
!     ------------------------------------------------------------------

!**   *VDFDIFM* - DOES THE IMLPLICIT CALCULATION FOR MOMENTUM DIFFUSION

!     PURPOSE
!     -------

!     SOLVE TRIDIAGONAL MATRICES FOR MOMENTUM DIFFUSION. 
!     The time step can contain the over implicit factor for 
!     extrapolation in time, or the factor for the predictor corrector 
!     method. The output is the transformed velocity (e.g. the extrapolated 
!     in time or the hat parameters in the documentation). Output also includes 
!     tendencies from TOFD, SO and VDF+TOFD.     

!     INTERFACE
!     ---------

!     *VDFDIFM* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KTOP*         INDEX FOR BOUNDARY LAYER TOP

!     INPUT PARAMETERS (REAL):

!     *PTMST*        TIME STEP including possible extrapolation in time
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PCFM*         Rho*K/dz (C,K-STAR IN DOC.)
!     *PTODC*        TURB. OROGR. FORM DRAG (TOFD) IMPLICIT COEFFICIENTS 
!     *PSOTEU*       Explicit part of U-tendency from subgrid orography scheme    
!     *PSOTEV*       Explicit part of V-tendency from subgrid orography scheme     
!     *PSOC*         Implicit part of subgrid orography (df/dt=PSOTE-PSOC*f)
!     *PVOM*         U-TENDENCY
!     *PVOL*         V-TENDENCY
!     *PUCURR*       OCEAN CURRENT X-COMPONENT
!     *PVCURR*       OCEAN CURRENT Y-COMPONENT

!     OUTPUT PARAMETERS (REAL):

!     *PUDIF*        U-hat (velocity at new time level)
!     *PVDIF*        V-hat (velocity at new time level)
!     *PDTUTOFD*     U-Diag.Tend. due to TOFD (turb. orogr. form drag)
!     *PDTVTOFD*     V-Diag.Tend. due to TOFD
!     *PDTUSO*       U-Diag.Tend. due to SO (subgrid orography)
!     *PDTVSO*       V-Diag.Tend. due to SO
!     *PDTUVDF*      U-Diag.Tend. due to VDF (vertical diffusion) + TOFD
!     *PDTVVDF*      V-Diag.Tend. due to VDF + TOFD

!     METHOD
!     ------

!     *LU*-DECOMPOSITION AND BACK SUBSTITUTION IN ONE DOWNWARD SCAN
!     AND ONE UPWARD SCAN.

!     AUTHOR.
!     -------
!      A.C.M. BELJAARS       E.C.M.W.F.    10-11-89

!     MODIFICATIONS.
!     --------------
!      A BELJAARS              17-11-02 Turb. Orogr. Drag  
!      A.Beljaars              12/11/02 Ocean current b.c.
!      A BELJAARS              30-09-05 Include Subgr. Oro. in solver  
!      P.de Rosnay/G.Balsamo   07-03-09 Offline Jacobians EKF 
!      P.de Rosnay/G.Balsamo   Oct 2009 Offline Jacobians EKF 
!      A.Beljaars              Jan 2014 Clean-up for flexible numerics
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!USE YOEVDF   , ONLY : RVDIFTS
USE YOMCST   , ONLY : RG 

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTOP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTMST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHM1(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCFM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTODC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSOTEU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSOTEV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSOC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUCURR(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCURR(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUDIF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVDIF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDTUTOFD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDTVTOFD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDTUSO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDTVSO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDTUVDF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDTVVDF(KLON,KLEV) 
!     ------------------------------------------------------------------

REAL(KIND=JPRB) ::  ZTCOE(KLON), ZEBSM(KLON,KLEV)

INTEGER(KIND=JPIM) :: ILEVM1, ITOPP1, ITOPM1, JK, JL

REAL(KIND=JPRB) :: ZDISC, ZDISCI, ZFAC, ZQDP, ZHUCURR, ZCONS1,&
                  &ZDUDT, ZDVDT, ZHU2, ZHU3
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VDFDIFM',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

ZCONS1=RG*PTMST
ILEVM1=KLEV-1
ITOPP1=KTOP+1
ITOPM1=KTOP-1

!*         1.1     SETTING OF RIGHT HAND SIDES.

DO JK=KTOP,KLEV
  DO JL=KIDIA,KFDIA
    PUDIF(JL,JK)=PUM1(JL,JK)+PTMST*(PVOM(JL,JK)+PSOTEU(JL,JK))
    PVDIF(JL,JK)=PVM1(JL,JK)+PTMST*(PVOL(JL,JK)+PSOTEV(JL,JK))
  ENDDO
ENDDO

!*         1.2     TOP LAYER ELIMINATION.

DO JL=KIDIA,KFDIA
  ZTCOE(JL)=PCFM(JL,KTOP)
  ZQDP=ZCONS1/(PAPHM1(JL,ITOPP1)-PAPHM1(JL,KTOP))
  ZDISCI=1.0_JPRB+PCFM(JL,KTOP)*ZQDP+(PTODC(JL,KTOP)+PSOC(JL,KTOP))*PTMST
  ZDISC=1.0_JPRB/ZDISCI
  ZEBSM(JL,KTOP)=ZDISC*(PCFM(JL,KTOP)*ZQDP)
  PUDIF(JL,KTOP)=ZDISC*PUDIF(JL,KTOP)
  PVDIF(JL,KTOP)=ZDISC*PVDIF(JL,KTOP)
ENDDO

!*         1.3     ELIMINATION FOR MIDDLE LAYERS.

DO JK=ITOPP1,ILEVM1
  DO JL=KIDIA,KFDIA
    ZQDP=ZCONS1/(PAPHM1(JL,JK+1)-PAPHM1(JL,JK))
    ZFAC=ZTCOE(JL)*ZQDP
    ZTCOE(JL)=PCFM(JL,JK)
    ZDISCI=1.0_JPRB+ZFAC*(1.0_JPRB-ZEBSM(JL,JK-1)) &
     &    +PCFM(JL,JK)*ZQDP+(PTODC(JL,JK)+PSOC(JL,JK))*PTMST
    ZDISC=1.0_JPRB/ZDISCI
    ZEBSM(JL,JK)=ZDISC*(PCFM(JL,JK)*ZQDP)
    PUDIF(JL,JK)=ZDISC*(PUDIF(JL,JK)+ZFAC*PUDIF(JL,JK-1))
    PVDIF(JL,JK)=ZDISC*(PVDIF(JL,JK)+ZFAC*PVDIF(JL,JK-1))
  ENDDO
ENDDO

!*         1.4     BOTTOM LAYER ELIMINATION.

DO JL=KIDIA,KFDIA
  ZQDP=ZCONS1/(PAPHM1(JL,KLEV+1)-PAPHM1(JL,KLEV))
  ZFAC=ZTCOE(JL)*ZQDP
  ZDISCI=1.0_JPRB+ZFAC*(1.0_JPRB-ZEBSM(JL,ILEVM1)) &
   &    +PCFM(JL,KLEV)*ZQDP+(PTODC(JL,KLEV)+PSOC(JL,KLEV))*PTMST
  ZDISC=1.0_JPRB/ZDISCI
  ZHUCURR=PCFM(JL,KLEV)*ZQDP
  PUDIF(JL,KLEV)=ZDISC*(PUDIF(JL,KLEV)+ZHUCURR*PUCURR(JL)+ZFAC*PUDIF(JL,ILEVM1))
  PVDIF(JL,KLEV)=ZDISC*(PVDIF(JL,KLEV)+ZHUCURR*PVCURR(JL)+ZFAC*PVDIF(JL,ILEVM1))
ENDDO

!*         1.5     BACK-SUBSTITUTION.

DO JK=ILEVM1,KTOP,-1
  DO JL=KIDIA,KFDIA
    PUDIF(JL,JK)=PUDIF(JL,JK)+ZEBSM(JL,JK)*PUDIF(JL,JK+1)
    PVDIF(JL,JK)=PVDIF(JL,JK)+ZEBSM(JL,JK)*PVDIF(JL,JK+1)
  ENDDO
ENDDO

!*         1.6     COMPUTATION OF TENDENCIES.

PDTUTOFD(KIDIA:KFDIA,1:ITOPM1)=0.0_JPRB
PDTVTOFD(KIDIA:KFDIA,1:ITOPM1)=0.0_JPRB
PDTUSO  (KIDIA:KFDIA,1:ITOPM1)=0.0_JPRB
PDTVSO  (KIDIA:KFDIA,1:ITOPM1)=0.0_JPRB
PDTUVDF (KIDIA:KFDIA,1:ITOPM1)=0.0_JPRB
PDTVVDF (KIDIA:KFDIA,1:ITOPM1)=0.0_JPRB

DO JK=KTOP,KLEV
  DO JL=KIDIA,KFDIA

!   Compute total tendencies (dynamics + vertical diffusion + SO) 
    ZDUDT = ( PUDIF(JL,JK) - PUM1(JL,JK) ) / PTMST
    ZDVDT = ( PVDIF(JL,JK) - PVM1(JL,JK) ) / PTMST

!   TOFD-tendencies 
    ZHU2=-PTODC(JL,JK)
    PDTUTOFD(JL,JK)=PUDIF(JL,JK)*ZHU2
    PDTVTOFD(JL,JK)=PVDIF(JL,JK)*ZHU2

!   SO-tendencies 
    ZHU3=-PSOC(JL,JK)
    PDTUSO(JL,JK)=PUDIF(JL,JK)*ZHU3+PSOTEU(JL,JK)
    PDTVSO(JL,JK)=PVDIF(JL,JK)*ZHU3+PSOTEV(JL,JK)

!   VDF + TOFD tendencies (= total-SO)
    PDTUVDF(JL,JK)=ZDUDT-PVOM(JL,JK)-PDTUSO(JL,JK)
    PDTVVDF(JL,JK)=ZDVDT-PVOL(JL,JK)-PDTVSO(JL,JK)
  ENDDO
ENDDO


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VDFDIFM',1,ZHOOK_HANDLE)
END SUBROUTINE VDFDIFM
