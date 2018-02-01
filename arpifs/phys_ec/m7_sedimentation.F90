SUBROUTINE M7_SEDIMENTATION &
  &( YGFL,KIDIA   , KFDIA , KLON, KLEV, & ! ECMWF indices
  &  PXTM1   , PXTTE ,             & !   "   tracers
  &  PTP1    ,                     & !   "   temperature
  &  PQP1    ,                     & !   "   humidity
  &  PAPP1   , PAPHP1,             & !   "   pressure (full/half levels)
  &  PRHOA   , PDENSAER, PRWET,    & !
  &  PTSPHY  , PAERODDF            &
  &)
                            
  !     -----------------------------------------------------------------------
  !
  !     **** sedimentation  -  calculation of sedimentation velocities
  !     
  !     Authors:
  !     --------
  !     Michael Schulz, LSCE                           5.2.2001
  !     Philip Stier, MPI    (adaption to ECHAM5/HAM)      2002
  !
  !     JJMorcrette, 20091112, Adaptation to ECMWF IFS
  !
  !     interface
  !     ---------
  !      input 
  !       pressure difference and midpoint pressure
  !       temperature
  !       accumulated tracer mixing ratios 
  !       old sedimentation flux
  !      output 
  !       accumulated tracer mixing ratios 
  !       new sedimentation flux to be found in AEROSOL_PROGNOS fields
  !
  !     method
  !     ------
  !     
  !     returns the changed tracer mixing ratio 
  !     expects that the aerosol tracers are in the tracer fields
  !     in the order explained in the aerosol module
  !
  !     Loop is done per aerosol mode, which shall be affected by sedimentation
  !     Modes treated must be "behind" each other in the tracer field
  !     and are identified by mode names such as cimode,csmode...
  !
  !     References:
  !     ----------=
  !     Seinfeld & Pandis (1998)
  !     -----------------------------------------------------------------------
  !
  !     INPUT ARGUMENTS.
  !     ----- ----------
  !    Variables in routine    
  !  zxtp1     : tracer mixing ratio including tendency

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

!  USE mo_kind,         ONLY: dp
!  USE mo_time_control, ONLY: time_step_len,        delta_time
!  USE mo_tracer,       ONLY: ntrac,                trlist,    &
!                             AEROSOLNUMBER,        AEROSOLMASS
!  USE mo_constants,    ONLY: rd,        vtmpc1,    g, tmelt
!  USE mo_aero_m7,      ONLY: sigma,     sigmaln,   cmedr2mmedr
!  USE mo_aero_mem,     ONLY: sed, vsediment, rwet, densaer

!USE YOMCST    ,ONLY : RD, RG, RTT 
USE YOMCST   , ONLY : RG, RTT 
!USE YOETHF    ,ONLY : RVTMP2
USE YO_AERO_M7,ONLY : NTRAC, NMOD, NMODE, &
  &                   SIGMA, SIGMALN,     &
  &                   CMEDR2MMEDR, CPHAS, &
  &                   LSEDI
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOE_AERODIAG, ONLY : NPAERODIAG, JPAERODIAG_SDM
 
  IMPLICIT NONE

!--- Arguments:
  
TYPE(TYPE_GFLD)   ,INTENT(INOUT) :: YGFL
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA, KFDIA, KLON, KLEV
REAL(KIND=JPRB),INTENT(IN) :: PTP1(KLON ,KLEV)        , PQP1(KLON ,KLEV)      ,&
  &                           PAPP1(KLON ,KLEV)       , PAPHP1(KLON ,KLEV+1)  ,&
  &                           PDENSAER(KLON,KLEV,NMOD), PRHOA(KLON ,KLEV)     ,&
  &                           PRWET(KLON,KLEV,NMOD)
REAL(KIND=JPRB),INTENT(IN) :: PTSPHY

REAL(KIND=JPRB),INTENT(IN) :: PXTM1(KLON ,KLEV,NTRAC)
  
REAL(KIND=JPRB),INTENT(INOUT) :: PXTTE(KLON ,KLEV,NTRAC), PAERODDF(KLON,YGFL%NACTAERO,NPAERODIAG)

!--- Diagnostic stream:

!REAL(KIND=JPRB),      POINTER :: rwet_p(:,:,:)
!REAL(KIND=JPRB),      POINTER :: densaer_p(:,:,:)
!REAL(KIND=JPRB),      POINTER :: sed_p(:,:)
!REAL(KIND=JPRB),      POINTER :: vsediment_p(:,:)

!--- Local variables:

INTEGER(KIND=JPIM) :: JK, JT, IMOD
REAL(KIND=JPRB) :: ZSLINNFAC

REAL(KIND=JPRB) :: ZMD(KLON ,KLEV),      ZVT(KLON ,KLEV),     &
  &                ZTP1(KLON ,KLEV),     ZTEMPC(KLON ,KLEV),  &
  &                ZVIS(KLON ,KLEV),     ZLAIR(KLON ,KLEV),   &
  &                ZDENSAIR(KLON ,KLEV), ZQP1(KLON ,KLEV),    &
  &                ZDPG(KLON ,KLEV),     ZDZ(KLON ,KLEV),     &
  &                ZSEDTEND(KLON ,KLEV), ZSEDFLUX(KLON ,KLEV)
             

REAL(KIND=JPRB) :: ZXTP1(KLON ,KLEV,NTRAC)


REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_SEDIMENTATION',0,ZHOOK_HANDLE)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO)
  !--- 0) Initialisations:

  !--- Calculate tracer mixing ratios at t=t+1:

  ZXTP1(KIDIA:KFDIA,:,:)=PXTM1(KIDIA:KFDIA,:,:)+PXTTE(KIDIA:KFDIA,:,:)*PTSPHY


  !--- 1) Calculate meteorological/thermodynamical parameters:
  
  !--- Temperature in °C at t=t+1:

  ZTP1(KIDIA:KFDIA,:)= PTP1(KIDIA:KFDIA,:)
  ZTEMPC(KIDIA:KFDIA,:) = ZTP1(KIDIA:KFDIA,:) - RTT

  !---  Dynamic viscosity of air after Prup.Klett: zvis [Pa s]

  WHERE(ZTEMPC(KIDIA:KFDIA,:) >= 0._JPRB)
     ZVIS(KIDIA:KFDIA,:)=(1.718_JPRB + 0.0049_JPRB*ZTEMPC(KIDIA:KFDIA,:))*1.E-5_JPRB
  ELSEWHERE
     ZVIS(KIDIA:KFDIA,:)=(1.718_JPRB + 0.0049_JPRB*ZTEMPC(KIDIA:KFDIA,:) - 1.2E-05_JPRB*(ZTEMPC(KIDIA:KFDIA,:)**2))*1.E-5_JPRB
  ENDWHERE

  !--- Mean free path of air after Prupp. Klett: zlair [10^-6 m]

  ZLAIR(KIDIA:KFDIA,:) = 0.066_JPRB *(1.01325E+5_JPRB/PAPP1(KIDIA:KFDIA,:))*(ZTP1(KIDIA:KFDIA,:)/293.15_JPRB)*1.E-06_JPRB

  !--- Density of air:

  ZQP1(KIDIA:KFDIA,:)=PQP1(KIDIA:KFDIA,:)

  ZDENSAIR(KIDIA:KFDIA,:)=PRHOA(KIDIA:KFDIA,:)

  !--- Air mass auxiliary variable:

  !    Uppermost level:

  ZDPG(KIDIA:KFDIA,1)=2._JPRB*(PAPHP1(KIDIA:KFDIA,2)-PAPP1(KIDIA:KFDIA,1))/RG

  !    Other levels:

  DO JK=2, KLEV
     
     ZDPG(KIDIA:KFDIA,JK)=(PAPHP1(KIDIA:KFDIA,JK+1)-PAPHP1(KIDIA:KFDIA,JK))/RG

  ENDDO

  !--- Layer thickness:

  ZDZ(KIDIA:KFDIA,:)=ZDPG(KIDIA:KFDIA,:)/ZDENSAIR(KIDIA:KFDIA,:)


  !--- 2) Calculate sedimentation:

  DO JT = 1, NTRAC

     ZSEDFLUX(KIDIA:KFDIA,1:KLEV)=0._JPRB


     !--- Lookup mode of the tracer:
        
!     imod=trlist%ti(jt)%mode
     IMOD = NMODE(JT)

!     IF (trlist%ti(jt)%nsedi/=0) THEN 
     IF (LSEDI(JT)) THEN

!        rwet_p      => rwet(imod)%ptr
!        densaer_p   => densaer(imod)%ptr
!        sed_p       => sed(jt)%ptr
!        vsediment_p => vsediment(jt)%ptr

        !--- Select diameter and limit it to maximal 50 um:
        !
        !    If tracer is:
        !
        !       aerosol number mixing ratio: use number median radius
        !       aerosol mass   mixing ratio: use mass   median radius

!        IF (trlist%ti(jt)%nphase==AEROSOLNUMBER) THEN 
        IF (CPHAS(JT) == 'ANU') THEN

           ZMD(KIDIA:KFDIA,:)=MIN( PRWET(KIDIA:KFDIA,:,IMOD)*2._JPRB ,  50.E-6_JPRB)

!        ELSE IF (trlist%ti(jt)%nphase==AEROSOLMASS) THEN
        ELSEIF (CPHAS(JT) == 'AMS') THEN

           ZMD(KIDIA:KFDIA,:)=MIN( PRWET(KIDIA:KFDIA,:,IMOD)*CMEDR2MMEDR(IMOD)*2._JPRB , 50.E-6_JPRB)

        ENDIF

        !--- Slinn correction for sedimentation velocity of a 
        !    size distribution with a given sigma:

        ZSLINNFAC=SIGMA(IMOD)**(2._JPRB*SIGMALN(IMOD))


        WHERE (ZMD(KIDIA:KFDIA,:) > 0._JPRB) 

           !--- Stokes-velocity (S&P, Equation 8.42):

           ZVT(KIDIA:KFDIA,:)=2._JPRB/9._JPRB*(PDENSAER(KIDIA:KFDIA,:,IMOD)-ZDENSAIR(KIDIA:KFDIA,:)) *&
             &                RG/ZVIS(KIDIA:KFDIA,:)*(ZMD(KIDIA:KFDIA,:)/2._JPRB)**2._JPRB

           !--- With cunnigham slip- flow correction (S&P, Equation 8.34):

           ZVT(KIDIA:KFDIA,:) = ZVT(KIDIA:KFDIA,:) * ZSLINNFAC       *&
             &                  (1._JPRB+ 1.257_JPRB*ZLAIR(KIDIA:KFDIA,:)/ZMD(KIDIA:KFDIA,:)*2._JPRB +&
             &                  0.4_JPRB*ZLAIR(KIDIA:KFDIA,:)/ZMD(KIDIA:KFDIA,:)*2._JPRB *&
             &                  EXP(-1.1_JPRB/(ZLAIR(KIDIA:KFDIA,:)/ZMD(KIDIA:KFDIA,:)*2._JPRB)) )

           !--- Calculate sedimentation in terms of mixing ratio tendencies:

           !--- Limit loss to the content of box:
           !    Multilayer crossing is not realised here as sedimentation 
           !    velocity is in effect limited to dz/dt (grid velocity).
           !    
           !    zvt=dz(dep)/dt

           !--- Limit zvt to the grid velocity dz(grid)/dt (no multilayer crossing):

           ZVT(KIDIA:KFDIA,:)=MIN( ZVT(KIDIA:KFDIA,:) , ZDZ(KIDIA:KFDIA,:)/PTSPHY )

           !--- Loss in terms of mixing ratio tendency:
           
           ZSEDTEND(KIDIA:KFDIA,:)=MAX(0._JPRB,MIN(ZXTP1(KIDIA:KFDIA,:,JT)/PTSPHY, ZXTP1(KIDIA:KFDIA,:,JT) *&
             &                                   ZVT(KIDIA:KFDIA,:)/ZDZ(KIDIA:KFDIA,:) ))

           !--- Apply loss throughout the column of mixing ratio tendencies:

           PXTTE(KIDIA:KFDIA,:,JT)= PXTTE(KIDIA:KFDIA,:,JT)-ZSEDTEND(KIDIA:KFDIA,:)

           !--- Transfer loss from mixing ratio tendency [kg/kg] 
           !    to sedimentation flux [kg m-2 s-1]:

           ZSEDFLUX(KIDIA:KFDIA,:) = ZSEDTEND(KIDIA:KFDIA,:) *ZDPG(KIDIA:KFDIA,:)

        ELSEWHERE

           ZSEDFLUX(KIDIA:KFDIA,:) = 0._JPRB 
           ZVT(KIDIA:KFDIA,:) =0._JPRB

        ENDWHERE


        !--- Re-convert sedimentation flux and add it to the mixing ratio tendency
        !    of the box below (conversion with zdpg of the box below): 
        
        PXTTE(KIDIA:KFDIA,2:KLEV,JT) = PXTTE(KIDIA:KFDIA,2:KLEV,JT)&
          & + (ZSEDFLUX(KIDIA:KFDIA,1:(KLEV-1))/ZDPG(KIDIA:KFDIA,2:KLEV))

        !--- Store sedimentation in [kg/m2] for diagnostics:
        !    Note: diagnostics has to be integrated over
        !          delta_time not PTSPHY

!        sed_p(kidia:kfdia,krow)=sed_p(kidia:kfdia,krow)+zsedflux(kidia:kfdia,klev)*delta_time

        !--- Store sedimentation velocity for diagnostics:

!        vsediment_p(kidia:kfdia,krow)=zvt(kidia:kfdia,klev)

     ENDIF ! nsedi /=0

     PAERODDF(KIDIA:KFDIA,JT,JPAERODIAG_SDM) = ZSEDFLUX(KIDIA:KFDIA,KLEV)

  ENDDO !jt=1, ntrac

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('M7_SEDIMENTATION',1,ZHOOK_HANDLE)
END SUBROUTINE M7_SEDIMENTATION
