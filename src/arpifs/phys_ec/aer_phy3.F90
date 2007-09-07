SUBROUTINE AER_PHY3 &
 &( KIDIA  , KFDIA  , KLON   , KTDIA  , KLEV   , KSTART, KSTEP, &
 &  KTRAC  , KAERO  , KFLDX2 , &
 &  PEXTR2 , &
 &  PRS1   , PRSF1  , PAEROP , PCAERO , PDZ    , PCEN  , &
 &  PFPLCL , PFPLCN , PFPLSL , PFPLSN , &
 &  PI     , PL     , PRHCL  , PTP    , PTENC  , PCFLX , &
!  &  PAERDDP, PAERSDM, PAERSRC, PAERSCC, PAERSCL, &
 &  PAERDDP, PAERSDM, PAERSRC, &
 &  PTSPHY )		      

!**** *AER_PHY3* - ROUTINE DEALING WITH THE FINAL AEROSOL COMPUTATIONS:
!                  SCAVENGING, MASS DIAGNOSTICS, AEROSOL-PERTURBED RADIANCES

!      JJ.MORCRETTE , ECMWF
!
!
!**   INTERFACE.
!     ----------
!          *AER_PHY3* IS CALLED FROM *CALLPAR*.
!
! INPUTS:
! -------

! OUTPUTS:
! --------
!
!     EXTERNALS.
!     ----------
!          *AER_SCAVIN*, *AER_SCAVBC*, *AER_BDGTMSS*, *GPNORM3*, *AER_SIXS*
!
!     MODIFICATIONS.
!     -------------
!          Original: JJ.Morcrette, 20060220  
!
!     SWITCHES.
!     --------
!
!     MODEL PARAMETERS
!     ----------------

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

USE YOEAERSRC, ONLY : LEPAERO  ,NMAXTAER , NTAER     ,NTYPAER
USE YOEAERATM, ONLY : LAERSCAV ,LAERSEDIM,LAER6SDIA,LAERGBUD ,&
 & LAERNGAT, LAERCLIMG, LAERCLIMZ
USE YOM_YGFL , ONLY : NAERO, NACTAERO
USE YOEDBUG  , ONLY : KSTPDBG
USE YOMCST   , ONLY : RD, RG
USE YOMDYN   , ONLY : TSTEP
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON
INTEGER(KIND=JPIM),INTENT(IN) :: KTDIA, KLEV
INTEGER(KIND=JPIM),INTENT(IN) :: KSTART, KSTEP
INTEGER(KIND=JPIM),INTENT(IN) :: KTRAC
INTEGER(KIND=JPIM),INTENT(IN) :: KAERO(NAERO)
INTEGER(KIND=JPIM),INTENT(IN) :: KFLDX2

REAL(KIND=JPRB),INTENT(INOUT) :: PEXTR2(KLON,KFLDX2)

REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV), PRS1(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PI(KLON,KLEV)   , PL(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PAEROP(KLON,KLEV,NACTAERO), PCAERO(KLON,KLEV,NACTAERO)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV,KTRAC), PCFLX(KLON,KTRAC)
REAL(KIND=JPRB),INTENT(IN)    :: PDZ(KLON,KLEV), PRHCL(KLON,KLEV), PTP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),PFPLSL(KLON,0:KLEV),PFPLSN(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PAERDDP(KLON,NACTAERO), PAERSDM(KLON,NACTAERO), PAERSRC(KLON,NACTAERO)
!REAL(KIND=JPRB),INTENT(IN)    :: PAERSCC(KLON,NACTAERO), PAERSCL(KLON,NACTAERO)
REAL(KIND=JPRB),INTENT(IN)    :: PTSPHY

REAL(KIND=JPRB),INTENT(INOUT) :: PTENC(KLON,KLEV,KTRAC)


!*   0.5    LOCAL VARIABLES
!           ---------------


INTEGER(KIND=JPIM) :: JAER, JK, JL, JTAER
INTEGER(KIND=JPIM) :: IAERP, ICAER, IENAER, ISTAER, ITAER, IWHAT, IWAVL
INTEGER(KIND=JPIM) :: IEXTR2, ISHFT3X
LOGICAL :: LLPRINT

REAL(KIND=JPRB) :: ZAER(KLON,KLEV) , ZAERNEG(KLON,KLEV),ZBETAB(KLON,KLEV), ZBETAI(KLON,KLEV), ZCLDWAT(KLON,KLEV)
REAL(KIND=JPRB) :: ZDP(KLON,KLEV)  , ZDZ(KLON,KLEV)   , ZRHO(KLON,KLEV)
REAL(KIND=JPRB) :: ZTAER(KLON,KLEV), ZTAERI(KLON,KLEV), ZTAERO(KLON,KLEV,NACTAERO), ZTENV(KLON)
REAL(KIND=JPRB) :: ZTYPDDP(KLON)   , ZTYPSDM(KLON)    , ZTYPSCC(KLON)    , ZTYPSCL(KLON)
REAL(KIND=JPRB) :: ZTYPMSS(KLON)   , ZTYPSRC(KLON)   , ZTYPTAU(KLON)

REAL(KIND=JPRB), ALLOCATABLE :: ZAERMSS(:,:,:),ZAERMSST(:,:), &
  & ZAERTAU(:,:,:),ZAERTAUT(:,:),ZAERTAUI(:), &
  & ZAERSCC(:,:)  ,ZAERSCL(:,:) ,ZAERNGT(:,:)

#include "aer_scavin.intfb.h"
#include "aer_scavbc.intfb.h"
#include "aer_negat.intfb.h"
#include "aer_bdgtmss.intfb.h"
!#include "gpnorm3.intfb.h"
!#include "aer_sixs.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_PHY3',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         0.     PROGNOSTIC AEROSOLS - FINAL COMPUTATIONS
!                 ----------------------------------------

!*         0.1    SWITCHING ON POSSIBLE DEBUG PRINTS AND ALLOCATING MEMORY
!                 --------------------------------------------------------

LLPRINT=.FALSE.
DO JL=1,3
  IF (KSTEP == KSTPDBG(JL)) THEN
    LLPRINT=.TRUE.
  ENDIF
ENDDO
IAERP=MIN(6,NACTAERO)
ISHFT3X=1

ALLOCATE( ZAERMSS(KLON,KLEV,NACTAERO) )
ALLOCATE( ZAERMSST(KLON,NACTAERO) )
ALLOCATE( ZAERTAU(KLON,KLEV,NACTAERO) )
ALLOCATE( ZAERTAUT(KLON,NACTAERO) )
ALLOCATE( ZAERTAUI(KLON) )
ALLOCATE( ZAERSCC(KLON,NACTAERO) )
ALLOCATE( ZAERSCL(KLON,NACTAERO) )
ALLOCATE( ZAERNGT(KLON,NACTAERO) )

ZAERMSS(:,:,:)=0._JPRB
ZAERMSST(:,:) =0._JPRB
ZAERTAU(:,:,:)=0._JPRB
ZAERTAUT(:,:) =0.-JPRB
ZAERTAUI(:)   =0._JPRB
ZAERSCC(:,:)  =0._JPRB
ZAERSCL(:,:)  =0._JPRB
ZAERNGT(:,:)  =0._JPRB


!*         1.     SCAVENGING OF PROGNOSTIC AEROSOLS FROM PRECIPITATION
!                 ----------------------------------------------------

! Caution: all aerosol mass mixing ratios are in kg kg-1
! but scavenging routines and optical thickness diagnostics need aerosol 
! concentration in kg cm-3

!  CALL AER_UNIT_CONV &
!    &( KIDIA , KFDIA , KLON, KLEV, NACTAERO, 0, &
!    &  ZRHO  , PAEROP, &
!    &  PCAERO )


! OB: the tendency entering the scavenging routines contain the tendencies 
! from previous processes transformed into kg cm-3 s-1
! Caution: scavenging routines see aerosol concentration in kg cm-3
  
IF (LAERSCAV) THEN

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZRHO(JL,JK)=PRSF1(JL,JK)/(RD*PTP(JL,JK))
      ZDP(JL,JK)= PRS1(JL,JK) - PRS1(JL,JK-1)
      ZDZ(JL,JK)= ZDP(JL,JK) / (ZRHO(JL,JK)*RG)  
    ENDDO
  ENDDO

!-- following line is useless
!  ZTAERO(KIDIA:KFDIA,1:KLEV,1:NACTAERO) = PTENC(KIDIA:KFDIA,1:KLEV,KAERO(1):KAERO(NACTAERO))
     
  DO JAER=1,NACTAERO

!* USING CURRENT LARGE-SCALE PRECIPITATION FLUXES

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZAER(JL,JK)=PAEROP(JL,JK,JAER)
        ZTAERI(JL,JK)=PTENC(JL,JK,KAERO(JAER))

        ZBETAI(JL,JK)=0._JPRB
        ZBETAB(JL,JK)=0._JPRB
        ZCLDWAT(JL,JK)=MAX(0._JPRB, PL(JL,JK)+PI(JL,JK))
        ZTAER(JL,JK)=0._JPRB
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZTENV(JL)=0._JPRB
    ENDDO

!!-- both SCAVIN and SCAVBC are entered with kg cm-3    
!-- both SCAVIN and SCAVBC are entered with kg kg-1

    CALL AER_SCAVIN &
      &( KIDIA, KFDIA, KLON , KLEV  , JAER  , KSTART , KSTEP , &
      &  ZDP  , ZDZ  , ZRHO , PFPLSL, PFPLSN, ZCLDWAT, ZAER  , ZTAERI, PTSPHY, &
      &  ZTAER, ZTENV )

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERI(JL,JK)=ZTAER(JL,JK)
        ZTAER(JL,JK)=0._JPRB
      ENDDO
    ENDDO

    CALL AER_SCAVBC &
      &( KIDIA , KFDIA  , KLON  , KLEV  , JAER , KSTEP , &
      &  PFPLSL, PFPLSN , ZAER  , ZTAERI, PTSPHY, &
      &  ZTAER )

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERO(JL,JK,JAER)=ZTAER(JL,JK)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZAERSCL(JL,JAER)=ZTENV(JL)
    ENDDO


!* USING CURRENT CONVECTIVE PRECIPITATION FLUXES

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERI(JL,JK)=ZTAERO(JL,JK,JAER)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZTENV(JL)=0._JPRB
    ENDDO

    CALL AER_SCAVIN &
      &( KIDIA, KFDIA, KLON , KLEV  , JAER  , KSTART , KSTEP , &
      &  ZDP  , ZDZ  , ZRHO , PFPLCL, PFPLCN, ZCLDWAT, ZAER  , ZTAERI, PTSPHY, &
      &  ZTAER, ZTENV )

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERI(JL,JK)=ZTAER(JL,JK)
        ZTAER(JL,JK)=0._JPRB
      ENDDO
    ENDDO

    CALL AER_SCAVBC &
      &( KIDIA , KFDIA  , KLON  , KLEV  , JAER , KSTEP , &
      &  PFPLCL, PFPLCN , ZAER  , ZTAERI, PTSPHY, &
      &  ZTAER )

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERO(JL,JK,JAER)=ZTAER(JL,JK)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZAERSCC(JL,JAER)=ZTENV(JL)
    ENDDO

  ENDDO

! Caution: tendencies are put from kg cm-3 s-1 back to kg kg-1 s-1

!    CALL AER_UNIT_CONV &
!      &( KIDIA , KFDIA , KLON, KLEV, NACTAERO, 1, &
!      &	 ZRHO  , ZAEROT, &
!      &  ZTAERO )

  PTENC(KIDIA:KFDIA,1:KLEV,KAERO(1):KAERO(NACTAERO)) = ZTAERO(KIDIA:KFDIA,1:KLEV,1:NACTAERO)

  IF (LLPRINT .AND. (PCFLX(KIDIA,KAERO(3)) /= 0._JPRB .OR. PCFLX(KIDIA,KAERO(6)) /= 0._JPRB)) THEN
    DO JK=45,KLEV
      WRITE(UNIT=NULOUT,FMT='(1x,''CP6Scav'',3I3,12E12.5)') KSTEP,JK,KIDIA,&
        & (PCEN(KIDIA,JK,KAERO(JAER)),PTENC(KIDIA,JK,KAERO(JAER)),JAER=1,IAERP)
    ENDDO
  ENDIF
          
ENDIF

!*         7.2    ELIMINATION OF NEGATIVE PROGNOSTIC AEROSOL CONCENTRATIONS
!                 ---------------------------------------------------------

IF (LAERNGAT) THEN
  DO JAER=1,NACTAERO
!    IF (LDSLPHY) THEN
!    ELSE
      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZAER(JL,JK)  =PAEROP(JL,JK,JAER)
          ZTAERI(JL,JK)=PTENC(JL,JK,KAERO(JAER))
        ENDDO
      ENDDO
!    ENDIF

    CALL AER_NEGAT &
      & ( KIDIA   , KFDIA , KLON , KLEV, &
      &   PTSPHY  , &
      &   ZAER    , ZTAERI, PRS1, &
      &   ZAERNEG , ZTAER )  

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERO(JL,JK,JAER)=ZTAER(JL,JK)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZAERNGT(JL,JAER)=ZAERNEG(JL,KLEV)
    ENDDO
  ENDDO

  PTENC(KIDIA:KFDIA,1:KLEV,KAERO(1):KAERO(NACTAERO)) = ZTAERO(KIDIA:KFDIA,1:KLEV,1:NACTAERO)
ENDIF




!*         2.      VERTICALLY INTEGRATED MASS AND TOTAL OPTICAL DEPTH
!                  -------------------------------------------------- 

IF (LAERCLIMG .OR. LAERCLIMZ) THEN
! BEN
  IWHAT=2
  IWAVL=8
ELSEIF (LEPAERO) THEN
  IWHAT=0
  IWAVL=8
ENDIF
!
!-- Caution: if LEPAERO=.T., PAEROP is in kg kg-1 and  ZCAERO is in kg cm-3 
! optical thicknesses can be computed over the 14 following wavelengths:
! (340)(380)400 440 469 500 532 550 645 670 800 858 865(1020)1240 1640 2130 
!                   ---         ---     ---         ---      ---- ---- ---- MODIS
!  ---  ---     xxx     ---             xxx         xxx xxxx                AERONET

CALL AER_BDGTMSS &
  & ( KIDIA, KFDIA , KLON  , KLEV, NACTAERO, IWHAT, IWAVL, KSTART, KSTEP, &
  &   PRS1 , PAEROP, PCAERO, PDZ , PRHCL, PCFLX, &
  &   ZAERMSS, ZAERMSST, ZAERTAU , ZAERTAUT, ZAERTAUI &
  & )

!*         3.      STORE VARIOUS AEROSOL DIAGNOSTICS AND SURFACE FIELDS
!                  ---------------------------------------------------- 

DO JL=KIDIA,KFDIA
  PEXTR2(JL,1)=PEXTR2(JL,1) + ZAERTAUI(JL) * TSTEP
ENDDO

!-- if NACTAERO <= 3 store separately sources and contributions to sinks as 2-D extra fields

IF (NACTAERO <= 3) THEN
!-- store source flux
  DO JAER=1,NACTAERO
    IEXTR2=ISHFT3X+JAER
    DO JL=KIDIA,KFDIA
      PEXTR2(JL,IEXTR2)=PEXTR2(JL,IEXTR2) + PAERSRC(JL,JAER) * TSTEP
    ENDDO
  ENDDO
!-- store dry deposition flux
  DO JAER=1,NACTAERO
    IEXTR2=1*NACTAERO+ISHFT3X+JAER
    DO JL=KIDIA,KFDIA
      PEXTR2(JL,IEXTR2)=PEXTR2(JL,IEXTR2) + PAERDDP(JL,JAER) * TSTEP        
    ENDDO
  ENDDO
!-- store sedimentation flux
  DO JAER=1,NACTAERO
    IEXTR2=2*NACTAERO+ISHFT3X+JAER
    DO JL=KIDIA,KFDIA
      PEXTR2(JL,IEXTR2)=PEXTR2(JL,IEXTR2) + PAERSDM(JL,JAER) * TSTEP        
    ENDDO
  ENDDO
!-- store wet deposition flux (in-cloud+ below cloud) for large-scale precipitation
  DO JAER=1,NACTAERO
    IEXTR2=3*NACTAERO+ISHFT3X+JAER
    DO JL=KIDIA,KFDIA
      PEXTR2(JL,IEXTR2)=PEXTR2(JL,IEXTR2) + ZAERSCL(JL,JAER) * TSTEP        
    ENDDO
  ENDDO
!-- store wet deposition flux (in-cloud+ below cloud) for convective precipitation
  DO JAER=1,NACTAERO
    IEXTR2=4*NACTAERO+ISHFT3X+JAER
    DO JL=KIDIA,KFDIA
      PEXTR2(JL,IEXTR2)=PEXTR2(JL,IEXTR2) + ZAERSCC(JL,JAER) * TSTEP        
    ENDDO
  ENDDO
!-- store vertically integerated mass 
  DO JAER=1,NACTAERO
    IEXTR2=5*NACTAERO+ISHFT3X+JAER
    DO JL=KIDIA,KFDIA
      PEXTR2(JL,IEXTR2)=PEXTR2(JL,IEXTR2) + ZAERMSST(JL,JAER) * TSTEP        
    ENDDO
  ENDDO

!-- store optical thickness for individual aerosol type (summing the optical 
!       thickness from individual bins) 
!   store between 1+5*NACTAERO+1 and 1+5*NACTAERO+nTYP  
  ICAER=0
  IENAER=0
  DO JTAER=1,NMAXTAER
    IF (NTYPAER(JTAER) /= 0) THEN
      ICAER=ICAER+1
      ITAER=NTYPAER(JTAER)
      IENAER=IENAER+ITAER
      ISTAER=IENAER-ITAER+1
      DO JL=KIDIA,KFDIA
        ZTYPTAU(JL)=0._JPRB
      ENDDO
      DO JAER=ISTAER,IENAER
        DO JL=KIDIA,KFDIA
          ZTYPTAU(JL)=ZTYPTAU(JL)+ZAERTAUT(JL,JAER)
        ENDDO
      ENDDO
      IEXTR2=6*NACTAERO+ISHFT3X+ICAER
      DO JL=KIDIA,KFDIA
        PEXTR2(JL,IEXTR2)=PEXTR2(JL,IEXTR2)+ZTYPTAU(JL) * TSTEP      
      ENDDO
    ENDIF
  ENDDO

ELSE 

!-- store the total for individual aerosol type, but summed over NTYPAER bins, of: 
!       source flux
!       dry deposition flux
!       sedimentation flux
!       wet deposition flux (in-cloud+ below cloud) for large-scale precipitation
!       wet deposition flux (in-cloud+ below cloud) for convective precipitation
!       optical thickness
!       vertically integrated mass
 
!   store between 1+1 and 1+(7*NTYPAER(active))  
  ICAER=0
  IENAER=0
  DO JTAER=1,NMAXTAER
    IF (NTYPAER(JTAER) /= 0) THEN
      ICAER=ICAER+1
      ITAER=NTYPAER(JTAER)
      IENAER=IENAER+ITAER
      ISTAER=IENAER-ITAER+1
      DO JL=KIDIA,KFDIA
        ZTYPSRC(JL)=0._JPRB
        ZTYPDDP(JL)=0._JPRB
        ZTYPSDM(JL)=0._JPRB
        ZTYPSCL(JL)=0._JPRB
        ZTYPSCC(JL)=0._JPRB
        ZTYPTAU(JL)=0._JPRB
        ZTYPMSS(JL)=0._JPRB
      ENDDO
      DO JAER=ISTAER,IENAER
        DO JL=KIDIA,KFDIA
          ZTYPSRC(JL)=ZTYPSRC(JL)+PAERSRC(JL,JAER)
          ZTYPDDP(JL)=ZTYPDDP(JL)+PAERDDP(JL,JAER)
          ZTYPSDM(JL)=ZTYPSDM(JL)+PAERSDM(JL,JAER)
          ZTYPSCL(JL)=ZTYPSCL(JL)+ZAERSCL(JL,JAER)
          ZTYPSCC(JL)=ZTYPSCC(JL)+ZAERSCC(JL,JAER)
          ZTYPTAU(JL)=ZTYPTAU(JL)+ZAERTAUT(JL,JAER)
          ZTYPMSS(JL)=ZTYPMSS(JL)+ZAERMSST(JL,JAER)
        ENDDO
      ENDDO

      IF ( NTAER <= 2 ) THEN  
	  
!-- store 6 terms: works only if at most 2 aerosol types whatever the number of bins
!-- store the 6 terms: the total for individual aerosol type, but summed over NTYPAER bins, of: 
!       source flux
!       dry deposition flux
!       sedimentation flux
!       wet deposition flux (in-cloud+ below cloud) for large-scale precipitation
!       wet deposition flux (in-cloud+ below cloud) for convective precipitation
!       optical thickness
 
        IEXTR2=ISHFT3X+(ICAER-1)*7
        DO JL=KIDIA,KFDIA
          PEXTR2(JL,IEXTR2+1)=PEXTR2(JL,IEXTR2+1)+ZTYPSRC(JL) * TSTEP
          PEXTR2(JL,IEXTR2+2)=PEXTR2(JL,IEXTR2+2)+ZTYPDDP(JL) * TSTEP      
          PEXTR2(JL,IEXTR2+3)=PEXTR2(JL,IEXTR2+3)+ZTYPSDM(JL) * TSTEP
          PEXTR2(JL,IEXTR2+4)=PEXTR2(JL,IEXTR2+4)+ZTYPSCL(JL) * TSTEP
          PEXTR2(JL,IEXTR2+5)=PEXTR2(JL,IEXTR2+5)+ZTYPSCC(JL) * TSTEP
          PEXTR2(JL,IEXTR2+6)=PEXTR2(JL,IEXTR2+6)+ZTYPTAU(JL) * TSTEP
          PEXTR2(JL,IEXTR2+7)=PEXTR2(JL,IEXTR2+7)+ZTYPMSS(JL) * TSTEP
        ENDDO

      ELSEIF ( NTAER <= 6 ) THEN
!-- store 4 terms: works for up to 4 aerosol types whatever the number of bins
! source, [dry dep+sedim + scav large-scale + scav convect], opt thickness, total mass
        IEXTR2=ISHFT3X+(ICAER-1)*4
        DO JL=KIDIA,KFDIA
          PEXTR2(JL,IEXTR2+1)=PEXTR2(JL,IEXTR2+1)+ZTYPSRC(JL) * TSTEP
          PEXTR2(JL,IEXTR2+2)=PEXTR2(JL,IEXTR2+2)+ &
            & ( ZTYPDDP(JL) + ZTYPSDM(JL) + ZTYPSCL(JL) + ZTYPSCC(JL) ) * TSTEP
          PEXTR2(JL,IEXTR2+3)=PEXTR2(JL,IEXTR2+3)+ZTYPTAU(JL) * TSTEP
          PEXTR2(JL,IEXTR2+4)=PEXTR2(JL,IEXTR2+4)+ZTYPMSS(JL) * TSTEP
        ENDDO
      ENDIF
    ENDIF
  ENDDO

ENDIF

!*         4.      MASS BUDGET OF TRACERS
!                  ----------------------

IF (LAERGBUD) THEN
!    CALL GPNORM3 (PGFL, YAERO%NACTAERO, NACTAERO )
ENDIF


IF (LAERCLIMG .OR. LAERCLIMZ) THEN
  DO JAER=1,NACTAERO
    DO JL=KIDIA,KFDIA
      PEXTR2(JL,9+JAER)=ZAERTAUT(JL,JAER)
    ENDDO
  ENDDO     
ELSEIF (.NOT.LAERSEDIM) THEN
  DO JAER=1,NACTAERO
    DO JL=KIDIA,KFDIA
      PEXTR2(JL,9+JAER)=0._JPRB
    ENDDO
  ENDDO
ENDIF


!*         5.       RADIANCE DIAGNOSTICS WITH 6S SW RT CODE
!                   ---------------------------------------

IF (LAER6SDIA) THEN
!  CALL AER_SIXS
ENDIF


!*         6.       RELEASE LOCAL MEMORY
!                   --------------------
 
DEALLOCATE( ZAERMSS )
DEALLOCATE( ZAERMSST )
DEALLOCATE( ZAERTAU )
DEALLOCATE( ZAERTAUT )
DEALLOCATE( ZAERTAUI ) 
DEALLOCATE( ZAERSCC )
DEALLOCATE( ZAERSCL )
DEALLOCATE( ZAERNGT )

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_PHY3',1,ZHOOK_HANDLE)
END SUBROUTINE AER_PHY3

