SUBROUTINE AER_PHY3 &
 &( KIDIA  , KFDIA  , KLON   , KTDIA  , KLEV , KSTART, KSTEP, &
 &  KTRAC  , KAERO  , KFLDX  , KFLDX2 , KLEVX, &
 &  PEXTRA , PEXTR2 , &
 &  PRS1   , PRSF1  , PAEROP , PCAERO , PDZ  , PCEN  , &
 &  PFPLCL , PFPLCN , PFPLSL , PFPLSN , &
 &  PAP    , PIP    , PLP    , PLU    , PQP  , PTP   , PTENC  , PCFLX , &
 &  PAERDDP, PAERSDM, PAERSRC, PTAUAER, &
 &  PAERODDF,PTSPHY )      

!**** *AER_PHY3* - ROUTINE DEALING WITH THE FINAL AEROSOL COMPUTATIONS:
!                  SCAVENGING, MASS DIAGNOSTICS, AEROSOL-PERTURBED RADIANCES

!      JJ.MORCRETTE , ECMWF


!**   INTERFACE.
!     ----------
!          *AER_PHY3* IS CALLED FROM *CALLPAR*.

! INPUTS:
! -------

! OUTPUTS:
! --------

!     EXTERNALS.
!     ----------
!          *AER_CGROWTH*, *AER_SCAVIN*, *AER_SCAVBC*, *AER_BDGTMSS*, *AER_SIXS*

!     MODIFICATIONS.
!     -------------
!          Original: JJ.Morcrette, 20060220  

!     SWITCHES.
!     --------

!     MODEL PARAMETERS
!     ----------------

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

USE YOEAERSRC, ONLY : LEPAERO  ,NMAXTAER , NTAER     ,NTYPAER
USE YOEAERATM, ONLY : LAERSCAV,LAER6SDIA,LAERHYGRO, &
 & LAERNGAT, LAERCLIMG, LAERCLIMZ, NXT3DAER
USE YOM_YGFL , ONLY : NAERO, NACTAERO
USE YOEDBUG  , ONLY : KSTPDBG, NSTPDBG
USE YOMCST   , ONLY : RD, RG
USE YOMDYN   , ONLY : TSTEP
USE YOMLUN   , ONLY : NULOUT, NULERR

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON
INTEGER(KIND=JPIM),INTENT(IN) :: KTDIA, KLEV
INTEGER(KIND=JPIM),INTENT(IN) :: KSTART, KSTEP
INTEGER(KIND=JPIM),INTENT(IN) :: KTRAC
INTEGER(KIND=JPIM),INTENT(IN) :: KAERO(NAERO)
INTEGER(KIND=JPIM),INTENT(IN) :: KFLDX, KFLDX2, KLEVX

REAL(KIND=JPRB),INTENT(INOUT) :: PEXTRA(KLON,KLEVX,KFLDX),PEXTR2(KLON,KFLDX2)

REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV), PRS1(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PAP(KLON,KLEV)  , PIP(KLON,KLEV)  , PLP(KLON,KLEV)    , PLU(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PAEROP(KLON,KLEV,NACTAERO), PCAERO(KLON,KLEV,NACTAERO)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV,KTRAC), PCFLX(KLON,KTRAC)
REAL(KIND=JPRB),INTENT(IN)    :: PDZ(KLON,KLEV), PQP(KLON,KLEV), PTP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),PFPLSL(KLON,0:KLEV),PFPLSN(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PAERDDP(KLON,NACTAERO), PAERSDM(KLON,NACTAERO), PAERSRC(KLON,NACTAERO)
REAL(KIND=JPRB),INTENT(IN)    :: PTSPHY

REAL(KIND=JPRB),INTENT(INOUT) :: PTENC(KLON,KLEV,KTRAC)
REAL(KIND=JPRB),INTENT(OUT)   :: PAERODDF(KLON,NACTAERO,7)
REAL(KIND=JPRB),INTENT(OUT)   :: PTAUAER(KLON,KLEV,6)

!*   0.5    LOCAL VARIABLES
!           ---------------


INTEGER(KIND=JPIM) :: JAER, JK, JL, JTAER, JWAVL
INTEGER(KIND=JPIM) :: IAER, ICAER, IENAER, IEX3D, IFLAG, ISTAER, ITAER, IWHAT, INWAVL, ITWAVL(17)
INTEGER(KIND=JPIM) :: INBSS, INBDU, INBOM, INBBC, INBSU, INBST
INTEGER(KIND=JPIM) :: ISBC1, ISBC2, ISOM1, ISOM2, ISCAV, IEXTR2, ISHIFT1
LOGICAL :: LLPRINT

REAL(KIND=JPRB) :: ZAEROK(KLON,KLEV,NACTAERO), ZTAEROK(KLON,KLEV,NACTAERO)
REAL(KIND=JPRB) :: ZAEROM(KLON,KLEV,NACTAERO)

REAL(KIND=JPRB) :: ZAER(KLON,KLEV) , ZAERNEG(KLON,KLEV),ZBETAB(KLON,KLEV), ZBETAI(KLON,KLEV)
REAL(KIND=JPRB) :: ZAP(KLON,KLEV)  , ZCLDWAT(KLON,KLEV)
REAL(KIND=JPRB) :: ZDP(KLON,KLEV)  , ZDZ(KLON,KLEV) 

REAL(KIND=JPRB) :: ZBCPHI(KLON,KLEV), ZBCPHO(KLON,KLEV), ZOMPHI(KLON,KLEV) , ZOMPHO(KLON,KLEV)
REAL(KIND=JPRB) :: ZTBCPHI(KLON,KLEV),ZTBCPHO(KLON,KLEV),ZTOMPHI(KLON,KLEV), ZTOMPHO(KLON,KLEV)
REAL(KIND=JPRB) :: ZITBCPHO(KLON,KLEV),ZITOMPHO(KLON,KLEV)
  
REAL(KIND=JPRB) :: ZQSAT(KLON,KLEV), ZRHCL(KLON,KLEV), ZRHO(KLON,KLEV)
REAL(KIND=JPRB) :: ZTAER(KLON,KLEV), ZTAERI(KLON,KLEV)
REAL(KIND=JPRB) :: ZTAERO(KLON,KLEV,NACTAERO), ZTENV(KLON)
REAL(KIND=JPRB) :: ZTYPDDP(KLON)   , ZTYPSDM(KLON)    , ZTYPSCC(KLON)    , ZTYPSCL(KLON)
REAL(KIND=JPRB) :: ZTYPNGT(KLON)   , ZTYPMSS(KLON)    , ZTYPSRC(KLON)    , ZTYPTAU(KLON)

REAL(KIND=JPRB), ALLOCATABLE :: ZAERMSS(:,:,:),ZAERMSST(:,:), ZAERTAUO(:,:) ,&
  & ZAERTAU(:,:,:),ZAERTAUT(:,:,:),ZAERTAUI(:,:), ZAERTAUB(:,:,:),ZAERTAUA(:,:),ZAERTAUF(:,:),&
  & ZAERSCC(:,:)  ,ZAERSCL(:,:) ,ZAERNGT(:,:)

REAL(KIND=JPRB) :: ZCLWAT, ZEPSCOV, ZEPSWAT
LOGICAL :: LLANSTORE

#include "aer_unit_conv.intfb.h"
#include "satur.intfb.h"
#include "aer_cgrowth.intfb.h"
#include "aer_scavin.intfb.h"
#include "aer_scavbc.intfb.h"
#include "aer_negat.intfb.h"
#include "aer_bdgtmss.intfb.h"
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
DO JL=1,NSTPDBG
  IF (KSTEP == KSTPDBG(JL)) THEN
    LLPRINT=.TRUE.
  ENDIF
ENDDO

ZEPSCOV=1.E-03_JPRB
ZEPSWAT=1.E-18_JPRB

ALLOCATE( ZAERMSS(KLON,KLEV,NACTAERO) )
ALLOCATE( ZAERMSST(KLON,NACTAERO) )
ALLOCATE( ZAERTAU(KLON,KLEV,NACTAERO) )
ALLOCATE( ZAERTAUT(KLON,NACTAERO,17)  )
ALLOCATE( ZAERTAUI(KLON,17) )
ALLOCATE( ZAERTAUB(KLON,NACTAERO,17)  )
ALLOCATE( ZAERTAUA(KLON,17) )
ALLOCATE( ZAERTAUF(KLON,17) )
ALLOCATE( ZAERTAUO(KLON,KLEV) )
ALLOCATE( ZAERSCC(KLON,NACTAERO) )
ALLOCATE( ZAERSCL(KLON,NACTAERO) )
ALLOCATE( ZAERNGT(KLON,NACTAERO) )

ZAERMSS(:,:,:) =0._JPRB
ZAERMSST(:,:)  =0._JPRB
ZAERTAU(:,:,:) =0._JPRB
ZAERTAUT(:,:,:)=0.-JPRB
ZAERTAUI(:,:)  =0._JPRB
ZAERSCC(:,:)   =0._JPRB
ZAERSCL(:,:)   =0._JPRB
ZAERNGT(:,:)   =0._JPRB

DO JAER=1,NACTAERO
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZAEROK(JL,JK,JAER)=PCEN(JL,JK,KAERO(JAER))
      ZTAEROK(JL,JK,JAER)=PTENC(JL,JK,KAERO(JAER))
    ENDDO
  ENDDO
ENDDO

IFLAG=2
CALL SATUR (KIDIA , KFDIA , KLON  , KTDIA , KLEV,&
  & PRSF1, PTP    , ZQSAT , IFLAG)  

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZRHO(JL,JK)=PRSF1(JL,JK)/(RD*PTP(JL,JK))
    ZDP(JL,JK)= PRS1(JL,JK) - PRS1(JL,JK-1)
    ZDZ(JL,JK)= ZDP(JL,JK) / (ZRHO(JL,JK)*RG)  
    ZRHCL(JL,JK)=PQP(JL,JK)/ZQSAT(JL,JK)
  ENDDO
ENDDO

CALL AER_UNIT_CONV &
  &( KIDIA , KFDIA , KLON, KLEV, NACTAERO, 0, &
  &  ZRHO  , ZAEROK, &
  &  ZAEROM )

! WRITE(NULERR,FMT='(''aer_phy3 beginning'')')


!*         1.     HYGROSCOPY (APPLIED TO BC AND OM ONLY)
!                 --------------------------------------

IF (LAERHYGRO .AND. NTYPAER(3) /= 0) THEN
!  WRITE(NULERR,FMT='(''aer_phy3 before hygroscopy'')')
  ISOM1=NTYPAER(1)+NTYPAER(2)+1
  ISOM2=ISOM1+1

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
!      ZOMPHI(JL,JK)=ZAEROK(JL,JK,ISOM1)
!      ZOMPHO(JL,JK)=ZAEROK(JL,JK,ISOM2)
      ZOMPHI(JL,JK)=PAEROP(JL,JK,ISOM1)
      ZOMPHO(JL,JK)=PAEROP(JL,JK,ISOM2)
      ZITOMPHO(JL,JK)=ZTAEROK(JL,JK,ISOM2)
    ENDDO
  ENDDO

  CALL AER_CGROWTH ( KIDIA, KFDIA, KLON, KLEV, &
    & ZOMPHI , ZOMPHO , ZITOMPHO, PTSPHY, &
    & ZTOMPHI, ZTOMPHO )

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZTAEROK(JL,JK,ISOM1)=ZTOMPHI(JL,JK)
      ZTAEROK(JL,JK,ISOM2)=ZTOMPHO(JL,JK)
    ENDDO
  ENDDO
ENDIF

IF (LAERHYGRO .AND. NTYPAER(4) /= 0) THEN
  ISBC1=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+1
  ISBC2=ISBC1+1

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
!      ZBCPHI(JL,JK)=ZAEROK(JL,JK,ISBC1)
!      ZBCPHO(JL,JK)=ZAEROK(JL,JK,ISBC2)
      ZBCPHI(JL,JK)=PAEROP(JL,JK,ISBC1)
      ZBCPHO(JL,JK)=PAEROP(JL,JK,ISBC2)
      ZITBCPHO(JL,JK)=ZTAEROK(JL,JK,ISBC2)
    ENDDO
  ENDDO

  CALL AER_CGROWTH ( KIDIA, KFDIA, KLON, KLEV, &
    & ZBCPHI , ZBCPHO , ZITBCPHO, PTSPHY, &
    & ZTBCPHI, ZTBCPHO )

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZTAEROK(JL,JK,ISBC1)=ZTBCPHI(JL,JK)
      ZTAEROK(JL,JK,ISBC2)=ZTBCPHO(JL,JK)
    ENDDO
  ENDDO
!  WRITE(NULERR,FMT='(''aer_phy3 after hygroscopy'')')
ENDIF



!*         1.     SCAVENGING OF PROGNOSTIC AEROSOLS FROM PRECIPITATION
!                 ----------------------------------------------------

! OB: the tendency entering the scavenging routines contain the tendencies 
! from previous processes transformed into kg cm-3 s-1
! Caution: scavenging routines see aerosol concentration in kg cm-3
  
IF (LAERSCAV) THEN
!  ISCAV = NTYPAER(1) + NTYPAER(2)
  ISCAV = NTYPAER(1) + NTYPAER(2) + NTYPAER(3) + NTYPAER(4) + NTYPAER(5) + NTYPAER(6) 
     
  DO JAER=1,ISCAV

!* USING CURRENT LARGE-SCALE PRECIPITATION FLUXES

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZBETAI(JL,JK)=0._JPRB
        ZBETAB(JL,JK)=0._JPRB
        ZAER(JL,JK)=PAEROP(JL,JK,JAER)
        ZTAERI(JL,JK)=PTENC(JL,JK,KAERO(JAER))

!        ZAER(JL,JK)=ZAEROK(JL,JK,JAER)
!        ZTAERI(JL,JK)=ZTAEROK(JL,JK,JAER)
        ZTAER(JL,JK) =0._JPRB

        ZCLWAT = MAX(0._JPRB, PLP(JL,JK)+PIP(JL,JK))
        IF (ZCLWAT > ZEPSWAT .AND. PAP(JL,JK) > ZEPSCOV) THEN
          ZAP(JL,JK)    =PAP(JL,JK)
          ZCLDWAT(JL,JK)=ZCLWAT / PAP(JL,JK)
        ELSE
          ZAP(JL,JK)    =0.0_JPRB
          ZCLDWAT(JL,JK)=0.0_JPRB
        ENDIF
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZTENV(JL)=0._JPRB
    ENDDO

!-- both SCAVIN and SCAVBC are entered with kg kg-1

    CALL AER_SCAVIN &
      &( KIDIA, KFDIA, KLON , KLEV  , JAER  , KSTART, KSTEP  , &
      &  ZDP  , ZDZ  , ZRHO , PFPLSL, PFPLSN, ZAP   , ZCLDWAT, ZAER  , ZTAERI, PTSPHY, &
      &  ZTAER, ZTENV )

!    WRITE(NULERR,FMT='(''aer_phy3 after scavin large-scale'')')

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERI(JL,JK)=ZTAER(JL,JK)
        ZTAER(JL,JK)=0._JPRB
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZAERSCL(JL,JAER)=ZTENV(JL)
    ENDDO

    CALL AER_SCAVBC &
      &( KIDIA , KFDIA  , KLON  , KLEV  , JAER , KSTEP , &
      &  PFPLSL, PFPLSN , ZAER  , ZTAERI, PTSPHY, &
      &  ZTAER )

!    WRITE(NULERR,FMT='(''aer_phy3 after scavbc large-scale'')')

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERO(JL,JK,JAER)=ZTAER(JL,JK)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZAERSCL(JL,JAER)=ZAERSCL(JL,JAER)+ZTENV(JL)
    ENDDO


!* USING CURRENT CONVECTIVE PRECIPITATION FLUXES

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZBETAI(JL,JK)=0._JPRB
        ZBETAB(JL,JK)=0._JPRB
        ZTAERI(JL,JK)=ZTAERO(JL,JK,JAER)
        ZTAER(JL,JK) =0._JPRB

        ZCLWAT = MAX(0._JPRB, PLU(JL,JK))
        IF (ZCLWAT > ZEPSWAT) THEN
          ZAP(JL,JK)    =0.05_JPRB
          ZCLDWAT(JL,JK)=ZCLWAT
        ELSE
          ZAP(JL,JK)    =0.0_JPRB
          ZCLDWAT(JL,JK)=0.0_JPRB
        ENDIF
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZTENV(JL)=0._JPRB
    ENDDO

    CALL AER_SCAVIN &
      &( KIDIA, KFDIA, KLON , KLEV  , JAER  , KSTART, KSTEP  , &
      &  ZDP  , ZDZ  , ZRHO , PFPLCL, PFPLCN, ZAP   , ZCLDWAT, ZAER  , ZTAERI, PTSPHY, &
      &  ZTAER, ZTENV )

!    WRITE(NULERR,FMT='(''aer_phy3 after scavin convective'')')

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERI(JL,JK)=ZTAER(JL,JK)
        ZTAER(JL,JK)=0._JPRB
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZAERSCC(JL,JAER)=ZTENV(JL)
    ENDDO

    CALL AER_SCAVBC &
      &( KIDIA , KFDIA  , KLON  , KLEV  , JAER , KSTEP , &
      &  PFPLCL, PFPLCN , ZAER  , ZTAERI, PTSPHY, &
      &  ZTAER )

!    WRITE(NULERR,FMT='(''aer_phy3 after scavbc convective'')')

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        ZTAERO(JL,JK,JAER)=ZTAER(JL,JK)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      ZAERSCC(JL,JAER)=ZAERSCC(JL,JAER)+ZTENV(JL)
    ENDDO

  ENDDO

! Caution: tendencies are put from kg cm-3 s-1 back to kg kg-1 s-1

!    CALL AER_UNIT_CONV &
!      &( KIDIA , KFDIA , KLON, KLEV, NACTAERO, 1, &
!      &  ZRHO  , ZAEROT, &
!      &  ZTAERO )

  PTENC(KIDIA:KFDIA,1:KLEV,KAERO(1):KAERO(ISCAV)) = ZTAERO(KIDIA:KFDIA,1:KLEV,1:ISCAV)

  IF (LLPRINT .AND. (PCFLX(KIDIA,KAERO(1)) /= 0._JPRB .OR. PCFLX(KIDIA,KAERO(4)) /= 0._JPRB)) THEN
    DO JK=45,KLEV
      WRITE(UNIT=NULOUT,FMT='(1x,''CP6Scav'',3I3,(12E12.5))') KSTEP,JK,KIDIA,&
        & (PCEN(KIDIA,JK,KAERO(JAER)),PTENC(KIDIA,JK,KAERO(JAER)),JAER=1,ISCAV)
    ENDDO
  ENDIF
          
ENDIF

!*         7.2    ELIMINATION OF NEGATIVE PROGNOSTIC AEROSOL CONCENTRATIONS
!                 ---------------------------------------------------------

IF (LAERNGAT) THEN
  DO JAER=1,NACTAERO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZAER(JL,JK)  =PAEROP(JL,JK,JAER)
          ZTAERI(JL,JK)=PTENC(JL,JK,KAERO(JAER))
        ENDDO
      ENDDO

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

!  WRITE(NULERR,FMT='(''aer_phy3 after aer_negat'')')

ENDIF



!*         2.      VERTICALLY INTEGRATED MASS AND TOTAL OPTICAL DEPTH
!                  -------------------------------------------------- 

ITWAVL(:)=0

IF (LAERCLIMG .OR. LAERCLIMZ) THEN
! BEN
  IWHAT=2
  INWAVL=1
  ITWAVL(1)=8
ELSEIF (LEPAERO) THEN
  IWHAT=0
!  INWAVL=7
!  ITWAVL(1)=8
!  ITWAVL(2)=5
!  ITWAVL(3)=10
!  ITWAVL(4)=13
!  ITWAVL(5)=14
!  ITWAVL(6)=15
!  ITWAVL(7)=16

  INWAVL = 17
  ITWAVL( 1)= 8
  ITWAVL( 2)= 1
  ITWAVL( 3)= 2
  ITWAVL( 4)= 3
  ITWAVL( 5)= 4
  ITWAVL( 6)= 5
  ITWAVL( 7)= 6
  ITWAVL( 8)= 7
  ITWAVL( 9)= 9
  ITWAVL(10)=10
  ITWAVL(11)=11
  ITWAVL(12)=12
  ITWAVL(13)=13
  ITWAVL(14)=14
  ITWAVL(15)=15
  ITWAVL(16)=16
  ITWAVL(17)=17

ENDIF

!-- Caution: if LEPAERO=.T., PAEROP is in kg kg-1 and  ZCAERO is in kg cm-3 
! optical thicknesses can be computed over the 17 following wavelengths:
 
!-- version 17 channels
! (340)(380)400 440 469 500 532 550 645 670 800 858 865(1020)1240 1640 2130 
!                   ---         ---     ---         ---      ---- ---- ---- MODIS
!  ---  ---     xxx     ---             xxx         xxx xxxx                AERONET

CALL AER_BDGTMSS &
  & ( KIDIA, KFDIA , KLON  , KLEV, NACTAERO, IWHAT, INWAVL, ITWAVL, KSTART, KSTEP, &
  &   PRS1 , PAEROP, PCAERO, PDZ , ZRHCL, &
  &   ZAERMSS, ZAERMSST, ZAERTAU , ZAERTAUT, ZAERTAUI, ZAERTAUB, ZAERTAUA, ZAERTAUF, ZAERTAUO &
  & )

! WRITE(NULERR,FMT='(''aer_phy3 after aer_bdgtmss'')')

!*         3.      STORE VARIOUS AEROSOL DIAGNOSTICS AND SURFACE FIELDS
!                  ---------------------------------------------------- 


IEX3D = NXT3DAER+1
DO JL=KIDIA,KFDIA
  PEXTRA(JL,1,IEX3D)=PEXTRA(JL,1,IEX3D) + ZAERTAUI(JL,1) * TSTEP
ENDDO

! WRITE(NULERR,FMT='(''aer_phy3 after filling PEXTRA(1)=TauTot(0.55um)'')')


PTAUAER(:,:,:)=0._JPRB

INBSS=NTYPAER(1)
INBDU=NTYPAER(1)+NTYPAER(2)
INBOM=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)
INBBC=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)
INBSU=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)
INBST=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(7)

IF (NTYPAER(1) /= 0) THEN
  DO IAER=1,INBSS 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PTAUAER(JL,JK,1)=PTAUAER(JL,JK,1)+ZAERTAU(JL,JK,IAER)
      ENDDO
    ENDDO
  ENDDO
ENDIF
IF (NTYPAER(2) /= 0) THEN
  DO IAER=INBSS+1,INBDU 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PTAUAER(JL,JK,2)=PTAUAER(JL,JK,2)+ZAERTAU(JL,JK,IAER)
      ENDDO
    ENDDO
  ENDDO
ENDIF
IF (NTYPAER(3) /= 0) THEN
  DO IAER=INBDU+1,INBOM 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PTAUAER(JL,JK,3)=PTAUAER(JL,JK,3)+ZAERTAU(JL,JK,IAER)
      ENDDO
    ENDDO
  ENDDO
ENDIF
IF (NTYPAER(4) /= 0) THEN
  DO IAER=INBOM+1,INBBC 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PTAUAER(JL,JK,4)=PTAUAER(JL,JK,4)+ZAERTAU(JL,JK,IAER)
      ENDDO
    ENDDO
  ENDDO
ENDIF
IF (NTYPAER(5) /= 0) THEN
  DO IAER=INBBC+1,INBSU 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PTAUAER(JL,JK,5)=PTAUAER(JL,JK,5)+ZAERTAU(JL,JK,IAER)
      ENDDO
    ENDDO
  ENDDO
ENDIF
IF (NTYPAER(7) /= 0) THEN
  DO IAER=INBSU+1,INBST 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PTAUAER(JL,JK,6)=PTAUAER(JL,JK,6)+ZAERTAU(JL,JK,IAER)
      ENDDO
    ENDDO
  ENDDO
ENDIF

ISHIFT1 = 1

LLANSTORE=  .TRUE.
IF (LLANSTORE) THEN
!-- new storage of various aerosol sources, fluxes and optical thickness
! -- watch out: if SS3+DU3+2OM+2BC+1SU = 11 aerosols * 8 diagnostics = 88 quantities
!    will work only for 91-level model

IF (KLEV == 91) THEN

  DO JAER=1,NACTAERO
    IEXTR2 = ISHIFT1 + (JAER-1)*8
    DO JL=KIDIA,KFDIA
!-- store source flux
      PEXTRA(JL,IEXTR2+1,IEX3D) = PEXTRA(JL,IEXTR2+1,IEX3D) + PAERSRC(JL,JAER) * TSTEP 
!-- store dry deposition flux
      PEXTRA(JL,IEXTR2+2,IEX3D) = PEXTRA(JL,IEXTR2+2,IEX3D) + PAERDDP(JL,JAER) * TSTEP        
!-- store sedimentation flux
      PEXTRA(JL,IEXTR2+3,IEX3D) = PEXTRA(JL,IEXTR2+3,IEX3D) + PAERSDM(JL,JAER) * TSTEP        
!-- store wet deposition flux (in-cloud+ below cloud) for large-scale precipitation
      PEXTRA(JL,IEXTR2+4,IEX3D) = PEXTRA(JL,IEXTR2+4,IEX3D) + ZAERSCL(JL,JAER) * TSTEP        
!-- store wet deposition flux (in-cloud+ below cloud) for convective precipitation
      PEXTRA(JL,IEXTR2+5,IEX3D) = PEXTRA(JL,IEXTR2+5,IEX3D) + ZAERSCC(JL,JAER) * TSTEP        
!-- store vertically integrated negative correction 
      PEXTRA(JL,IEXTR2+6,IEX3D) = PEXTRA(JL,IEXTR2+6,IEX3D) + ZAERNGT(JL,JAER) * TSTEP        
!-- store vertically integrated optical thickness at 550 nm per bin
      PEXTRA(JL,IEXTR2+7,IEX3D) = PEXTRA(JL,IEXTR2+7,IEX3D) + ZAERTAUT(JL,JAER,1) * TSTEP   
!-- store vertically integrated mass 
      PEXTRA(JL,IEXTR2+8,IEX3D) = PEXTRA(JL,IEXTR2+8,IEX3D) + ZAERMSST(JL,JAER) * TSTEP
    ENDDO
  ENDDO

ELSE

! if 60-level model, use the old system

!-- if NACTAERO <= 3 store separately sources and contributions to sinks as 2-D extra fields

  IF (NACTAERO <= 3) THEN

!-- store source flux
    DO JAER=1,NACTAERO
      IEXTR2=ISHIFT1+(JAER-1)*8
      DO JL=KIDIA,KFDIA
!-- store source flux
        PEXTRA(JL,IEXTR2+1,IEX3D)=PEXTRA(JL,IEXTR2+1,IEX3D) + PAERSRC(JL,JAER) * TSTEP
!-- store dry deposition flux
        PEXTRA(JL,IEXTR2+2,IEX3D)=PEXTRA(JL,IEXTR2+2,IEX3D) + PAERDDP(JL,JAER) * TSTEP        
!-- store sedimentation flux
        PEXTRA(JL,IEXTR2+3,IEX3D)=PEXTRA(JL,IEXTR2+3,IEX3D) + PAERSDM(JL,JAER) * TSTEP        
!-- store wet deposition flux (in-cloud+ below cloud) for large-scale precipitation
        PEXTRA(JL,IEXTR2+4,IEX3D)=PEXTRA(JL,IEXTR2+4,IEX3D) + ZAERSCL(JL,JAER) * TSTEP        
!-- store wet deposition flux (in-cloud+ below cloud) for convective precipitation
        PEXTRA(JL,IEXTR2+5,IEX3D)=PEXTRA(JL,IEXTR2+5,IEX3D) + ZAERSCC(JL,JAER) * TSTEP        
!-- store vertically integrated negative correction 
        PEXTRA(JL,IEXTR2+6,IEX3D)=PEXTRA(JL,IEXTR2+6,IEX3D) + ZAERNGT(JL,JAER) * TSTEP        
!-- store vertically optical thickness per bin
        PEXTRA(JL,IEXTR2+7,IEX3D)=PEXTRA(JL,IEXTR2+7,IEX3D) + ZAERTAUT(JL,JAER,1) * TSTEP   
!-- store vertically integrated mass 
        PEXTRA(JL,IEXTR2+8,IEX3D)=PEXTRA(JL,IEXTR2+8,IEX3D) + ZAERMSST(JL,JAER) * TSTEP
      ENDDO
    ENDDO

!-- store optical thickness for individual aerosol type (summing the optical 
!       thickness from individual bins) 
!   store between 1+8*NACTAERO+1 and 1+8*NACTAERO+nTYP  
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
            ZTYPTAU(JL)=ZTYPTAU(JL)+ZAERTAUT(JL,JAER,1)
          ENDDO
        ENDDO
        IEXTR2=ISHIFT1 + 8*NACTAERO + ICAER
        DO JL=KIDIA,KFDIA
          PEXTRA(JL,IEXTR2,IEX3D)=PEXTRA(JL,IEXTR2,IEX3D)+ZTYPTAU(JL) * TSTEP      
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
!       correction to negative concentration
!       optical thickness
!       vertically integrated mass
 
!   store between 1+1 and 1+(8*NTYPAER(active))  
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
          ZTYPNGT(JL)=0._JPRB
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
            ZTYPNGT(JL)=ZTYPNGT(JL)+ZAERNGT(JL,JAER)
            ZTYPTAU(JL)=ZTYPTAU(JL)+ZAERTAUT(JL,JAER,1)
            ZTYPMSS(JL)=ZTYPMSS(JL)+ZAERMSST(JL,JAER)
          ENDDO
        ENDDO

        IF ( NTAER <= 3 ) THEN  
!        WRITE(NULERR,FMT='(''aer_phy3 for NTAER < 3'')')
  
!-- store 8 terms: works only if at most 2 aerosol types whatever the number of bins (store 16+1 fields)
!-- store the 8 terms: the total for individual aerosol type, but summed over NTYPAER bins, of: 
!       source flux
!       dry deposition flux
!       sedimentation flux
!       wet deposition flux (in-cloud+ below cloud) for large-scale precipitation
!       wet deposition flux (in-cloud+ below cloud) for convective precipitation
!       optical thickness
!       vertically integrated mass
 
          IEXTR2=ISHIFT1 + (ICAER-1)*8
          DO JL=KIDIA,KFDIA
            PEXTRA(JL,IEXTR2+1,IEX3D)=PEXTRA(JL,IEXTR2+1,IEX3D)+ZTYPSRC(JL) * TSTEP
            PEXTRA(JL,IEXTR2+2,IEX3D)=PEXTRA(JL,IEXTR2+2,IEX3D)+ZTYPDDP(JL) * TSTEP      
            PEXTRA(JL,IEXTR2+3,IEX3D)=PEXTRA(JL,IEXTR2+3,IEX3D)+ZTYPSDM(JL) * TSTEP
            PEXTRA(JL,IEXTR2+4,IEX3D)=PEXTRA(JL,IEXTR2+4,IEX3D)+ZTYPSCL(JL) * TSTEP
            PEXTRA(JL,IEXTR2+5,IEX3D)=PEXTRA(JL,IEXTR2+5,IEX3D)+ZTYPSCC(JL) * TSTEP
            PEXTRA(JL,IEXTR2+6,IEX3D)=PEXTRA(JL,IEXTR2+6,IEX3D)+ZTYPNGT(JL) * TSTEP
            PEXTRA(JL,IEXTR2+7,IEX3D)=PEXTRA(JL,IEXTR2+7,IEX3D)+ZTYPTAU(JL) * TSTEP
            PEXTRA(JL,IEXTR2+8,IEX3D)=PEXTRA(JL,IEXTR2+8,IEX3D)+ZTYPMSS(JL) * TSTEP
          ENDDO

        ELSEIF ( NTAER <= 8 ) THEN
!-- store 4 terms: works for up to 4 aerosol types whatever the number of bins
! source, [dry dep+sedim + scav large-scale + scav convect+negat.correction], opt thickness, total mass
!        WRITE(NULERR,FMT='(''aer_phy3 for NTAER < 8'')')
          IEXTR2=ISHIFT1 + (ICAER-1)*4
          DO JL=KIDIA,KFDIA
            PEXTRA(JL,IEXTR2+1,IEX3D)=PEXTRA(JL,IEXTR2+1,IEX3D)+ZTYPSRC(JL) * TSTEP
            PEXTRA(JL,IEXTR2+2,IEX3D)=PEXTRA(JL,IEXTR2+2,IEX3D)+ &
              & ( ZTYPDDP(JL) + ZTYPSDM(JL) + ZTYPSCL(JL) + ZTYPSCC(JL) + ZTYPNGT(JL) ) * TSTEP
            PEXTRA(JL,IEXTR2+3,IEX3D)=PEXTRA(JL,IEXTR2+3,IEX3D)+ZTYPTAU(JL) * TSTEP
            PEXTRA(JL,IEXTR2+4,IEX3D)=PEXTRA(JL,IEXTR2+4,IEX3D)+ZTYPMSS(JL) * TSTEP
          ENDDO
        ENDIF

      ENDIF
    ENDDO
  ENDIF

ENDIF


!-- store total and absorption optical thicknesses over 17 shortwave channels in another 3D-extra field

ISHIFT1 = 0
IEX3D = NXT3DAER+2

DO JL=KIDIA,KFDIA
  DO JWAVL=1,INWAVL    
    PEXTRA(JL,ISHIFT1+JWAVL         ,IEX3D)=PEXTRA(JL,ISHIFT1+JWAVL           ,IEX3D) + ZAERTAUI(JL,JWAVL) * TSTEP
    PEXTRA(JL,ISHIFT1+JWAVL  +INWAVL,IEX3D)=PEXTRA(JL,ISHIFT1+JWAVL  +INWAVL+1,IEX3D) + ZAERTAUA(JL,JWAVL) * TSTEP
    PEXTRA(JL,ISHIFT1+JWAVL+2*INWAVL,IEX3D)=PEXTRA(JL,ISHIFT1+JWAVL+2*INWAVL+1,IEX3D) + ZAERTAUF(JL,JWAVL) * TSTEP
  ENDDO
ENDDO

IEX3D = NXT3DAER+3
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PEXTRA(JL,JK,IEX3D)=PEXTRA(JL,JK,IEX3D) + ZAERTAUO(JL,JK) * TSTEP
  ENDDO
ENDDO

ENDIF

! WRITE(NULERR,FMT='(''aer_phy3 after filling PEXTRA(1, 2, and 3) '')')
!*         5.       STORE ALL AEROSOL VERTICALLY INTEGRATED FLUXES
!                   ----------------------------------------------

DO JAER=1,NACTAERO
  DO JL=KIDIA,KFDIA
    PAERODDF(JL,JAER,1)=PAERSRC(JL,JAER)
    PAERODDF(JL,JAER,2)=PAERDDP(JL,JAER)
    PAERODDF(JL,JAER,3)=PAERSDM(JL,JAER)
    PAERODDF(JL,JAER,4)=ZAERSCL(JL,JAER)
    PAERODDF(JL,JAER,5)=ZAERSCC(JL,JAER)
    PAERODDF(JL,JAER,6)=ZAERNGT(JL,JAER)
    PAERODDF(JL,JAER,7)=ZAERTAUT(JL,JAER,1)
  ENDDO
ENDDO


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
DEALLOCATE( ZAERTAUB )
DEALLOCATE( ZAERTAUA ) 
DEALLOCATE( ZAERTAUF ) 
DEALLOCATE( ZAERTAUO ) 
DEALLOCATE( ZAERSCC )
DEALLOCATE( ZAERSCL )
DEALLOCATE( ZAERNGT )

! WRITE(NULERR,FMT='(''aer_phy3 about to come out'')')


!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_PHY3',1,ZHOOK_HANDLE)
END SUBROUTINE AER_PHY3

