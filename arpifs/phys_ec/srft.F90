SUBROUTINE SRFT(&
  &KIDIA  , KFDIA  , KLON   , KLEVS , KTILES,&
  &KDHVTTS,KDHFTTS , &
  &PTMST  ,&
  &PTSAM1M, PWSAM1M,&
  &PFRTI  , PAHFSTI, PEVAPTI,&
  &PSLRFL ,PSSRFLTI, PGSN   ,&
  &PCTSA  , PTSA   , PTSDFL , LDLAND,&
  &PDHTTS)

!**** *SRFT* - Computes temperature changes in soil.

!     P.VITERBO      E.C.M.W.F.     16/03/93
!     A.Beljaars     E.C.M.W.F.     12/03/1999
!                    (implicit solution of diffusion equation)
!     P.VITERBO      E.C.M.W.F.     17/05/2000
!                    (Surface DDH for TILES)

!     PURPOSE.
!     --------

!**   Computes temperature changes in soil due to 
!**   surface heat flux and diffusion.  

!**   INTERFACE.
!     ----------

!          *SRFT* IS CALLED FROM *SURF*.


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SOIL LAYERS
!    *KTILES*     NUMBER OF SURFACE TILES
!    *KDHVTTS*    Number of variables for soil energy budget
!    *KDHFTTS*    Number of fluxes for soil energy budget

!     INPUT PARAMETERS (REAL):

!    *PTMST*      TIME STEP                                      S

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PTSAM1M*    SOIL TEMPERATURE                               K
!    *PWSAM1M*    SOIL MOISTURE                               SCALED M
!    *PSLRFL*     NET LONGWAVE  RADIATION AT THE SURFACE        W/M**2
!    *PGSN*       GROUND HEAT FLUX FROM SNOW DECK TO SOIL       W/M2
!    *PCTSA*      VOLUMETRIC HEAT CAPACITY                      J/K/M**3
!    *PFRTI*      TILE FRACTIONS                              (0-1)
!            1 : WATER                  5 : SNOW ON LOW-VEG+BARE-SOIL
!            2 : ICE                    6 : DRY SNOW-FREE HIGH-VEG
!            3 : WET SKIN               7 : SNOW UNDER HIGH-VEG
!            4 : DRY SNOW-FREE LOW-VEG  8 : BARE SOIL
!    *PAHFSTI*    TILE SURFACE SENSIBLE HEAT FLUX                 W/M2
!    *PEVAPTI*    TILE SURFACE MOISTURE FLUX                     KG/M2/S
!    *PSSRFLTI*   TILE NET SHORTWAVE RADIATION FLUX AT SURFACE    W/M2


!     UPDATED PARAMETERS AT T+1 (UNFILTERED,REAL):

!    *PTSA*       SOIL TEMPERATURE                               K
!    *PTSDFL*     UPWARD FLUX BETWEEN SURFACE AND DEEP LAYER     W/M**2
!    *PDHTTS*     Diagnostic array for soil T (see module yomcdh)

!     METHOD.
!     -------

!          Parameters are set and the tridiagonal solver is called.

!     EXTERNALS.
!     ----------

!     *SRFWDIF*

!     REFERENCE.
!     ----------

!          See documentation.

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RLVTT
USE YOESOIL  , ONLY : RLAMBDADRY,RLAMSAT1 ,RLAMBDAICE,&
            &RLAMBDAWAT,RKERST1  ,RKERST2  ,RKERST3,&
            &RTF1      ,RTF2     ,RTF3     ,RTF4   ,&
            &RWSAT     ,RDAT     ,RSIMP    ,RRCSOIL

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEVS
INTEGER_M :: KLON
INTEGER_M :: KTILES
INTEGER_M :: KDHVTTS,KDHFTTS

!     DUMMY REAL SCALARS
REAL_B :: PTMST




!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


LOGICAL LDLAND(KLON)
REAL_B :: PTSAM1M(KLON,KLEVS)
REAL_B :: PWSAM1M(KLON,KLEVS)
REAL_B :: PSLRFL(KLON)    ,PGSN(KLON)
REAL_B :: PTSA(KLON,KLEVS),PCTSA(KLON,KLEVS)
REAL_B :: PTSDFL(KLON)
REAL_B :: PFRTI(KLON,KTILES),PSSRFLTI(KLON,KTILES),&
     &PAHFSTI(KLON,KTILES),PEVAPTI(KLON,KTILES)
REAL_B :: PDHTTS(KLON,KLEVS,KDHVTTS+KDHFTTS)

!      LOCAL VARIABLES

REAL_B :: ZSURFL(KLON)
REAL_B :: ZRHS(KLON,KLEVS), ZCDZ(KLON,KLEVS),&
     &ZLST(KLON,KLEVS), ZDIF(KLON,KLEVS),&
     &ZTSA(KLON,KLEVS)
LOGICAL LLDOSOIL(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZCONS1, ZCONS2, ZSLRFL, ZSSRFL, ZTHFL, ZTMST,&
      &ZFF, ZWU, ZLSM, ZLIC, ZLWT, ZLAMBDASAT, ZKERSTEN


!*         1. SET UP SOME CONSTANTS.
!             --- -- ---- ----------

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

ZTMST=PTMST
ZCONS1=ZTMST*RSIMP
ZCONS2=_ONE_-_ONE_/RSIMP


!*         2. Compute net heat flux at the surface.
!             -------------------------------------

DO JL=KIDIA,KFDIA
  LLDOSOIL(JL)=LDLAND(JL)
  IF (LLDOSOIL(JL)) THEN

!         In principle this should be fractional averaging,  
!         but since the land sea mask is used fractions 3,4,5,6
!         7 and 8 add up to 1 for land. PGSN(JL) is already 
!         smeared out over the entire grid square. In future 
!         (when fractional land is used), ZSSRFL+ZSLRFL+ZTHFL 
!         should be divided by the sum of fractions 3,4,6 and 8. 

    ZSSRFL=PFRTI(JL,3)*PSSRFLTI(JL,3)&
     &+PFRTI(JL,4)*PSSRFLTI(JL,4)&
     &+PFRTI(JL,6)*PSSRFLTI(JL,6)&
     &+PFRTI(JL,8)*PSSRFLTI(JL,8)
    ZSLRFL=(PFRTI(JL,3)+PFRTI(JL,4)+PFRTI(JL,6)+PFRTI(JL,8))*PSLRFL(JL)
    ZTHFL=PFRTI(JL,3)*(PAHFSTI(JL,3)+RLVTT*PEVAPTI(JL,3))&
     &+PFRTI(JL,4)*(PAHFSTI(JL,4)+RLVTT*PEVAPTI(JL,4))&
     &+PFRTI(JL,6)*(PAHFSTI(JL,6)+RLVTT*PEVAPTI(JL,6))&
     &+PFRTI(JL,8)*(PAHFSTI(JL,8)+RLVTT*PEVAPTI(JL,8))
    ZSURFL(JL)=ZSSRFL+ZSLRFL+ZTHFL+PGSN(JL)
  ELSE
    ZSURFL(JL)=_ZERO_
  ENDIF
ENDDO


!*         3. Compute exchange coeff. layer by layer
!             --------------------------------------

DO JK=1,KLEVS
  DO JL=KIDIA,KFDIA
    IF (LLDOSOIL(JL)) THEN
!      IF(PTSAM1M(JL,JK) < RTF1.AND.PTSAM1M(JL,JK) > RTF2) THEN
!        ZFF=_HALF_*(_ONE_-SIN(RTF4*(PTSAM1M(JL,JK)-RTF3)))
!      ELSEIF (PTSAM1M(JL,JK) <= RTF2) THEN
!        ZFF=_ONE_
!      ELSE
!        ZFF=_ZERO_
!      ENDIF
      ZFF=_ZERO_
      ZWU=PWSAM1M(JL,JK)*(_ONE_-ZFF)
      ZLSM=RLAMSAT1
      ZLIC=RLAMBDAICE**((RWSAT-ZWU)/RDAT(1))
      ZLWT=RLAMBDAWAT**(ZWU/RDAT(1))
      ZLAMBDASAT=ZLSM*ZLIC*ZLWT
      ZKERSTEN=RKERST2*LOG10(MAX(RKERST1,PWSAM1M(JL,JK)/RWSAT))+RKERST3
      ZDIF(JL,JK)=RLAMBDADRY+ZKERSTEN*(ZLAMBDASAT-RLAMBDADRY)
    ELSE
      ZDIF(JL,JK)=_ZERO_
    ENDIF
  ENDDO
ENDDO


!*         4. Set arrays
!             ----------

!     Layer 1

JK=1
DO JL=KIDIA,KFDIA
  IF (LLDOSOIL(JL)) THEN
    ZLST(JL,JK)=ZCONS1*(ZDIF(JL,JK)+ZDIF(JL,JK+1))/(RDAT(JK)+RDAT(JK+1))
    ZCDZ(JL,JK)=PCTSA(JL,JK)*RDAT(JK)
    ZRHS(JL,JK)=ZTMST*ZSURFL(JL)/ZCDZ(JL,JK)
  ENDIF
ENDDO

!     Layers 2 to KLEVS-1

DO JK=2,KLEVS-1
  DO JL=KIDIA,KFDIA
    IF (LLDOSOIL(JL)) THEN
      ZLST(JL,JK)=ZCONS1*(ZDIF(JL,JK)+ZDIF(JL,JK+1))/(RDAT(JK)+RDAT(JK+1))
      ZCDZ(JL,JK)=PCTSA(JL,JK)*RDAT(JK)
      ZRHS(JL,JK)=_ZERO_
    ENDIF
  ENDDO
ENDDO

!     Layers KLEVS

JK=KLEVS
DO JL=KIDIA,KFDIA
  IF (LLDOSOIL(JL)) THEN
    ZLST(JL,JK)=_ZERO_
    ZCDZ(JL,JK)=PCTSA(JL,JK)*RDAT(JK)
    ZRHS(JL,JK)=_ZERO_
  ENDIF
ENDDO


!*         5. Call tridiagonal solver
!             -----------------------

CALL SRFWDIF(KIDIA,KFDIA,KLON,KLEVS,PTSAM1M,ZLST,ZRHS,ZCDZ,ZTSA,LLDOSOIL)

!*         6. Flux between layer 1 and 2
!             --------------------------

DO JL=KIDIA,KFDIA
  IF (LLDOSOIL(JL)) THEN
    PTSDFL(JL)=(ZTSA(JL,2)-ZTSA(JL,1))*ZLST(JL,1)/PTMST
  ELSE
    PTSDFL(JL)=_ZERO_
  ENDIF
ENDDO


!*         7. New temperatures
!             ----------------

DO JK=1,KLEVS
  DO JL=KIDIA,KFDIA
    IF (LLDOSOIL(JL)) THEN
      PTSA(JL,JK)=PTSAM1M(JL,JK)*ZCONS2+ZTSA(JL,JK)
    ELSE
      PTSA(JL,JK)=PTSAM1M(JL,JK)
    ENDIF
  ENDDO
ENDDO


!*         7a. DDH diagnostics
!              ---------------

DO JL=KIDIA,KFDIA
  IF (LLDOSOIL(JL)) THEN
! Sensible heat flux
    PDHTTS(JL,1,9)=PFRTI(JL,3)*PAHFSTI(JL,3)+&
     &             PFRTI(JL,4)*PAHFSTI(JL,4)+&
     &             PFRTI(JL,6)*PAHFSTI(JL,6)+&
     &             PFRTI(JL,8)*PAHFSTI(JL,8)
! Latent heat flux
    PDHTTS(JL,1,10)=RLVTT*(PFRTI(JL,3)*PEVAPTI(JL,3)+&
     &                     PFRTI(JL,4)*PEVAPTI(JL,4)+&
     &                     PFRTI(JL,6)*PEVAPTI(JL,6)+&
     &                     PFRTI(JL,8)*PEVAPTI(JL,8))
! Flux snow-soil
    PDHTTS(JL,1,13)=PGSN(JL)
  ELSE
    PDHTTS(JL,1,9:10)=_ZERO_
    PDHTTS(JL,1,13)=_ZERO_
  ENDIF
ENDDO
PDHTTS(KIDIA:KFDIA,2:KLEVS,9:10)=_ZERO_
PDHTTS(KIDIA:KFDIA,2:KLEVS,13)=_ZERO_

DO JK=1,KLEVS
  DO JL=KIDIA,KFDIA
    IF (LLDOSOIL(JL)) THEN
! Heat capacity per unit surface
      PDHTTS(JL,JK,1)=RRCSOIL*RDAT(JK)
! Soil temperature
      PDHTTS(JL,JK,2)=PTSAM1M(JL,JK)
! Layer energy per unit surface
      PDHTTS(JL,JK,3)=RRCSOIL*RDAT(JK)*PTSAM1M(JL,JK)
! Layer depth
      PDHTTS(JL,JK,4)=RDAT(JK)
! Soil water phase changes
      PDHTTS(JL,JK,12)= -(PCTSA(JL,JK)-RRCSOIL)* &
       & RDAT(JK)*(PTSA(JL,JK)-PTSAM1M(JL,JK))/PTMST
    ELSE
      PDHTTS(JL,JK,1:4)=_ZERO_
      PDHTTS(JL,JK,12)=_ZERO_
    ENDIF
  ENDDO
ENDDO

DO JK=1,KLEVS-1
  DO JL=KIDIA,KFDIA
    IF (LLDOSOIL(JL)) THEN
! Ground heat flux
      PDHTTS(JL,JK,11)=RSIMP*(ZTSA(JL,JK)-ZTSA(JL,JK+1))*ZLST(JL,JK)/&
       &PTMST
    ELSE
      PDHTTS(JL,JK,11)=_ZERO_
    ENDIF
  ENDDO
ENDDO
PDHTTS(KIDIA:KFDIA,KLEVS,11)=_ZERO_

RETURN
END SUBROUTINE SRFT
