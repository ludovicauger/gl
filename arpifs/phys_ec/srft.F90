SUBROUTINE SRFT(&
 & KIDIA  , KFDIA  , KLON   , KLEVS , KTILES,&
 & KDHVTTS,KDHFTTS , &
 & PTMST  ,&
 & PTSAM1M, PWSAM1M,&
 & PFRTI  , PAHFSTI, PEVAPTI,&
 & PSLRFL ,PSSRFLTI, PGSN   ,&
 & PCTSA  , PTSA   , PTSDFL , LDLAND,&
 & PDHTTS)  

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RLVTT
USE YOESOIL  , ONLY : RLAMBDADRY,RLAMSAT1 ,RLAMBDAICE,&
 & RLAMBDAWAT,RKERST1  ,RKERST2  ,RKERST3,&
 & RWSAT     ,RDAT     ,RSIMP    ,RRCSOIL  

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDHVTTS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDHFTTS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTMST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSAM1M(KLON,KLEVS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWSAM1M(KLON,KLEVS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAHFSTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVAPTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLRFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSSRFLTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSN(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCTSA(KLON,KLEVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSA(KLON,KLEVS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSDFL(KLON) 
LOGICAL           ,INTENT(IN)    :: LDLAND(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDHTTS(KLON,KLEVS,KDHVTTS+KDHFTTS) 
!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------

!      LOCAL VARIABLES

REAL(KIND=JPRB) :: ZSURFL(KLON)
REAL(KIND=JPRB) :: ZRHS(KLON,KLEVS), ZCDZ(KLON,KLEVS),&
 & ZLST(KLON,KLEVS), ZDIF(KLON,KLEVS),&
 & ZTSA(KLON,KLEVS)  
LOGICAL :: LLDOSOIL(KLON)

INTEGER(KIND=JPIM) :: JK, JL

REAL(KIND=JPRB) :: ZCONS1, ZCONS2, ZSLRFL, ZSSRFL, ZTHFL, ZTMST,&
 & ZFF, ZWU, ZLSM, ZLIC, ZLWT, ZLAMBDASAT, ZKERSTEN  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "srfwdif.intfb.h"

!*         1. SET UP SOME CONSTANTS.
!             --- -- ---- ----------

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

IF (LHOOK) CALL DR_HOOK('SRFT',0,ZHOOK_HANDLE)
ZTMST=PTMST
ZCONS1=ZTMST*RSIMP
ZCONS2=1.0_JPRB-1.0_JPRB/RSIMP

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
     & +PFRTI(JL,4)*PSSRFLTI(JL,4)&
     & +PFRTI(JL,6)*PSSRFLTI(JL,6)&
     & +PFRTI(JL,8)*PSSRFLTI(JL,8)  
    ZSLRFL=(PFRTI(JL,3)+PFRTI(JL,4)+PFRTI(JL,6)+PFRTI(JL,8))*PSLRFL(JL)
    ZTHFL=PFRTI(JL,3)*(PAHFSTI(JL,3)+RLVTT*PEVAPTI(JL,3))&
     & +PFRTI(JL,4)*(PAHFSTI(JL,4)+RLVTT*PEVAPTI(JL,4))&
     & +PFRTI(JL,6)*(PAHFSTI(JL,6)+RLVTT*PEVAPTI(JL,6))&
     & +PFRTI(JL,8)*(PAHFSTI(JL,8)+RLVTT*PEVAPTI(JL,8))  
    ZSURFL(JL)=ZSSRFL+ZSLRFL+ZTHFL+PGSN(JL)
  ELSE
    ZSURFL(JL)=0.0_JPRB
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
      ZFF=0.0_JPRB
      ZWU=PWSAM1M(JL,JK)*(1.0_JPRB-ZFF)
      ZLSM=RLAMSAT1
      ZLIC=RLAMBDAICE**((RWSAT-ZWU)/RDAT(1))
      ZLWT=RLAMBDAWAT**(ZWU/RDAT(1))
      ZLAMBDASAT=ZLSM*ZLIC*ZLWT
      ZKERSTEN=RKERST2*LOG10(MAX(RKERST1,PWSAM1M(JL,JK)/RWSAT))+RKERST3
      ZDIF(JL,JK)=RLAMBDADRY+ZKERSTEN*(ZLAMBDASAT-RLAMBDADRY)
    ELSE
      ZDIF(JL,JK)=0.0_JPRB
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
      ZRHS(JL,JK)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

!     Layers KLEVS

JK=KLEVS
DO JL=KIDIA,KFDIA
  IF (LLDOSOIL(JL)) THEN
    ZLST(JL,JK)=0.0_JPRB
    ZCDZ(JL,JK)=PCTSA(JL,JK)*RDAT(JK)
    ZRHS(JL,JK)=0.0_JPRB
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
    PTSDFL(JL)=0.0_JPRB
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
     & PFRTI(JL,4)*PAHFSTI(JL,4)+&
     & PFRTI(JL,6)*PAHFSTI(JL,6)+&
     & PFRTI(JL,8)*PAHFSTI(JL,8)  
! Latent heat flux
    PDHTTS(JL,1,10)=RLVTT*(PFRTI(JL,3)*PEVAPTI(JL,3)+&
     & PFRTI(JL,4)*PEVAPTI(JL,4)+&
     & PFRTI(JL,6)*PEVAPTI(JL,6)+&
     & PFRTI(JL,8)*PEVAPTI(JL,8))  
! Flux snow-soil
    PDHTTS(JL,1,13)=PGSN(JL)
  ELSE
    PDHTTS(JL,1,9:10)=0.0_JPRB
    PDHTTS(JL,1,13)=0.0_JPRB
  ENDIF
ENDDO
PDHTTS(KIDIA:KFDIA,2:KLEVS,9:10)=0.0_JPRB
PDHTTS(KIDIA:KFDIA,2:KLEVS,13)=0.0_JPRB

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
      PDHTTS(JL,JK,1:4)=0.0_JPRB
      PDHTTS(JL,JK,12)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

DO JK=1,KLEVS-1
  DO JL=KIDIA,KFDIA
    IF (LLDOSOIL(JL)) THEN
! Ground heat flux
      PDHTTS(JL,JK,11)=RSIMP*(ZTSA(JL,JK)-ZTSA(JL,JK+1))*ZLST(JL,JK)/&
       & PTMST  
    ELSE
      PDHTTS(JL,JK,11)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO
PDHTTS(KIDIA:KFDIA,KLEVS,11)=0.0_JPRB

IF (LHOOK) CALL DR_HOOK('SRFT',1,ZHOOK_HANDLE)
END SUBROUTINE SRFT
