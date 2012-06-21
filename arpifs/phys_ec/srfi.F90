SUBROUTINE SRFI(&
 & KIDIA  , KFDIA  , KLON   , KLEVS , KTILES,&
 & KLEVI  , KDHVTIS,KDHFTIS ,&
 & PTMST  ,&
 & PTIAM1M,&
 & PFRTI  , PAHFSTI, PEVAPTI,&
 & PSLRFL ,PSSRFLTI,&
 & PTIA   , LDICE  , LDNH   ,&
 & PDHTIS)  

!**** *SRFI* - Computes temperature changes in soil.

!     P.VITERBO/A.BELJAARS      E.C.M.W.F.     15/03/1999
!     Modified P. Viterbo       17-05-2000  Surface DDH for TILES

!     PURPOSE.
!     --------

!**   Computes temperature evolution of sea ice  

!**   INTERFACE.
!     ----------

!          *SRFI* IS CALLED FROM *SURF*.

!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SOIL LAYERS
!    *KTILES*     NUMBER OF SURFACE TILES
!    *KLEVI*      Number of sea ice layers (diagnostics)
!    *KDHVTIS*    Number of variables for sea ice energy budget
!    *KDHFTIS*    Number of fluxes for sea ice energy budget

!     INPUT PARAMETERS (REAL):

!    *PTMST*      TIME STEP                                      S

!     INPUT PARAMETERS (LOGICAL):

!    *LDICE*      ICE MASK (TRUE for sea ice)
!    *LDNH*       TRUE FOR NORTHERN HEMISPHERE

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PTIAM1M*    SEA ICE TEMPERATURE                            K
!    *PSLRFL*     NET LONGWAVE  RADIATION AT THE SURFACE        W/M**2
!    *PFRTI*      TILE FRACTIONS                              (0-1)
!            1 : WATER                  5 : SNOW ON LOW-VEG+BARE-SOIL
!            2 : ICE                    6 : DRY SNOW-FREE HIGH-VEG
!            3 : WET SKIN               7 : SNOW UNDER HIGH-VEG
!            4 : DRY SNOW-FREE LOW-VEG  8 : BARE SOIL
!    *PAHFSTI*    TILE SURFACE SENSIBLE HEAT FLUX                 W/M2
!    *PEVAPTI*    TILE SURFACE MOISTURE FLUX                     KG/M2/S
!    *PSSRFLTI*   TILE NET SHORTWAVE RADIATION FLUX AT SURFACE    W/M2

!     UPDATED PARAMETERS AT T+1 (UNFILTERED,REAL):

!    *PTIA*       SOIL TEMPERATURE                               K

!     OUTPUT PARAMETERS (DIAGNOSTIC):

!    *PDHTIS*     Diagnostic array for ice T (see module yomcdh)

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

USE YOMCST   , ONLY : RLSTT
USE YOESOIL  , ONLY : RSIMP, RDAI    , RTFREEZSICE,&
 & RTMELTSICE, RDANSICE , RDARSICE, RRCSICE    , RCONDSICE  

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDHVTIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDHFTIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTMST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTIAM1M(KLON,KLEVS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAHFSTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVAPTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLRFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSSRFLTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTIA(KLON,KLEVS) 
LOGICAL           ,INTENT(IN)    :: LDICE(KLON) 
LOGICAL           ,INTENT(IN)    :: LDNH(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDHTIS(KLON,KLEVI,KDHVTIS+KDHFTIS) 
!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------

!      LOCAL VARIABLES

REAL(KIND=JPRB) :: ZSURFL(KLON)
REAL(KIND=JPRB) :: ZRHS(KLON,KLEVS), ZCDZ(KLON,KLEVS),&
 & ZLST(KLON,KLEVS),&
 & ZTIA(KLON,KLEVS)  
REAL(KIND=JPRB) :: ZDAI(KLON,KLEVS)
LOGICAL :: LLDOICE(KLON)

INTEGER(KIND=JPIM) :: JK, JL

REAL(KIND=JPRB) :: ZCONS1, ZCONS2, ZSLRFL, ZSSRFL, ZTHFL, ZTMST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "srfwdif.intfb.h"

!*         1. SET UP SOME CONSTANTS.
!             --- -- ---- ----------

!*    PHYSICAL CONSTANTS.
!     -------- ----------

IF (LHOOK) CALL DR_HOOK('SRFI',0,ZHOOK_HANDLE)
DO JK=1,KLEVS-1
  ZDAI(KIDIA:KFDIA,JK)=RDAI(JK)
ENDDO
WHERE (LDNH(KIDIA:KFDIA))
  ZDAI(KIDIA:KFDIA,KLEVS)=RDARSICE-(RDAI(1)+RDAI(2)+RDAI(3))
ELSEWHERE
  ZDAI(KIDIA:KFDIA,KLEVS)=RDANSICE-(RDAI(1)+RDAI(2)+RDAI(3))
ENDWHERE

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

ZTMST=PTMST
ZCONS1=ZTMST*RSIMP*2.
ZCONS2=1.0_JPRB-1.0_JPRB/RSIMP

!*         2. Compute net heat flux at the surface.
!             -------------------------------------

DO JL=KIDIA,KFDIA
  LLDOICE(JL)=LDICE(JL)
  IF (LLDOICE(JL)) THEN
    ZSSRFL=PSSRFLTI(JL,2)
    ZSLRFL=PSLRFL(JL)
    ZTHFL=PAHFSTI(JL,2)+RLSTT*PEVAPTI(JL,2)
    ZSURFL(JL)=ZSSRFL+ZSLRFL+ZTHFL
  ELSE
    ZSURFL(JL)=0.0_JPRB
  ENDIF
ENDDO

!*         3. Set arrays
!             ----------

!     Layer 1

JK=1
DO JL=KIDIA,KFDIA
  IF (LLDOICE(JL)) THEN
    ZLST(JL,JK)=ZCONS1*RCONDSICE/(ZDAI(JL,JK)+ZDAI(JL,JK+1))
    ZCDZ(JL,JK)=RRCSICE*ZDAI(JL,JK)
    ZRHS(JL,JK)=ZTMST*ZSURFL(JL)/ZCDZ(JL,JK)
  ENDIF
ENDDO

!     Layers 2 to KLEVS-1

DO JK=2,KLEVS-1
  DO JL=KIDIA,KFDIA
    IF (LLDOICE(JL)) THEN
      ZLST(JL,JK)=ZCONS1*RCONDSICE/(ZDAI(JL,JK)+ZDAI(JL,JK+1))
      ZCDZ(JL,JK)=RRCSICE*ZDAI(JL,JK)
      ZRHS(JL,JK)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

!     Layers KLEVS

JK=KLEVS
DO JL=KIDIA,KFDIA
  IF (LLDOICE(JL)) THEN
    ZLST(JL,JK)=ZCONS1*RCONDSICE/(2.*ZDAI(JL,JK))
    ZCDZ(JL,JK)=RRCSICE*ZDAI(JL,JK)
    ZRHS(JL,JK)=(RTFREEZSICE/RSIMP)*ZLST(JL,JK)/ZCDZ(JL,JK)
  ENDIF
ENDDO

!*         4. Call tridiagonal solver
!             -----------------------

CALL SRFWDIF(KIDIA,KFDIA,KLON,KLEVS,PTIAM1M,ZLST,ZRHS,ZCDZ,ZTIA,LLDOICE)

!*          5. DDH diagnostics
!              ---------------

DO JL=KIDIA,KFDIA
  IF (LLDOICE(JL)) THEN
! Sensible heat flux
    PDHTIS(JL,1,9)=PFRTI(JL,2)*PAHFSTI(JL,2)
! Latent heat flux
    PDHTIS(JL,1,10)=RLSTT*PFRTI(JL,2)*PEVAPTI(JL,2)
  ELSE
    PDHTIS(JL,1,9:10)=0.0_JPRB
    PDHTIS(JL,1,13)=0.0_JPRB
  ENDIF
ENDDO
PDHTIS(KIDIA:KFDIA,2:KLEVI,9:10)=0.0_JPRB
! Flux ice-soil
PDHTIS(KIDIA:KFDIA,1:KLEVI,13)=0.0_JPRB

DO JK=1,KLEVI
  DO JL=KIDIA,KFDIA
    IF (LLDOICE(JL)) THEN
! Heat capacity per unit surface
      PDHTIS(JL,JK,1)=RRCSICE*ZDAI(JL,JK)
! Soil temperature
      PDHTIS(JL,JK,2)=PTIAM1M(JL,JK)
! Layer energy per unit surface
      PDHTIS(JL,JK,3)=RRCSICE*ZDAI(JL,JK)*PTIAM1M(JL,JK)
! Layer depth
      PDHTIS(JL,JK,4)=ZDAI(JL,JK)
    ELSE
      PDHTIS(JL,JK,1:4)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO
! Ice water phase changes
PDHTIS(KIDIA:KFDIA,1:KLEVI,12)=0.0_JPRB

DO JK=1,KLEVI-1
  DO JL=KIDIA,KFDIA
    IF (LLDOICE(JL)) THEN
! Ground heat flux
      PDHTIS(JL,JK,11)=RSIMP*(ZTIA(JL,JK)-ZTIA(JL,JK+1))*ZLST(JL,JK)/&
       & PTMST  
    ELSE
      PDHTIS(JL,JK,11)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO
DO JL=KIDIA,KFDIA
  IF (LLDOICE(JL)) THEN
    PDHTIS(JL,KLEVS,11)=RSIMP*(ZTIA(JL,KLEVS)-RTFREEZSICE)*ZLST(JL,JK)/&
     & PTMST  
  ELSE
    PDHTIS(JL,KLEVS,11)=0.0_JPRB
  ENDIF
ENDDO

!*         6. New temperatures
!             ----------------

DO JK=1,KLEVS
  DO JL=KIDIA,KFDIA
    IF (LLDOICE(JL)) THEN
      PTIA(JL,JK)=PTIAM1M(JL,JK)*ZCONS2+ZTIA(JL,JK)
    ELSE
      PTIA(JL,JK)=RTFREEZSICE
    ENDIF
    PTIA(JL,JK)=MIN(PTIA(JL,JK),RTMELTSICE)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('SRFI',1,ZHOOK_HANDLE)
END SUBROUTINE SRFI
