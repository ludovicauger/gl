SUBROUTINE SRFI(&
  &KIDIA  , KFDIA  , KLON   , KLEVS , KTILES,&
  &KLEVI  , KDHVTIS,KDHFTIS ,&
  &PTMST  ,&
  &PTIAM1M,&
  &PFRTI  , PAHFSTI, PEVAPTI,&
  &PSLRFL ,PSSRFLTI,&
  &PTIA   , LDICE  , LDNH   ,&
  &PDHTIS)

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

#include "tsmbkind.h"

USE YOMCST   , ONLY : RLSTT
USE YOESOIL  , ONLY : RSIMP, RDAI    , RTFREEZSICE,&
     &RTMELTSICE, RDANSICE , RDARSICE, RRCSICE    , RCONDSICE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEVS
INTEGER_M :: KLON
INTEGER_M :: KTILES
INTEGER_M :: KLEVI
INTEGER_M :: KDHVTIS,KDHFTIS

!     DUMMY REAL SCALARS
REAL_B :: PTMST




!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


LOGICAL  LDICE(KLON),LDNH(KLON)
REAL_B :: PTIAM1M(KLON,KLEVS)
REAL_B :: PSLRFL(KLON)
REAL_B :: PTIA(KLON,KLEVS)
REAL_B :: PFRTI(KLON,KTILES),PSSRFLTI(KLON,KTILES),&
     &PAHFSTI(KLON,KTILES),PEVAPTI(KLON,KTILES)
REAL_B :: PDHTIS(KLON,KLEVI,KDHVTIS+KDHFTIS)

!      LOCAL VARIABLES

REAL_B :: ZSURFL(KLON)
REAL_B :: ZRHS(KLON,KLEVS), ZCDZ(KLON,KLEVS),&
     &ZLST(KLON,KLEVS), ZDIF(KLON,KLEVS),&
     &ZTIA(KLON,KLEVS)
REAL_B :: ZDAI(KLON,KLEVS)
LOGICAL LLDOICE(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZCONS1, ZCONS2, ZSLRFL, ZSSRFL, ZTHFL, ZTMST



!*         1. SET UP SOME CONSTANTS.
!             --- -- ---- ----------

!*    PHYSICAL CONSTANTS.
!     -------- ----------

DO JK=1,KLEVS-1
  ZDAI(KIDIA:KFDIA,JK)=RDAI(JK)
ENDDO
WHERE (LDNH(KIDIA:KFDIA))
  ZDAI(KIDIA:KFDIA,KLEVS)=RDARSICE-(RDAI(1)+RDAI(2)+RDAI(3))
ELSEWHERE
  ZDAI(KIDIA:KFDIA,KLEVS)=RDANSICE-(RDAI(1)+RDAI(2)+RDAI(3))
END WHERE

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

ZTMST=PTMST
ZCONS1=ZTMST*RSIMP*2.
ZCONS2=_ONE_-_ONE_/RSIMP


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
    ZSURFL(JL)=_ZERO_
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
      ZRHS(JL,JK)=_ZERO_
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
    PDHTIS(JL,1,9:10)=_ZERO_
    PDHTIS(JL,1,13)=_ZERO_
  ENDIF
ENDDO
PDHTIS(KIDIA:KFDIA,2:KLEVI,9:10)=_ZERO_
! Flux ice-soil
PDHTIS(KIDIA:KFDIA,1:KLEVI,13)=_ZERO_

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
      PDHTIS(JL,JK,1:4)=_ZERO_
    ENDIF
  ENDDO
ENDDO
! Ice water phase changes
PDHTIS(KIDIA:KFDIA,1:KLEVI,12)=_ZERO_

DO JK=1,KLEVI-1
  DO JL=KIDIA,KFDIA
    IF (LLDOICE(JL)) THEN
! Ground heat flux
      PDHTIS(JL,JK,11)=RSIMP*(ZTIA(JL,JK)-ZTIA(JL,JK+1))*ZLST(JL,JK)/&
       &PTMST
    ELSE
      PDHTIS(JL,JK,11)=_ZERO_
    ENDIF
  ENDDO
ENDDO
DO JL=KIDIA,KFDIA
  IF (LLDOICE(JL)) THEN
    PDHTIS(JL,KLEVS,11)=RSIMP*(ZTIA(JL,KLEVS)-RTFREEZSICE)*ZLST(JL,JK)/&
     &PTMST
  ELSE
    PDHTIS(JL,KLEVS,11)=_ZERO_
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

RETURN
END SUBROUTINE SRFI
