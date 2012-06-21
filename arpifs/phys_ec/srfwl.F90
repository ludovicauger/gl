SUBROUTINE SRFWL(&
  &KIDIA,KFDIA,KLON,KTILES,&
  &KDHVIIS,KDHFIIS,&
  &PTMST,&
  &PWLM1M,&
  &PCVL,PCVH,PWLMX,&
  &PFRTI,PEVAPTI,PRSFC,PRSFL,PEVAPSNW,&
  &PWL,PFWEL1,PTSFC,PTSFL,PEINTTI,&
  &LDLAND,&
  &PDHIIS)

     
!**** *SRFWL* - COMPUTES CHANGES IN THE SKIN RESERVOIR.

!     Original   P.VITERBO      E.C.M.W.F.     16/01/89
!     Modified   P.VITERBO    99-03-26   Tiling of the land surface
!     Modified   P.VITERBO    17-05-2000 Surface DDH for TILES

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE CHANGES IN THE SKIN RESERVOIR AND
!     THE RUN-OFF BEFORE THE SNOW MELTS.

!**   INTERFACE.
!     ----------

!          *SRFWL* IS CALLED FROM *SURF*.


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KTILES*     NUMBER OF TILES (I.E. SUBGRID AREAS WITH DIFFERENT 
!                 SURFACE BOUNDARY CONDITION)
!    *KDHVIIS*    Number of variables for interception layer water budget
!    *KDHFIIS*    Number of fluxes for interception layer water budget

!     INPUT PARAMETERS (REAL):

!    *PTMST*      TIME STEP                                      S

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PWLM1M*     SKIN RESERVOIR WATER CONTENT                   M
!    *PCVL*       LOW VEGETATION COVER  (CORRECTED)              (0-1)
!    *PCVH*       HIGH VEGETATION COVER (CORRECTED)              (0-1)
!    *PWLMX*      MAXIMUM SKIN RESERVOIR CAPACITY                M
!    *PFRTI*      TILE FRACTIONS                                 (0-1)
!            1 : WATER                  5 : SNOW ON LOW-VEG+BARE-SOIL
!            2 : ICE                    6 : DRY SNOW-FREE HIGH-VEG
!            3 : WET SKIN               7 : SNOW UNDER HIGH-VEG
!            4 : DRY SNOW-FREE LOW-VEG  8 : BARE SOIL
!    *PEVAPTI*      SURFACE MOISTURE FLUX, FOR EACH TILE       KG/M2/S
!    *PRSFC*      CONVECTIVE RAIN FLUX AT THE SURFACE          KG/M**2/S
!    *PRSFL*      LARGE SCALE RAIN FLUX AT THE SURFACE         KG/M**2/S
!    *PEVAPSNW*   EVAPORATION FROM SNOW UNDER FOREST           KG/M**2/S


!     OUTPUT PARAMETERS AT T+1 (UNFILTERED,REAL):

!    *PWL*        SKIN RESERVOIR WATER CONTENT                   M
!    *PFWEL1*     SKIN CONTRIBUTION TO THE EVAPORATION FROM
!                        SKIN AND TOP LAYER                      M/S
!    *PTSFC*      CONVECTIVE THROUGHFALL AT THE SURFACE        KG/M**2/S
!    *PTSFL*      LARGE SCALE THROUGHFALL AT THE SURFACE       KG/M**2/S
!                  (NB: THROUGHFALL=RAINFALL-INTERCEPTION)
!    *PEINTTI*    TILE EVAPORATION SEEN BY THE INTERCEPTION
!                 LAYER (INCLUDES NUMERICAL EVAPORATION
!                 MISMATCHES, FOR TILE 3, AND DEW DEPOSITION
!                 FOR TILES 3,4,6,7,8)                         KG/M**2/S

!     OUTPUT PARAMETERS (DIAGNOSTIC):

!    *PDHIIS*     Diagnostic array for interception layer (see module yomcdh)

!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION.

!     EXTERNALS.
!     ----------

!          NONE.

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RPSFR
USE YOEVEG   , ONLY : RVINTER

!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLON
INTEGER_M :: KTILES
INTEGER_M :: KDHVIIS,KDHFIIS

!     DUMMY REAL SCALARS
REAL_B :: PTMST

REAL_B :: PWLM1M(KLON)
REAL_B :: PCVL(KLON)     ,PCVH(KLON)     ,PWLMX(KLON)
REAL_B :: PFRTI(KLON,KTILES),PEVAPTI(KLON,KTILES)
REAL_B :: PRSFC(KLON)    ,PRSFL(KLON)    ,PTSFC(KLON)    ,PTSFL(KLON)
REAL_B :: PEVAPSNW(KLON)
REAL_B :: PWL(KLON)      ,PFWEL1(KLON)
REAL_B :: PEINTTI(KLON,KTILES)
REAL_B :: PDHIIS(KLON,KDHVIIS+KDHFIIS)
LOGICAL LDLAND(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL, JTILE

!     LOCAL REAL SCALARS
REAL_B :: ZCONS1, ZDHFQW, ZELIQUID, ZEPFR, ZEPPRCP,&
          &ZEPTINY, ZIPRCP, ZMPRCP, ZPSFR, ZQHFLW, ZTMST, &
          &ZTPRCP, ZVINTER, ZWL


!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------

!*               PHYSICAL CONSTANTS.

ZVINTER=RVINTER
ZPSFR=RPSFR

!*    SECURITY PARAMETERS

ZEPTINY=10._JPRB*TINY(RHOH2O)
ZEPPRCP=ZEPTINY
ZEPFR=10._JPRB*ZEPTINY

!*    COMPUTATIONAL CONSTANTS.

ZTMST=PTMST
ZCONS1=ZTMST/RHOH2O

PEINTTI(KIDIA:KFDIA,1:KTILES)=_ZERO_

!     ------------------------------------------------------------------

!*          2.  CORRECT FOR 0 < PWLM1M < WLMX.
!               ------- --- - - ------ - -----

DO JL=KIDIA,KFDIA
  IF (LDLAND(JL)) THEN
    PWL(JL)=MAX(_ZERO_,MIN(PWLMX(JL)-ZEPTINY,PWLM1M(JL)))
! Labelled evaporation seen by the interception reservoir
    PEINTTI(JL,3)=PEINTTI(JL,3)+(PWL(JL)-PWLM1M(JL))/ZCONS1
  ELSE
!    Sea points
    PWL(JL)=_ZERO_
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*          3.  UPWARDS EVAPORATION.
!               ------- ------------

DO JL=KIDIA,KFDIA
  IF (LDLAND(JL)) THEN

!           INITIALISE PWL (TO MAKE THE CODE SIMPLER).

    PWL(JL)=PWLM1M(JL)

!           EVAPORATION OF THE SKIN RESERVOIR (EL < 0).

    IF (PEVAPTI(JL,3) < _ZERO_) THEN
      ZWL=PWLM1M(JL)
      ZQHFLW=ZCONS1*PFRTI(JL,3)*PEVAPTI(JL,3)
      PWL(JL)=ZWL+ZQHFLW
      PWL(JL)=MAX(_ZERO_,PWL(JL))
! Evaporation seen by the interception reservoir
      PEINTTI(JL,3)=PEINTTI(JL,3)+(PWL(JL)-ZWL)/ZCONS1
    ENDIF
  ENDIF
ENDDO

!           4.  COLLECTION OF DEW BY THE SKIN RESERVOIR.
!               ---------- -- --- -- --- ---- ----------
!              (Ci*Ei > 0.), for i=3,4,6,7,8

DO JTILE=1,KTILES
  IF (JTILE == 1.OR. JTILE == 2.OR. JTILE == 5) CYCLE
  DO JL=KIDIA,KFDIA
    IF (LDLAND(JL)) THEN
      IF (JTILE == 7) THEN
        ZELIQUID=PFRTI(JL,JTILE)*(PEVAPTI(JL,JTILE)-PEVAPSNW(JL))
      ELSE
        ZELIQUID=PFRTI(JL,JTILE)*PEVAPTI(JL,JTILE)
      ENDIF
      IF (ZELIQUID > _ZERO_) THEN
        ZWL=PWL(JL)
        ZQHFLW=ZCONS1*ZELIQUID
        PWL(JL)=ZWL+MIN(PWLMX(JL)-ZEPTINY-ZWL,ZQHFLW)
        PEINTTI(JL,JTILE)=PEINTTI(JL,JTILE)+(PWL(JL)-ZWL)/ZCONS1
      ENDIF
    ENDIF
  ENDDO
ENDDO

!           5.  BUDGETS.
!               --------

DO JL=KIDIA,KFDIA
  IF (LDLAND(JL)) THEN
    PFWEL1(JL)=PFWEL1(JL)+(PWL(JL)-PWLM1M(JL))/ZTMST
  ELSE
    PFWEL1(JL)=_ZERO_
  ENDIF
ENDDO

!           6.  INTERCEPTION OF PRECIPITATION BY THE VEGETATION.
!               ------------ -- ------------- -- --- -----------

DO JL=KIDIA,KFDIA

  IF (LDLAND(JL)) THEN

!          LARGE SCALE PRECIPITATION.

    IF (PRSFL(JL) > ZEPPRCP) THEN
      ZTPRCP=PRSFL(JL)
      ZIPRCP=ZTPRCP*(PCVL(JL)+PCVH(JL))*ZVINTER
      ZMPRCP=MIN(PWLMX(JL)-ZEPTINY-PWL(JL),ZCONS1*ZIPRCP)
      PWL(JL)=PWL(JL)+ZMPRCP
      PTSFL(JL)=PRSFL(JL)-ZMPRCP/ZCONS1
    ELSE
      PTSFL(JL)=_ZERO_
    ENDIF

!          CONVECTIVE PRECIPITATION.

    IF (PRSFC(JL) > ZEPPRCP) THEN
      ZTPRCP=PRSFC(JL)*ZPSFR
      ZIPRCP=ZTPRCP*(PCVL(JL)+PCVH(JL))*ZVINTER
      ZMPRCP=MIN(PWLMX(JL)-ZEPTINY-PWL(JL),ZCONS1*ZIPRCP)/ZPSFR
      PWL(JL)=PWL(JL)+ZMPRCP
      PTSFC(JL)=PRSFC(JL)-ZMPRCP/ZCONS1
    ELSE
      PTSFC(JL)=_ZERO_
    ENDIF

!          SEA POINTS.

  ELSE
    PTSFC(JL)=PRSFC(JL)
    PTSFL(JL)=PRSFL(JL)
  ENDIF
ENDDO

!           7.  DDH Diagnostics.
!               ----------------

! Interception layer water
PDHIIS(KIDIA:KFDIA,1)=RHOH2O*PWLM1M(KIDIA:KFDIA)
! Large-scale interception
PDHIIS(KIDIA:KFDIA,2)=PRSFL(KIDIA:KFDIA)-PTSFL(KIDIA:KFDIA)
! Convective interception
PDHIIS(KIDIA:KFDIA,3)=PRSFC(KIDIA:KFDIA)-PTSFC(KIDIA:KFDIA)
! Evaporation of intercepted water
PDHIIS(KIDIA:KFDIA,4)=PEINTTI(KIDIA:KFDIA,3)+PEINTTI(KIDIA:KFDIA,4)+&
 &                    PEINTTI(KIDIA:KFDIA,6)+PEINTTI(KIDIA:KFDIA,7)+&
 &                    PEINTTI(KIDIA:KFDIA,8)

RETURN
END SUBROUTINE SRFWL
