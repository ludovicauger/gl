SUBROUTINE SRFMAIN(&
   &KIDIA   , KFDIA , KLON  , KLEV  , KLEVS  , KTILES &
 &, KLEVSN  , KLEVI ,KDHVTSS,KDHFTSS, KDHVTTS,KDHFTTS &
 &, KDHVTIS ,KDHFTIS,KDHVSSS,KDHFSSS, KDHVIIS,KDHFIIS &
 &, KDHVWLS ,KDHFWLS &
 &, PTSPHY  , KTVL  , KTVH  , PFRTI , PAHFSTI, PEVAPTI, PSSRFLTI &
 &, LDLAND  , LDSICE, LDSI  , LDNH &
 &, PSNM1M  ,PTSNM1M,PASNM1M,PRSNM1M, PTSAM1M, PTIAM1M &
 &, PWLM1M  ,PWSAM1M &
 &, PRSFC   , PRSFL , PEMIS, PSLRFL &
 &, PSSFC   , PSSFL &
 &, PCVL    , PCVH  , PWLMX ,PEVAPSNW&
!-DIAGNOSTICS OUTPUT
 &, PTSDFL  , PROFD , PROFS , PWFSD , PMELT &
 &, PFWEV &
!-TENDENCIES OUTPUT
 &, PSNE1   , PTSNE1, PASNE1, PRSNE1, PTSAE1 , PTIAE1, PWLE1 &
 &, PWSAE1 &
! DDH OUTPUTS
 &, PDHTSS  , PDHTTS, PDHTIS, PDHSSS, PDHIIS , PDHWLS)

!**** *SRFMAIN* - UPDATES LAND VALUES OF TEMPERATURE, MOISTURE AND SNOW.

!     P.VITERBO       E.C.M.W.F.     16/03/93.
!     MODIFIED BY
!     SURFACE TILES   P.VITERBO/ACMB          8/03/99.
!     Surface DDH for TILES P. Viterbo        17/05/2000.

!     PURPOSE.
!     --------

!          This routine updates the sea ice values of temperature
!     and the land values of soil temperature, skin soil water,
!     moisture in soil layers (in M scaled to the first reservoir depth),
!     snow mass (in M water equivalent), snow temperature, snow density
!     and snow albedo. For temperature, this is done via a forward time
!     step damped with some implicit linear considerations: as if all
!     fluxes that explicitely depend on the variable had only a linear
!     variation around the t-1 value. For moisture: (a) the evaporation
!     of the interception layer is treated implicitely, via a
!     linearization, while the other sources are treated explicitely;
!     (b) The soil transfer is "fully semi-implicit" similar to vertical
!     diffusion. Lower boundary conditons are no heat flux and free
!     drainage.

!**   INTERFACE.
!     ----------

!          *SRFMAIN* IS CALLED FROM *CALLPAR*.
!          THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE:
!     TSA,WL,WSA,SN AT T-1,TSK,SURFACE FLUXES COMPUTED IN OTHER PARTS OF
!     THE PHYSICS, AND W AND LAND-SEA MASK. IT RETURNS AS AN OUTPUT
!     TENDENCIES TO THE SAME VARIABLES (TSA,WL,WSA,SN).


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLEV*       NUMBER OF LEVELS
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SOIL LAYERS
!    *KTILES*     NUMBER OF TILES (I.E. SUBGRID AREAS WITH DIFFERENT 
!                 SURFACE BOUNDARY CONDITION)
!    *KTVL*       VEGETATION TYPE FOR LOW VEGETATION FRACTION
!    *KTVH*       VEGETATION TYPE FOR HIGH VEGETATION FRACTION
!    *KLEVSN*     Number of snow layers (diagnostics) 
!    *KLEVI*      Number of sea ice layers (diagnostics)
!    *KDHVTSS*    Number of variables for snow energy budget
!    *KDHFTSS*    Number of fluxes for snow energy budget
!    *KDHVTTS*    Number of variables for soil energy budget
!    *KDHFTTS*    Number of fluxes for soil energy budget
!    *KDHVTIS*    Number of variables for sea ice energy budget
!    *KDHFTIS*    Number of fluxes for sea ice energy budget
!    *KDHVSSS*    Number of variables for snow water budget
!    *KDHFSSS*    Number of fluxes for snow water budget
!    *KDHVIIS*    Number of variables for interception layer water budget
!    *KDHFIIS*    Number of fluxes for interception layer water budget
!    *KDHVWLS*    Number of variables for soil water budget
!    *KDHFWLS*    Number of fluxes for soil water budget

!     INPUT PARAMETERS (REAL):

!    *PSICE*      .LT.0.5 FOR LATITUDE ROWS WITH NO SEA ICE POINTS
!    *PEPS*       COEFFICIENT FOR TIME FILTER
!    *PTSPHY*     TIME STEP FOR THE PHYSICS                      S
!    *PFRTI*      TILE FRACTIONS                              (0-1)
!            1 : WATER                  5 : SNOW ON LOW-VEG+BARE-SOIL
!            2 : ICE                    6 : DRY SNOW-FREE HIGH-VEG
!            3 : WET SKIN               7 : SNOW UNDER HIGH-VEG
!            4 : DRY SNOW-FREE LOW-VEG  8 : BARE SOIL
!    *PAHFSTI*      SURFACE SENSIBLE HEAT FLUX, FOR EACH TILE  W/M2
!    *PEVAPTI*      SURFACE MOISTURE FLUX, FOR EACH TILE      KG/M2/S
!    *PSSRFLTI*     NET SHORTWAVE RADIATION FLUX AT SURFACE, FOR
!                       EACH TILE                                 W/M2

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)
!    *LDSICE*     SEA ICE MASK (.T. OVER SEA ICE)
!    *LDSI*       TRUE IF THERMALLY RESPONSIVE SEA-ICE
!    *LDNH*       TRUE FOR NORTHERN HEMISPHERE LATITUDE ROW

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PSNM1M*     SNOW (EQUIVALENT WATER DEPTH)                  M
!    *PTSAM1M*    SOIL TEMPERATURE                               K
!    *PTIAM1M*    SEA-ICE TEMPERATURE                            K
!          (NB: REPRESENTS THE FRACTION OF ICE ONLY, NOT THE GRID-BOX)
!    *PWLM1M*     SKIN RESERVOIR WATER CONTENT                   M
!    *PWSAM1M*    SOIL MOISTURE                               SCALED M
!    *PRSFC*      CONVECTIVE RAIN FLUX AT THE SURFACE          KG/M**2/S
!    *PRSFL*      LARGE SCALE RAIN FLUX AT THE SURFACE         KG/M**2/S
!    *PEMIS*      MODEL SURFACE LONGWAVE EMISSIVITY
!    *PSLRFL*     NET LONGWAVE  RADIATION AT THE SURFACE         W/M**2
!    *PSSFC*      CONVECTIVE  SNOW FLUX AT THE SURFACE         KG/M**2/S
!    *PSSFL*      LARGE SCALE SNOW FLUX AT THE SURFACE         KG/M**2/S
!    *PCVL*       LOW VEGETATION COVER  (CORRECTED)              (0-1)
!    *PCVH*       HIGH VEGETATION COVER (CORRECTED)              (0-1)
!    *PWLMX*      MAXIMUM SKIN RESERVOIR CAPACITY                M
!    *PEVAPSNW*   EVAPORATION FROM SNOW UNDER FOREST           KG/M**2/S

!     OUTPUT PARAMETERS (TENDENCIES):

!    *PSNE1*      SNOW (EQUIVALENT WATER DEPTH) TENDENCY        M/S
!    *PTSNE1*     SNOW TEMPERATURE                              K/S
!    *PASNE1*     SNOW ALBEDO                                   -/S
!    *PRSNE1*     SNOW DENSITY                                KG/M**3/S
!    *PTSAE1*     SOIL TEMPERATURE TENDENCY                     K/S
!    *PTIAE1*     SEA-ICE TEMPERATURE TENDENCY                  K/S
!          (NB: REPRESENTS THE FRACTION OF ICE ONLY, NOT THE GRID-BOX)
!    *PWLE1*      SKIN RESERVOIR WATER CONTENT TENDENCY         M/S
!    *PWSAE1M*    SOIL MOISTURE TENDENCY                   (SCALED M)/S

!     OUTPUT PARAMETERS (DIAGNOSTIC):

!    *PTSDFL*     UPWARD FLUX BETWEEN SURFACE AND DEEP LAYER   W/M**2
!    *PROFD*      DEEP LAYER RUN-OFF                            M/S
!    *PROFS*      SURFACE RUN-OFF                               M/S
!    *PWFSD*      WATER FLUX BETWEEN LAYER 1 AND 2              M/S
!    *PMELT*      WATER FLUX CORRESPONDING TO SURFACE SNOW MELT M/S
!    *PFWEV*      EVAPORATION OVER LAND SURFACE                 M/S
!    *PDHTSS*     Diagnostic array for snow T (see module yomcdh)
!    *PDHTTS*     Diagnostic array for soil T (see module yomcdh)
!    *PDHTIS*     Diagnostic array for ice T (see module yomcdh)
!    *PDHSSS*     Diagnostic array for snow mass (see module yomcdh)
!    *PDHIIS*     Diagnostic array for interception layer (see module yomcdh)
!    *PDHWLS*     Diagnostic array for soil water (see module yomcdh)


!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION. FOR THE TIME FILTER
!     SEE CORRESPONDING PART OF THE DOCUMENTATION OF THE ADIABATIC CODE.

!     EXTERNALS.
!     ----------

!          *SRFT*   COMPUTES THE TEMPERATURE CHANGES BEFORE THE SNOW
!                   MELTING.
!          *SRFWL*  COMPUTES THE SKIN RESERVOIR CHANGES.
!          *SRFWEXC*COMPUTES THE RUN-OFF AND SETS THE COEFFICIENTS OF
!                   THE TRIDIAGONAL MOISTURE SYSTEM OF EQUATIONS.
!          *SRFWDIF*SOLUTION OF THE TRIDIAGONAL MOISTURE SYSTEM OF EQUATIO
!          *SRFWINC*INCRMENTS OF SOIL MOSITURE, COMPUTATION OF DIAGNOSTICS
!          *SRFSN*  COMPUTES SNOW DEPTH CHANGES BEFORE SNOW MELTING.
!          *SRFSML* COMPUTES TEMPERATURE, SKIN RESERVOIR, SOIL WATER
!                   AND SNOW DEPTH CHANGES DUE TO SNOW MELTING.
!          *SRFWNG* CORRECTIONS TO AVOID NEGATIVE SOIL MOISTURE.

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOETHF   , ONLY : RHOH2O
USE YOEVEG   , ONLY : REPEVAP
USE YOESOIL  , ONLY : RDAW
USE YOMCST   , ONLY : RLVTT    ,RLSTT


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLEVS
INTEGER_M :: KLON
INTEGER_M :: KTILES
INTEGER_M :: KLEVSN,KLEVI
INTEGER_M :: KDHVTSS,KDHFTSS,KDHVTTS,KDHFTTS
INTEGER_M :: KDHVTIS,KDHFTIS,KDHVSSS,KDHFSSS,KDHVIIS,KDHFIIS
INTEGER_M :: KDHVWLS,KDHFWLS

!     DUMMY REAL SCALARS
REAL_B :: PTSPHY

INTEGER_M :: KTVL(KLON),KTVH(KLON)
REAL_B ::    PFRTI(KLON,KTILES),PAHFSTI(KLON,KTILES),&
        &PEVAPTI(KLON,KTILES),PSSRFLTI(KLON,KTILES)
REAL_B :: PSNM1M(KLON)   ,PTSNM1M(KLON)         ,PASNM1M(KLON)  ,&
     &PRSNM1M(KLON)  ,PTSAM1M(KLON,KLEVS)   ,PTIAM1M(KLON,KLEVS),&
     &PWLM1M(KLON)   ,PWSAM1M(KLON,KLEVS)
REAL_B :: PRSFC(KLON)    ,&
     &PRSFL(KLON)    ,PEMIS(KLON)           ,PSLRFL(KLON)   ,&
     &PSSFC(KLON)    ,PSSFL(KLON)           ,&
     &PCVL(KLON)     ,PCVH(KLON)            ,PWLMX(KLON)
REAL_B :: PEVAPSNW(KLON)
REAL_B :: PTSDFL(KLON)   ,PROFD(KLON)           ,PROFS(KLON)    ,&
     &PMELT(KLON)    ,PWFSD(KLON)           ,PFWEV(KLON)
REAL_B :: PSNE1(KLON)    ,PTSNE1(KLON)          ,PASNE1(KLON)   ,&
     &PRSNE1(KLON)   ,PTSAE1(KLON,KLEVS)    ,PTIAE1(KLON,KLEVS),&
     &PWLE1(KLON)    ,PWSAE1(KLON,KLEVS)
REAL_B :: PDHTSS(KLON,KLEVSN,KDHVTSS+KDHFTSS)
REAL_B :: PDHTTS(KLON,KLEVS,KDHVTTS+KDHFTTS)
REAL_B :: PDHTIS(KLON,KLEVI,KDHVTIS+KDHFTIS)
REAL_B :: PDHSSS(KLON,KLEVSN,KDHVSSS+KDHFSSS)
REAL_B :: PDHIIS(KLON,KDHVIIS+KDHFIIS)
REAL_B :: PDHWLS(KLON,KLEVS,KDHVWLS+KDHFWLS)

LOGICAL LDSI
LOGICAL LDLAND(KLON),LDSICE(KLON)          ,LDNH(KLON)

!*         0.2    DECLARATION OF LOCAL VARIABLES.
!                 ----------- -- ----- ----------

logical lclice
REAL_B :: ZSN(KLON)      ,ZTSN(KLON)        ,ZASN(KLON)   ,&
     &ZRSN(KLON)     ,ZTSA(KLON,KLEVS)      ,ZTIA(KLON,KLEVS)   ,&
     &ZWL(KLON)      ,ZWSA(KLON,KLEVS)
REAL_B :: ZCFW(KLON,KLEVS),ZRHSW(KLON,KLEVS), ZWSADIF(KLON,KLEVS),&
     &ZSAWGFL(KLON,KLEVS),ZCTSA(KLON,KLEVS)
REAL_B :: ZTSFC(KLON),ZTSFL(KLON)
REAL_B :: ZRSFC(KLON)    ,&
     &ZRSFL(KLON)    ,&
     &ZSSFC(KLON)    ,ZSSFL(KLON)

REAL_B :: ZFWEL1(KLON)   ,ZFWE234(KLON)
REAL_B :: ZGSN(KLON) ,ZMSN(KLON),ZEMSSN(KLON),ZEINTTI(KLON,KTILES)
REAL_B :: ZCDAWZ(KLON,KLEVS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     ------------------------------------------------------------------

!*         1.1   SET UP SOME CONSTANTS, INITIALISE ARRAYS.
!                --- -- ---- -----------------------------

DO JK=1,KLEVS
  ZCDAWZ(KIDIA:KFDIA,JK)=RDAW(JK)
ENDDO
ZFWEL1(KIDIA:KFDIA)=_ZERO_
ZFWE234(KIDIA:KFDIA)=_ZERO_
PROFS(KIDIA:KFDIA)=_ZERO_

! protect against negative precip

zrsfc(kidia:kfdia)=max(_ZERO_,prsfc(kidia:kfdia))
zrsfl(kidia:kfdia)=max(_ZERO_,prsfl(kidia:kfdia))
zssfc(kidia:kfdia)=max(_ZERO_,pssfc(kidia:kfdia))
zssfl(kidia:kfdia)=max(_ZERO_,pssfl(kidia:kfdia))

!     ------------------------------------------------------------------

!*         2.     SNOW CHANGES.
!                 ---- --------

CALL SRFSN(&
  &KIDIA  , KFDIA  , KLON   ,KLEVS , KTILES, &
  &KLEVSN ,KDHVTSS ,KDHFTSS ,KDHVSSS,KDHFSSS, &
  &PTSPHY ,&
  &PSNM1M , PTSNM1M,PASNM1M,PRSNM1M,&
  &PTSAM1M, &
  &PSLRFL ,PSSRFLTI,PFRTI  ,PAHFSTI,PEVAPTI,&
  &ZSSFC  , ZSSFL  ,PEVAPSNW ,&
  &ZSN    , ZTSN   ,ZASN   ,ZRSN   ,ZGSN   ,ZMSN   ,ZEMSSN ,  &
  &PDHTSS , PDHSSS)

!     ------------------------------------------------------------------

!*         3.     SOIL HEAT BUDGET.
!                 ---- ---- -------

!*         3.1     COMPUTE SOIL HEAT CAPACITY.

CALL SRFRCG(&
       &KIDIA  , KFDIA  , KLON   , KLEVS ,&
       &LDLAND , LDSICE ,&
       &PTSAM1M, PCVL   , PCVH   ,&
       &ZCTSA)

!*         3.2     TEMPERATURE CHANGES.

! soil
CALL SRFT(&
       &KIDIA  , KFDIA  , KLON   , KLEVS  , KTILES, &
       &KDHVTTS ,KDHFTTS , &
       &PTSPHY ,&
       &PTSAM1M, PWSAM1M,&
       &PFRTI  , PAHFSTI,PEVAPTI ,&
       &PSLRFL ,PSSRFLTI, ZGSN  , &
       &ZCTSA  , ZTSA   ,PTSDFL ,&
       &LDLAND ,&
       &PDHTTS)
! sea-ice
IF (LDSI) THEN
  CALL SRFI(&
       &KIDIA  , KFDIA  , KLON   , KLEVS , KTILES, &
       &KLEVI  , KDHVTIS,KDHFTIS , &
       &PTSPHY , &
       &PTIAM1M, &
       &PFRTI  , PAHFSTI, PEVAPTI, &
       &PSLRFL ,PSSRFLTI, &
       &ZTIA   , LDSICE , LDNH   , &
       &PDHTIS)
ELSE
  ZTIA(KIDIA:KFDIA,1:KLEVS)=PTIAM1M(KIDIA:KFDIA,1:KLEVS)
  PDHTIS(KIDIA:KFDIA,:,1:4)=_ZERO_
  PDHTIS(KIDIA:KFDIA,:,9:12)=_ZERO_
ENDIF

!     ------------------------------------------------------------------

!*         4.     SOIL WATER BUDGET.
!                 ---- ----- -------

!*         4.1     INTERCEPTION RESERVOIR AND ASSOCIATED RUNOFF CHANGES.

CALL SRFWL(&
      &KIDIA,KFDIA,KLON,KTILES,&
      &KDHVIIS,KDHFIIS,&
      &PTSPHY,&
      &PWLM1M,&
      &PCVL,PCVH,PWLMX,&
      &PFRTI  , PEVAPTI ,ZRSFC,ZRSFL,PEVAPSNW,&
      &ZWL,ZFWEL1,ZTSFC,ZTSFL,ZEINTTI,&
      &LDLAND,&
      &PDHIIS)

!*         4.2  COMPUTATION OF SOIL MOISTURE DIFFUSIVITY AND RIGHT HAND
!                 SIDES

CALL SRFWEXC(&
       &KIDIA,KFDIA,KLON,KLEVS,KTILES,&
       &KDHVWLS,KDHFWLS,&
       &PTSPHY,KTVL,KTVH,PFRTI,PEVAPTI,&
       &PWSAM1M,PTSAM1M,&
       &ZTSFC,ZTSFL,ZMSN,ZEMSSN,ZEINTTI,PEVAPSNW,&
       &PROFS,ZCFW,ZRHSW,&
       &ZSAWGFL,ZFWEL1,ZFWE234,&
       &LDLAND,&
       &PDHWLS)

!*         4.3  SOLUTION OF TRIDIAGONAL SYSTEM OF EQUATIONS

CALL SRFWDIF(KIDIA,KFDIA,KLON,KLEVS,PWSAM1M,ZCFW,ZRHSW,ZCDAWZ,ZWSADIF,LDLAND)

!*         4.4  UPDATE SOIL MOISTURE VALUES

CALL SRFWINC(&
    &KIDIA,KFDIA,KLON,KLEVS,&
    &KDHVWLS,KDHFWLS,&
    &PTSPHY,&
    &PWSAM1M,ZWSADIF,ZSAWGFL,ZCFW,&
    &ZWSA,PWFSD,&
    &LDLAND,&
    &PDHWLS)

!*         4.5     WATER CORRECTIONS.

CALL SRFWNG(&
       &KIDIA,KFDIA,KLON,KLEVS,&
       &KDHVWLS,KDHFWLS,&
       &PTSPHY,&
       &ZWL,PWLMX,ZWSA,&
       &PROFS,PROFD,PWFSD,&
       &LDLAND,&
       &PDHWLS)

!*         4.6     CONTRIBUTION OF BOTTOM DRAINAGE TO TOTAL RUNOFF.

WHERE (LDLAND(KIDIA:KFDIA)) PROFD(KIDIA:KFDIA)=&
  &PROFD(KIDIA:KFDIA)+ZSAWGFL(KIDIA:KFDIA,KLEVS)*PTSPHY/RHOH2O

!     ------------------------------------------------------------------

!*         5.     COMPUTE TENDENCIES (TEND. FOR TSK COMP. IN VDIFF)
!                 ------- ---------- ------------------------------

!*         5.1   TENDENCIES

  PSNE1(KIDIA:KFDIA)   =PSNE1(KIDIA:KFDIA)+&
   &(ZSN(KIDIA:KFDIA)-PSNM1M(KIDIA:KFDIA))/PTSPHY
  PTSNE1(KIDIA:KFDIA)  =PTSNE1(KIDIA:KFDIA)+&
   &(ZTSN(KIDIA:KFDIA)-PTSNM1M(KIDIA:KFDIA))/PTSPHY
  PASNE1(KIDIA:KFDIA)  =PASNE1(KIDIA:KFDIA)+&
   &(ZASN(KIDIA:KFDIA)-PASNM1M(KIDIA:KFDIA))/PTSPHY
  PRSNE1(KIDIA:KFDIA)   =PRSNE1(KIDIA:KFDIA)+&
   &(ZRSN(KIDIA:KFDIA)-PRSNM1M(KIDIA:KFDIA))/PTSPHY
  PTIAE1(KIDIA:KFDIA,:)=PTIAE1(KIDIA:KFDIA,:)+&
   &(ZTIA(KIDIA:KFDIA,:)-PTIAM1M(KIDIA:KFDIA,:))/PTSPHY
! PTSA represents the grid-box average T; the sea-ice fraction
!    has a T representative of the fraction
  DO JK=1,KLEVS
    PTSAE1(KIDIA:KFDIA,JK)=PTSAE1(KIDIA:KFDIA,JK)+&
     &(PFRTI(KIDIA:KFDIA,2)*&
     &(ZTIA(KIDIA:KFDIA,JK)-PTIAM1M(KIDIA:KFDIA,JK))+&
     &(_ONE_-PFRTI(KIDIA:KFDIA,1)-PFRTI(KIDIA:KFDIA,2))*&
     &(ZTSA(KIDIA:KFDIA,JK)-PTSAM1M(KIDIA:KFDIA,JK)))/PTSPHY
  ENDDO
  PWLE1(KIDIA:KFDIA)   =PWLE1(KIDIA:KFDIA)+&
   &(ZWL(KIDIA:KFDIA)-PWLM1M(KIDIA:KFDIA))/PTSPHY
  PWSAE1(KIDIA:KFDIA,:)=PWSAE1(KIDIA:KFDIA,:)+&
   &(ZWSA(KIDIA:KFDIA,:)-PWSAM1M(KIDIA:KFDIA,:))/PTSPHY

!*         5.2  DIAGNOSTICS

  PFWEV(KIDIA:KFDIA) =ZFWEL1(KIDIA:KFDIA)+ZFWE234(KIDIA:KFDIA)
  PROFS(KIDIA:KFDIA) =PROFS(KIDIA:KFDIA)/PTSPHY
  PROFD(KIDIA:KFDIA) =PROFD(KIDIA:KFDIA)/PTSPHY
  PTSDFL(KIDIA:KFDIA)=-PTSDFL(KIDIA:KFDIA)
  PMELT(KIDIA:KFDIA) =ZMSN(KIDIA:KFDIA)/RHOH2O

  RETURN
  END SUBROUTINE SRFMAIN
