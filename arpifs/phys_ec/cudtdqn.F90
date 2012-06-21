SUBROUTINE CUDTDQN &
  &(  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
  &,  KTOPM2,   KTYPE,    LDLAND,   LDCUM,    PTSPHY    &
  &,  PAPH,     PTEN,     PLGLAC,   PLUDE &
  &,  PMFUS,    PMFDS,    PMFUQ,    PMFDQ &
  &,  PMFUL,    PDMFUP,   PDMFDP,   PDPMEL &
  &,  PTENT,    PTENQ,    PENTH )


!**** *CUDTDQ* - UPDATES T AND Q TENDENCIES, PRECIPITATION RATES
!                DOES GLOBAL DIAGNOSTICS

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!**   INTERFACE.
!     ----------

!          *CUDTDQ* IS CALLED FROM *CUMASTR*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (LOGICAL): 

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    INPUT PARAMETERS (REAL):

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                       S
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS            PA
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PLGLAC*       FLUX OF FROZEN CLOUDWATER IN UPDRAFTS         KG/(M2*S) 
!    *PLUDE*        DETRAINED LIQUID WATER                        KG/(M3*S)
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS          J/(M2*S)
!    *PMFDS*        FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS        J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS            KG/(M2*S)
!    *PMFDQ*        FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS          KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS              KG/(M2*S)
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS        KG/(M2*S)
!    *PDMFDP*       FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS      KG/(M2*S)
!    *PDPMEL*       CHANGE IN PRECIP.-FLUXES DUE TO MELTING       KG/(M2*S)

!    UPDATED PARAMETERS (REAL):

!    *PTENT*        TEMPERATURE TENDENCY                           K/S
!    *PTENQ*        MOISTURE TENDENCY                             KG/(KG S)

!    OUTPUT PARAMETERS (REAL):

!    *PENTH*        INCREMENT OF DRY STATIC ENERGY                 J/(KG*S) 

!----------------------------------------------------------------------

!               MODIFICATIONS

!       96-09-20       : changed so can be used with diagnost
!                        cloud scheme      D.GREGORY
!       99-06-04       : Optimisation      D.SALMOND   

!----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RCPD     ,RLVTT    ,RLSTT    ,RLMLT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R
USE YOEPHY   , ONLY : LEPCLD
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA
INTEGER_M :: KTOPM2

!     DUMMY REAL SCALARS
REAL_B :: PTSPHY




LOGICAL  LLO1,LLO2,LLO3

REAL_B ::     PTENT(KLON,KLEV),       PTENQ(KLON,KLEV),&
         &PTEN(KLON,KLEV),        PLGLAC(KLON,KLEV), &
         &PAPH(KLON,KLEV+1)
REAL_B ::     PMFUS(KLON,KLEV),       PMFDS(KLON,KLEV),&
         &PMFUQ(KLON,KLEV),       PMFDQ(KLON,KLEV),&
         &PMFUL(KLON,KLEV),       PLUDE(KLON,KLEV),&
         &PENTH(KLON,KLEV),&
         &PDMFUP(KLON,KLEV),      PDMFDP(KLON,KLEV),&
         &PDPMEL(KLON,KLEV)        
LOGICAL  LDLAND(KLON),           LDCUM(KLON)
INTEGER_M ::  KTYPE(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZALV, ZDQDT, ZDTDT, ZOEALFA, ZTARG


#include "fcttre.h"

!----------------------------------------------------------------------


!*    1.0          INCREMENTATION OF T AND Q TENDENCIES
!                  ------------------------------------


DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PENTH(JL,JK)=_ZERO_
  ENDDO
ENDDO

!         MASS-FLUX APPROACH SWITCHED ON FOR DEEP CONVECTION ONLY
!         IN THE TANGENT-LINEAR AND ADJOINT VERSIONS

do jl=kidia,kfdia
  if (ktype(jl) /= 1.and.lphylin) ldcum(jl)=.false.
enddo

! zero detrained liquid water if diagnostic cloud scheme to be used

! this means that detrained liquid water will be evaporated in the 
! cloud environment and not fed directly into a cloud liquid water 
! variable

if (.not.lepcld.or.lphylin) then
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      plude(jl,jk)=_ZERO_
    ENDDO
  ENDDO
end if

DO JK=KTOPM2,KLEV

 IF (LPHYLIN) THEN

  IF(JK < KLEV) THEN
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        ZTARG=PTEN(JL,JK)
        ZOEALFA=_HALF_*(TANH(RLPAL1*(ZTARG-RLPTRC))+_ONE_)
        ZALV=ZOEALFA*RLVTT+(_ONE_-ZOEALFA)*RLSTT
        ZDTDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))/RCPD*&
         &(PMFUS(JL,JK+1)-PMFUS(JL,JK)+&
         &PMFDS(JL,JK+1)-PMFDS(JL,JK)&
         &+RLMLT*PLGLAC(JL,JK)&
         &-RLMLT*PDPMEL(JL,JK)&
         &-ZALV*(PMFUL(JL,JK+1)-PMFUL(JL,JK)-&
         &PLUDE(JL,JK)-&
         &(PDMFUP(JL,JK)+PDMFDP(JL,JK))))

! increment of dry static energy
        PENTH(JL,JK)= ZDTDT*RCPD

        PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT
        ZDQDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*&
         &(PMFUQ(JL,JK+1)-PMFUQ(JL,JK)+&
         &PMFDQ(JL,JK+1)-PMFDQ(JL,JK)+&
         &PMFUL(JL,JK+1)-PMFUL(JL,JK)-&
         &PLUDE(JL,JK)-&
         &(PDMFUP(JL,JK)+PDMFDP(JL,JK)))
        PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT
      ENDIF
    ENDDO

  ELSE
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        ZTARG=PTEN(JL,JK)
        ZOEALFA=_HALF_*(TANH(RLPAL1*(ZTARG-RLPTRC))+_ONE_)
        ZALV=ZOEALFA*RLVTT+(_ONE_-ZOEALFA)*RLSTT
        ZDTDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))/RCPD*&
         &(PMFUS(JL,JK)+PMFDS(JL,JK)+RLMLT*PDPMEL(JL,JK)-ZALV*&
         &(PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))
        PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT

! increment of dry static energy
        PENTH(JL,JK)= ZDTDT*RCPD

        ZDQDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*&
         &(PMFUQ(JL,JK)+PMFDQ(JL,JK)+&
         &(PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))
        PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT
      ENDIF
    ENDDO
  ENDIF

 ELSE

  IF(JK < KLEV) THEN
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        ZALV=FOELHMCU(PTEN(JL,JK))
        ZDTDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))/RCPD*&
         &(PMFUS(JL,JK+1)-PMFUS(JL,JK)+&
         &PMFDS(JL,JK+1)-PMFDS(JL,JK)&
         &+RLMLT*PLGLAC(JL,JK)&
         &-RLMLT*PDPMEL(JL,JK)&
         &-ZALV*(PMFUL(JL,JK+1)-PMFUL(JL,JK)-&
         &PLUDE(JL,JK)-&
         &(PDMFUP(JL,JK)+PDMFDP(JL,JK))))

! increment of dry static energy
        PENTH(JL,JK)= ZDTDT*RCPD

        PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT
        ZDQDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*&
         &(PMFUQ(JL,JK+1)-PMFUQ(JL,JK)+&
         &PMFDQ(JL,JK+1)-PMFDQ(JL,JK)+&
         &PMFUL(JL,JK+1)-PMFUL(JL,JK)-&
         &PLUDE(JL,JK)-&
         &(PDMFUP(JL,JK)+PDMFDP(JL,JK)))
        PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT
      ENDIF
    ENDDO

  ELSE
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        ZALV=FOELHMCU(PTEN(JL,JK))
        ZDTDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))/RCPD*&
         &(PMFUS(JL,JK)+PMFDS(JL,JK)+RLMLT*PDPMEL(JL,JK)-ZALV*&
         &(PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))
        PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT

! increment of dry static energy
        PENTH(JL,JK)= ZDTDT*RCPD

        ZDQDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*&
         &(PMFUQ(JL,JK)+PMFDQ(JL,JK)+&
         &(PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))
        PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT
      ENDIF
    ENDDO
  ENDIF

 ENDIF

ENDDO

RETURN
END SUBROUTINE CUDTDQN
