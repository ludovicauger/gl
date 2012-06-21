SUBROUTINE CUDTDQN &
 & (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KTOPM2,   KTYPE,    LDLAND,   LDCUM,    PTSPHY,&
 & PAPH,     PTEN,     PLGLAC,   PLUDE,&
 & PMFUS,    PMFDS,    PMFUQ,    PMFDQ,&
 & PMFUL,    PDMFUP,   PDMFDP,   PDPMEL,&
 & PTENT,    PTENQ,    PENTH )  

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!       96-09-20       : changed so can be used with diagnost
!                        cloud scheme      D.GREGORY
!       99-06-04       : Optimisation      D.SALMOND   

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RCPD     ,RLVTT    ,RLSTT    ,RLMLT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOEPHY   , ONLY : LEPCLD
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KTOPM2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE(KLON) 
LOGICAL                          :: LDLAND(KLON) ! Argument NOT used
LOGICAL           ,INTENT(INOUT) :: LDCUM(KLON) 
REAL(KIND=JPRB)                  :: PTSPHY ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLGLAC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLUDE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFUS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFDS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFUQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFDQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFUL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDMFUP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDMFDP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPMEL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PENTH(KLON,KLEV) 
INTEGER(KIND=JPIM) :: JK, JL

REAL(KIND=JPRB) :: ZALV, ZDQDT, ZDTDT, ZOEALFA, ZTARG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttre.h"

!----------------------------------------------------------------------

!*    1.0          INCREMENTATION OF T AND Q TENDENCIES
!                  ------------------------------------

IF (LHOOK) CALL DR_HOOK('CUDTDQN',0,ZHOOK_HANDLE)
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PENTH(JL,JK)=0.0_JPRB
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
      plude(jl,jk)=0.0_JPRB
    ENDDO
  ENDDO
ENDIF

DO JK=KTOPM2,KLEV

  IF (LPHYLIN) THEN

    IF(JK < KLEV) THEN
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          ZTARG=PTEN(JL,JK)
          ZOEALFA=0.5_JPRB*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.0_JPRB)
          ZALV=ZOEALFA*RLVTT+(1.0_JPRB-ZOEALFA)*RLSTT
          ZDTDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))/RCPD*&
           & (PMFUS(JL,JK+1)-PMFUS(JL,JK)+&
           & PMFDS(JL,JK+1)-PMFDS(JL,JK)&
           & +RLMLT*PLGLAC(JL,JK)&
           & -RLMLT*PDPMEL(JL,JK)&
           & -ZALV*(PMFUL(JL,JK+1)-PMFUL(JL,JK)-&
           & PLUDE(JL,JK)-&
           & (PDMFUP(JL,JK)+PDMFDP(JL,JK))))  

! increment of dry static energy
          PENTH(JL,JK)= ZDTDT*RCPD

          PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT
          ZDQDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*&
           & (PMFUQ(JL,JK+1)-PMFUQ(JL,JK)+&
           & PMFDQ(JL,JK+1)-PMFDQ(JL,JK)+&
           & PMFUL(JL,JK+1)-PMFUL(JL,JK)-&
           & PLUDE(JL,JK)-&
           & (PDMFUP(JL,JK)+PDMFDP(JL,JK)))  
          PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT
        ENDIF
      ENDDO

    ELSE
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          ZTARG=PTEN(JL,JK)
          ZOEALFA=0.5_JPRB*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.0_JPRB)
          ZALV=ZOEALFA*RLVTT+(1.0_JPRB-ZOEALFA)*RLSTT
          ZDTDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))/RCPD*&
           & (PMFUS(JL,JK)+PMFDS(JL,JK)+RLMLT*PDPMEL(JL,JK)-ZALV*&
           & (PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))  
          PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT

! increment of dry static energy
          PENTH(JL,JK)= ZDTDT*RCPD

          ZDQDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*&
           & (PMFUQ(JL,JK)+PMFDQ(JL,JK)+&
           & (PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))  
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
           & (PMFUS(JL,JK+1)-PMFUS(JL,JK)+&
           & PMFDS(JL,JK+1)-PMFDS(JL,JK)&
           & +RLMLT*PLGLAC(JL,JK)&
           & -RLMLT*PDPMEL(JL,JK)&
           & -ZALV*(PMFUL(JL,JK+1)-PMFUL(JL,JK)-&
           & PLUDE(JL,JK)-&
           & (PDMFUP(JL,JK)+PDMFDP(JL,JK))))  

! increment of dry static energy
          PENTH(JL,JK)= ZDTDT*RCPD

          PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT
          ZDQDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*&
           & (PMFUQ(JL,JK+1)-PMFUQ(JL,JK)+&
           & PMFDQ(JL,JK+1)-PMFDQ(JL,JK)+&
           & PMFUL(JL,JK+1)-PMFUL(JL,JK)-&
           & PLUDE(JL,JK)-&
           & (PDMFUP(JL,JK)+PDMFDP(JL,JK)))  
          PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT
        ENDIF
      ENDDO

    ELSE
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          ZALV=FOELHMCU(PTEN(JL,JK))
          ZDTDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))/RCPD*&
           & (PMFUS(JL,JK)+PMFDS(JL,JK)+RLMLT*PDPMEL(JL,JK)-ZALV*&
           & (PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))  
          PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT

! increment of dry static energy
          PENTH(JL,JK)= ZDTDT*RCPD

          ZDQDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*&
           & (PMFUQ(JL,JK)+PMFDQ(JL,JK)+&
           & (PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))  
          PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT
        ENDIF
      ENDDO
    ENDIF

  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK('CUDTDQN',1,ZHOOK_HANDLE)
END SUBROUTINE CUDTDQN
