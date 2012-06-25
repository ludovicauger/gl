SUBROUTINE CUDTDQN2AD &
 & (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KTOPM2,   KCTOP,    KDTOP,&
 & LDRAIN1D, LDCUM,    LDDRAF,   PTSPHY,&
 & PAPH5,    PGEOH5,   PGEO5,&
 & PTEN5,    PTENH5,   PQEN5,    PQENH5,    PQSEN5,&
 & PLGLAC5,  PLUDE5,   PMFU5,    PMFD5,&
 & PMFUS5,   PMFDS5,   PMFUQ5,   PMFDQ5,&
 & PMFUL5,   PDMFUP5,  PDMFDP5,  PDPMEL5,&
 & PTENT5,   PTENQ5,   PENTH5,&
 & PAPH,     PGEOH,    PGEO,&
 & PTEN,     PTENH,    PQEN,     PQENH,     PQSEN,&
 & PLGLAC,   PLUDE,    PMFU,     PMFD,&
 & PMFUS,    PMFDS,    PMFUQ,    PMFDQ,&
 & PMFUL,    PDMFUP,   PDMFDP,   PDPMEL,&
 & PTENT,    PTENQ,    PENTH )  

!**** *CUDTDQN2AD* - UPDATES T AND Q TENDENCIES, PRECIPITATION RATES
!                   DOES GLOBAL DIAGNOSTICS
!                   (Adjoint)

!          J.F. MAHFOUF      E.C.M.W.F      05/12/96

!          Adapted from

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!**   INTERFACE.
!     ----------

!          *CUDTDQN2AD* IS CALLED FROM *CUMASTRNAD*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KCTOP*        CLOUD TOP LEVEL
!    *KDTOP*        TOP LEVEL OF DOWNDRAFTS

!    INPUT PARAMETERS (LOGICAL): 

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDDRAF*       FLAG: .TRUE. FOR DOWNDRAFT LEVEL

!    INPUT PARAMETERS (REAL):

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                       S
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS         (Trajectory)  
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                 (Trajectory)
!    *PGEO5*        GEOPOTENTIAL ON FULL LEVELS                 (Trajectory) 
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)   (Trajectory)  
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)(Trajectory) 
!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS       (Trajectory)  
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    (Trajectory)  
!    *PQSEN5*       SATURATION ENV. SPEC. HUMIDITY (T+1)        (Trajectory) 
!    *PLGLAC5*      FLUX OF FROZEN CLOUDWATER IN UPDRAFTS       (Trajectory) 
!    *PLUDE5*       DETRAINED LIQUID WATER                      (Trajectory) 
!    *PMFU5*        MASSFLUX UPDRAFTS                           (Trajectory) 
!    *PMFD5*        MASSFLUX DOWNDRAFTS                         (Trajectory) 
!    *PMFUS5*       FLUX OF DRY STATIC ENERGY IN UPDRAFTS       (Trajectory) 
!    *PMFDS5*       FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS     (Trajectory) 
!    *PMFUQ5*       FLUX OF SPEC. HUMIDITY IN UPDRAFTS          (Trajectory) 
!    *PMFDQ5*       FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS        (Trajectory) 
!    *PMFUL5*       FLUX OF LIQUID WATER IN UPDRAFTS            (Trajectory) 
!    *PDMFUP5*      FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS      (Trajectory) 
!    *PDMFDP5*      FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS    (Trajectory) 
!    *PDPMEL5*      CHANGE IN PRECIP.-FLUXES DUE TO MELTING     (Trajectory) 

!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS            PA
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PGEO*         GEOPOTENTIAL ON FULL LEVELS                   M2/S2
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS           K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS      KG/KG
!    *PQSEN*        SATURATION ENV. SPEC. HUMIDITY (T+1)          KG/KG
!    *PLGLAC*       FLUX OF FROZEN CLOUDWATER IN UPDRAFTS         KG/(M2*S) 
!    *PLUDE*        DETRAINED LIQUID WATER                        KG/(M3*S)
!    *PMFU*         MASSFLUX UPDRAFTS                             KG/(M2*S)
!    *PMFD*         MASSFLUX DOWNDRAFTS                           KG/(M2*S)
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS          J/(M2*S)
!    *PMFDS*        FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS        J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS            KG/(M2*S)
!    *PMFDQ*        FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS          KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS              KG/(M2*S)
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS        KG/(M2*S)
!    *PDMFDP*       FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS      KG/(M2*S)
!    *PDPMEL*       CHANGE IN PRECIP.-FLUXES DUE TO MELTING       KG/(M2*S)

!    UPDATED PARAMETERS (REAL):

!    *PTENT5*       TEMPERATURE TENDENCY                        (Trajectory)
!    *PTENQ5*       MOISTURE TENDENCY                           (Trajectory)

!    *PTENT*        TEMPERATURE TENDENCY                           K/S
!    *PTENQ*        MOISTURE TENDENCY                             KG/(KG S)

!    OUTPUT PARAMETERS (REAL):

!    *PENTH5*       INCREMENT OF DRY STATIC ENERGY              (Trajectory)

!    *PENTH*        INCREMENT OF DRY STATIC ENERGY                 J/(KG*S) 

!----------------------------------------------------------------------

!               MODIFICATIONS

!        M.Hamrud     01-Oct-2003 CY28 Cleaning

!        D.Gregory    1996-09-20  Changed so can be used with diagnostic 
!                                 cloud scheme 

!        P. Lopez     2002-08-13  Full adjoint version 
!        P. Lopez     11-01-2007  Removed LPHYLIN switch
!        P. Lopez     22-10-2007  Implicit option added
!        A. Geer      01-10-2008  LDRAIN1D name change to reflect usage

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RCPD     ,RLVTT    ,RLSTT    ,RLMLT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOEPHY   , ONLY : LEPCLD
USE YOEPHLI  , ONLY : RLPTRC   ,RLPAL1
USE YOPHNC   , ONLY : LENCLD2
USE YOECUMF2 , ONLY : RMFSOLTQ2

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KTOPM2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCTOP(KLON)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDTOP(KLON) 
LOGICAL           ,INTENT(IN)    :: LDRAIN1D
LOGICAL           ,INTENT(IN)    :: LDCUM(KLON) 
LOGICAL           ,INTENT(IN)    :: LDDRAF(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSPHY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO5(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH5(KLON,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQEN5(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENH5(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQENH5(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSEN5(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLGLAC5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLUDE5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFUS5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFDS5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFUQ5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFDQ5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFUL5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDMFUP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDMFDP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPMEL5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENT5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENQ5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PENTH5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEO(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOH(KLON,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQEN(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENH(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQENH(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQSEN(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLGLAC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLUDE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFDS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFDQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDMFUP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDMFDP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDPMEL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PENTH(KLON,KLEV) 

INTEGER(KIND=JPIM) :: JK, JL, IK

REAL(KIND=JPRB) :: ZALV5(KLON,KLEV)
REAL(KIND=JPRB) :: ZMFUS5(KLON,KLEV), ZMFUQ5(KLON,KLEV),&
                 & ZMFDS5(KLON,KLEV), ZMFDQ5(KLON,KLEV)
REAL(KIND=JPRB) :: ZMFUS15(KLON,KLEV)
REAL(KIND=JPRB) :: ZS5(KLON,KLEV), ZQ5(KLON,KLEV)
REAL(KIND=JPRB) :: ZGS5(KLON,KLEV), ZGQ5(KLON,KLEV), ZGH5(KLON,KLEV)

REAL(KIND=JPRB) :: ZMFUS (KLON,KLEV), ZMFUQ (KLON,KLEV),&
                 & ZMFDS (KLON,KLEV), ZMFDQ (KLON,KLEV)

REAL(KIND=JPRB) :: ZALV, ZOEALFA, ZTARG, ZFACT1, ZFACT2, ZFACT3
REAL(KIND=JPRB) :: ZZP5, ZOEALFA5, ZTARG5, ZGDPCP
REAL(KIND=JPRB) :: ZGLMDP, ZGLVDP, ZRCPD, ZGLVDP5, ZDELP5
REAL(KIND=JPRB) :: ZZP , ZS, ZQ, ZGS, ZGQ, ZGH, ZDELP
REAL(KIND=JPRB) :: ZTSPHY, ZIMP

LOGICAL :: LLTEST

!       ALLOCATABLE ARAYS
REAL(KIND=JPRB),   DIMENSION(:,:), ALLOCATABLE :: ZDTDT5, ZDQDT5, ZGDP5
REAL(KIND=JPRB),   DIMENSION(:,:), ALLOCATABLE :: ZDTDT15, ZDQDT15
REAL(KIND=JPRB),   DIMENSION(:,:), ALLOCATABLE :: ZDTDT , ZDQDT , ZGDP
REAL(KIND=JPRB),   DIMENSION(:,:), ALLOCATABLE :: ZB5,    ZR15,   ZR25
REAL(KIND=JPRB),   DIMENSION(:,:), ALLOCATABLE :: ZB ,    ZR1 ,   ZR2
LOGICAL,           DIMENSION(:,:), ALLOCATABLE :: LLCUMBAS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cubidiag.intfb.h"
#include "cubidiagad.intfb.h"
!----------------------------------------------------------------------

!*    1.0          INCREMENTATION OF T AND Q TENDENCIES
!                  ------------------------------------

IF (LHOOK) CALL DR_HOOK('CUDTDQN2AD',0,ZHOOK_HANDLE)

ZIMP=1.0_JPRB-RMFSOLTQ2
ZTSPHY=1.0_JPRB/PTSPHY
ZRCPD=1.0_JPRB/RCPD

ALLOCATE(ZDTDT5(KLON,KLEV))
ALLOCATE(ZDQDT5(KLON,KLEV))
ALLOCATE(ZDTDT15(KLON,KLEV))
ALLOCATE(ZDQDT15(KLON,KLEV))
ALLOCATE(ZGDP5(KLON,KLEV))

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PENTH5(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

! zero detrained liquid water if diagnostic cloud scheme to be used

! this means that detrained liquid water will be evaporated in the 
! cloud environment and not fed directly into a cloud liquid water 
! variable

LLTEST = .NOT.LENCLD2.AND..NOT.LDRAIN1D

IF (LLTEST) THEN
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PLUDE5(JL,JK)=0.0_JPRB
    ENDDO
  ENDDO
ENDIF

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL)) THEN
      ZDELP5=1.0_JPRB/(PAPH5(JL,JK+1)-PAPH5(JL,JK))
      ZGDP5(JL,JK)= RG*ZDELP5
      ZMFUS5(JL,JK)=PMFUS5(JL,JK)
      ZMFDS5(JL,JK)=PMFDS5(JL,JK)
      ZMFUQ5(JL,JK)=PMFUQ5(JL,JK)
      ZMFDQ5(JL,JK)=PMFDQ5(JL,JK)
    ENDIF
  ENDDO
ENDDO

!------------------------------------------------------------------------------

IF (RMFSOLTQ2 > 0.0_JPRB) THEN

!*    2.0          RECOMPUTE CONVECTIVE FLUXES IF IMPLICIT

    DO JK=KTOPM2,KLEV
      IK=JK-1
!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL) .AND. JK >= KCTOP(JL)-1) THEN
! Compute interpolating coefficients ZGS and ZGQ for half-level values
          ZFACT2=1.0_JPRB/PQSEN5(JL,JK)
          ZGQ5(JL,JK)=(PQENH5(JL,JK)-PQEN5(JL,IK))*ZFACT2
          ZGH5(JL,JK) =RCPD*PTEN5(JL,JK)+PGEO5(JL,JK)
          ZFACT3=1.0_JPRB/ZGH5(JL,JK)
          ZGS5(JL,JK)=(RCPD*(PTENH5(JL,JK)-PTEN5(JL,IK))&
                   & + PGEOH5(JL,JK)-PGEO5(JL,IK))*ZFACT3

! Half-level environmental values for S and Q
          ZS5(JL,JK) =RCPD*(ZIMP*PTEN5(JL,IK)+ZGS5(JL,JK)*PTEN5(JL,JK))&
                   & +PGEO5(JL,IK)+ZGS5(JL,JK)*PGEO5(JL,JK)
          ZQ5(JL,JK) =ZIMP*PQEN5(JL,IK)+ZGQ5(JL,JK)*PQSEN5(JL,JK)

          ZMFUS5(JL,JK)=PMFUS5(JL,JK)-PMFU5(JL,JK)*ZS5(JL,JK)
          ZMFUQ5(JL,JK)=PMFUQ5(JL,JK)-PMFU5(JL,JK)*ZQ5(JL,JK)

          IF(LDDRAF(JL) .AND. JK >= KDTOP(JL)) THEN
            ZMFDS5(JL,JK)=PMFDS5(JL,JK)-PMFD5(JL,JK)*ZS5(JL,JK)
            ZMFDQ5(JL,JK)=PMFDQ5(JL,JK)-PMFD5(JL,JK)*ZQ5(JL,JK)
          ENDIF
        ENDIF
      ENDDO
    ENDDO

ENDIF

!*    3.0          COMPUTE TENDENCIES
!                  ------------------

DO JK=KTOPM2,KLEV

  IF(JK < KLEV) THEN
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        ZTARG5=PTEN5(JL,JK)
        ZOEALFA5=0.545_JPRB*(TANH(0.17_JPRB*(ZTARG5-RLPTRC))+1.0_JPRB)
        ZALV5(JL,JK)=ZOEALFA5*RLVTT+(1.0_JPRB-ZOEALFA5)*RLSTT

        ZFACT1=1.0_JPRB/(PAPH5(JL,JK+1)-PAPH5(JL,JK))
        ZGDPCP=ZGDP5(JL,JK)*ZRCPD
        ZGLMDP=ZGDPCP*RLMLT
        ZGLVDP5=ZGDPCP*ZALV5(JL,JK)

        ZDTDT5(JL,JK)=ZGDPCP &
         & *(ZMFUS5(JL,JK+1)-ZMFUS5(JL,JK)&
         & + ZMFDS5(JL,JK+1)-ZMFDS5(JL,JK))&
         & +ZGLMDP*(PLGLAC5(JL,JK)-PDPMEL5(JL,JK))&
         & -ZGLVDP5*(PMFUL5(JL,JK+1)-PMFUL5(JL,JK)&
         & -PLUDE5(JL,JK)&
         & -(PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))  
! Store trajectory for adjoint
        ZDTDT15(JL,JK)=ZDTDT5(JL,JK)

        ZDQDT5(JL,JK)=ZGDP5(JL,JK)&
         & *(ZMFUQ5(JL,JK+1)-ZMFUQ5(JL,JK)&
         & + ZMFDQ5(JL,JK+1)-ZMFDQ5(JL,JK)&
         & + PMFUL5(JL,JK+1)-PMFUL5(JL,JK)&
         & - PLUDE5(JL,JK)&
         & -(PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))  
! Store trajectory for adjoint
        ZDQDT15(JL,JK)=ZDQDT5(JL,JK)
      ENDIF
    ENDDO

  ELSE
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        ZTARG5=PTEN5(JL,JK)
        ZOEALFA5=0.545_JPRB*(TANH(0.17_JPRB*(ZTARG5-RLPTRC))+1.0_JPRB)
        ZALV5(JL,JK)=ZOEALFA5*RLVTT+(1.0_JPRB-ZOEALFA5)*RLSTT

        ZFACT1=1.0_JPRB/(PAPH5(JL,JK+1)-PAPH5(JL,JK))
        ZGDPCP=ZGDP5(JL,JK)*ZRCPD
        ZGLMDP=ZGDPCP*RLMLT
        ZGLVDP5=ZGDPCP*ZALV5(JL,JK)

        ZDTDT5(JL,JK)=-ZGDPCP*(ZMFUS5(JL,JK)+ZMFDS5(JL,JK))&
              & -ZGLMDP*PDPMEL5(JL,JK) &
              & +ZGLVDP5*(PMFUL5(JL,JK)+PDMFUP5(JL,JK)+PDMFDP5(JL,JK))  
! Store trajectory for adjoint
        ZDTDT15(JL,JK)=ZDTDT5(JL,JK)

        ZDQDT5(JL,JK)=-ZGDP5(JL,JK)*&
         & (ZMFUQ5(JL,JK)+ZMFDQ5(JL,JK)+&
         & (PMFUL5(JL,JK)+PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))  
! Store trajectory for adjoint
        ZDQDT15(JL,JK)=ZDQDT5(JL,JK)
      ENDIF
    ENDDO
  ENDIF

ENDDO

IF (RMFSOLTQ2 == 0.0_JPRB) THEN

!*    3.1          UPDATE TENDENCIES
!                  -----------------

   DO JK=KTOPM2,KLEV
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          PTENT5(JL,JK)=PTENT5(JL,JK)+ZDTDT5(JL,JK)
          PTENQ5(JL,JK)=PTENQ5(JL,JK)+ZDQDT5(JL,JK)
          PENTH5(JL,JK)=ZDTDT5(JL,JK)*RCPD
        ENDIF
      ENDDO
   ENDDO

ELSE
!----------------------------------------------------------------------

!*    3.2          IMPLICIT SOLUTION
!                  -----------------

! Fill bi-diagonal Matrix vectors A=k-1, B=k, C=k+1; reuse ZMFUS=A
! ZDTDT and ZDQDT correspond to the RHS ("constants") of the equation
! The solution is in ZR1 and ZR2

   ALLOCATE(ZB5(KLON,KLEV))
   ALLOCATE(ZR15(KLON,KLEV))
   ALLOCATE(ZR25(KLON,KLEV))
   ALLOCATE(LLCUMBAS(KLON,KLEV))

   LLCUMBAS(:,:)=.FALSE.
   ZB5(:,:)=1.0_JPRB
   ZMFUS15(:,:)=0.0_JPRB

! Fill vectors A, B and RHS

   DO JK=KTOPM2,KLEV
      IK=JK+1
      DO JL=KIDIA,KFDIA
        LLCUMBAS(JL,JK)=LDCUM(JL) .AND. JK >= KCTOP(JL)-1
        IF(LLCUMBAS(JL,JK)) THEN
          ZZP5=RMFSOLTQ2*ZGDP5(JL,JK)*PTSPHY
          ZMFUS15(JL,JK)=-ZZP5*(PMFU5(JL,JK)+PMFD5(JL,JK))
          ZDTDT5(JL,JK) = ZDTDT5(JL,JK)*PTSPHY + PTEN5(JL,JK)
          ZDQDT5(JL,JK) = ZDQDT5(JL,JK)*PTSPHY + PQEN5(JL,JK)
          IF(JK < KLEV) THEN
            ZB5(JL,JK)=1.0_JPRB+ZZP5*(PMFU5(JL,IK)+PMFD5(JL,IK))
          ELSE
            ZB5(JL,JK)=1.0_JPRB
          ENDIF
        ENDIF
      ENDDO
   ENDDO

   CALL CUBIDIAG &
      &( KIDIA,    KFDIA,   KLON,   KLEV, &
      &  KCTOP,    LLCUMBAS, &
      &  ZMFUS15,  ZB5,    ZDTDT5,  ZR15 )

   CALL CUBIDIAG &
      &( KIDIA,    KFDIA,   KLON,   KLEV, &
      &  KCTOP,    LLCUMBAS, &
      &  ZMFUS15,  ZB5,    ZDQDT5,  ZR25 )

! Compute final tendencies

   DO JK=KTOPM2,KLEV
      DO JL=KIDIA,KFDIA
        IF(LLCUMBAS(JL,JK)) THEN
          PTENT5(JL,JK)=PTENT5(JL,JK)+(ZR15(JL,JK)-PTEN5(JL,JK))*ZTSPHY
          PTENQ5(JL,JK)=PTENQ5(JL,JK)+(ZR25(JL,JK)-PQEN5(JL,JK))*ZTSPHY
          PENTH5(JL,JK)=(ZR15(JL,JK)-PTEN5(JL,JK))*ZTSPHY
        ENDIF
      ENDDO
   ENDDO

!----------------------------------------------------------------------
ENDIF

! -----------------------------------------------------------
! -----------------------------------------------------------

! *****               ADJOINT CALCULATIONS             ******

! -----------------------------------------------------------
! -----------------------------------------------------------

!*         0.     INITIALIZATIONS
!                 ---------------

! -----------------------------------------------------------

ALLOCATE(ZDTDT(KLON,KLEV))
ALLOCATE(ZDQDT(KLON,KLEV))
ALLOCATE(ZGDP(KLON,KLEV))

ZDTDT(:,:)=0.0_JPRB
ZDQDT(:,:)=0.0_JPRB
ZGDP (:,:)=0.0_JPRB
ZMFUS(:,:)=0.0_JPRB
ZMFUQ(:,:)=0.0_JPRB
ZMFDS(:,:)=0.0_JPRB
ZMFDQ(:,:)=0.0_JPRB

IF (RMFSOLTQ2 == 0.0_JPRB) THEN

!*    3.1          UPDATE TENDENCIES
!                  -----------------

   DO JK=KLEV,KTOPM2,-1
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          ZDTDT(JL,JK)=ZDTDT(JL,JK)+PENTH(JL,JK)*RCPD
          PENTH(JL,JK)=0.0_JPRB
          ZDQDT(JL,JK)=ZDQDT(JL,JK)+PTENQ(JL,JK)
          ZDTDT(JL,JK)=ZDTDT(JL,JK)+PTENT(JL,JK)
        ENDIF
      ENDDO
   ENDDO

ELSE
!----------------------------------------------------------------------

!*    3.2          IMPLICIT SOLUTION
!                  -----------------

! Fill bi-diagonal Matrix vectors A=k-1, B=k, C=k+1; reuse ZMFUS=A
! ZDTDT and ZDQDT correspond to the RHS ("constants") of the equation
! The solution is in ZR1 and ZR2

   ALLOCATE(ZB(KLON,KLEV))
   ALLOCATE(ZR1(KLON,KLEV))
   ALLOCATE(ZR2(KLON,KLEV))

   ZR1(:,:)=0.0_JPRB
   ZR2(:,:)=0.0_JPRB
   ZB (:,:)=0.0_JPRB

! Compute final tendencies
  
   DO JK=KLEV,KTOPM2,-1
      DO JL=KIDIA,KFDIA
        IF (LLCUMBAS(JL,JK)) THEN
          ZR1(JL,JK)  = ZR1(JL,JK) + PENTH(JL,JK)*ZTSPHY
          PTEN(JL,JK) = PTEN(JL,JK)- PENTH(JL,JK)*ZTSPHY
          PENTH(JL,JK)=0.0_JPRB
         
          ZR2(JL,JK)  = ZR2(JL,JK)  + PTENQ(JL,JK)*ZTSPHY
          PQEN(JL,JK) = PQEN(JL,JK) - PTENQ(JL,JK)*ZTSPHY

          ZR1(JL,JK)  = ZR1(JL,JK)  + PTENT(JL,JK)*ZTSPHY
          PTEN(JL,JK) = PTEN(JL,JK) - PTENT(JL,JK)*ZTSPHY
        ENDIF
      ENDDO
   ENDDO

   CALL CUBIDIAGAD &
      &( KIDIA, KFDIA, KLON, KLEV, &
      &  KCTOP, LLCUMBAS, &
      &  ZMFUS15,  ZB5,  ZDQDT5, ZR25, &
      &  ZMFUS  ,  ZB ,  ZDQDT , ZR2 )

   CALL CUBIDIAGAD &
      &( KIDIA, KFDIA, KLON, KLEV, &
      &  KCTOP, LLCUMBAS, &
      &  ZMFUS15,  ZB5,  ZDTDT5, ZR15, &
      &  ZMFUS  ,  ZB ,  ZDTDT , ZR1 )

! Fill vectors A, B and RHS 
  
   DO JK=KLEV,KTOPM2,-1
      IK=JK+1
      DO JL=KIDIA,KFDIA
        IF (LLCUMBAS(JL,JK)) THEN
          ZZP5=RMFSOLTQ2*PTSPHY*ZGDP5(JL,JK)

          ZZP=0.0_JPRB

          IF (JK < KLEV) THEN
            PMFU(JL,IK) = PMFU(JL,IK) + ZB(JL,JK)*ZZP5
            PMFD(JL,IK) = PMFD(JL,IK) + ZB(JL,JK)*ZZP5
            ZZP = ZZP + ZB(JL,JK)*(PMFU5(JL,IK)+PMFD5(JL,IK))
          ENDIF
          ZB(JL,JK)=0.0_JPRB

          PQEN(JL,JK) = PQEN(JL,JK)+ZDQDT(JL,JK)
          ZDQDT(JL,JK)= ZDQDT(JL,JK)*PTSPHY

          PTEN(JL,JK) = PTEN(JL,JK)+ZDTDT(JL,JK)
          ZDTDT(JL,JK)= ZDTDT(JL,JK)*PTSPHY

          ZZP = ZZP - (PMFU5(JL,JK)+PMFD5(JL,JK))*ZMFUS(JL,JK)
          PMFU(JL,JK) = PMFU(JL,JK) - ZZP5*ZMFUS(JL,JK) 
          PMFD(JL,JK) = PMFD(JL,JK) - ZZP5*ZMFUS(JL,JK) 
          ZMFUS(JL,JK)=0.0_JPRB

          ZGDP(JL,JK) = ZGDP(JL,JK) + RMFSOLTQ2*PTSPHY*ZZP
          ZZP=0._JPRB 
        ENDIF
      ENDDO
   ENDDO

   ZMFUS(:,:)=0.0_JPRB
!   ZB(:,:)=0.0_JPRB

   DEALLOCATE(LLCUMBAS)
   DEALLOCATE(ZR25)
   DEALLOCATE(ZR2)
   DEALLOCATE(ZR15)
   DEALLOCATE(ZR1)
   DEALLOCATE(ZB5)
   DEALLOCATE(ZB)

!----------------------------------------------------------------------
ENDIF

!*    3.0          COMPUTE TENDENCIES
!                  ------------------

DO JK=KLEV,KTOPM2,-1

  IF(JK < KLEV) THEN
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN

        ZALV=0.0_JPRB
        ZGLVDP=0.0_JPRB

        ZFACT1=1.0_JPRB/(PAPH5(JL,JK+1)-PAPH5(JL,JK))
        ZGDPCP=ZGDP5(JL,JK)*ZRCPD
        ZGLMDP=ZGDPCP*RLMLT
        ZGLVDP5=ZGDPCP*ZALV5(JL,JK)

        PAPH(JL,JK+1)=PAPH(JL,JK+1)-ZDQDT15(JL,JK)*ZFACT1*ZDQDT(JL,JK)
        PAPH(JL,JK  )=PAPH(JL,JK  )+ZDQDT15(JL,JK)*ZFACT1*ZDQDT(JL,JK)
        ZMFUQ(JL,JK+1)=ZMFUQ(JL,JK+1)+ZGDP5(JL,JK)*ZDQDT(JL,JK)
        ZMFUQ(JL,JK  )=ZMFUQ(JL,JK  )-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        ZMFDQ(JL,JK+1)=ZMFDQ(JL,JK+1)+ZGDP5(JL,JK)*ZDQDT(JL,JK)
        ZMFDQ(JL,JK  )=ZMFDQ(JL,JK  )-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        PMFUL(JL,JK+1)=PMFUL(JL,JK+1)+ZGDP5(JL,JK)*ZDQDT(JL,JK)
        PMFUL(JL,JK  )=PMFUL(JL,JK  )-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        PLUDE(JL,JK  )=PLUDE(JL,JK  )-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        PDMFUP(JL,JK )=PDMFUP(JL,JK )-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        PDMFDP(JL,JK )=PDMFDP(JL,JK )-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        ZDQDT(JL,JK)=0.0_JPRB
        
        PAPH(JL,JK+1) = PAPH(JL,JK+1)  - ZDTDT15(JL,JK)*ZFACT1*ZDTDT(JL,JK)
        PAPH(JL,JK  ) = PAPH(JL,JK  )  + ZDTDT15(JL,JK)*ZFACT1*ZDTDT(JL,JK)
        ZMFUS(JL,JK+1)= ZMFUS(JL,JK+1) + ZGDPCP*ZDTDT(JL,JK)
        ZMFUS(JL,JK  )= ZMFUS(JL,JK  ) - ZGDPCP*ZDTDT(JL,JK)
        ZMFDS(JL,JK+1)= ZMFDS(JL,JK+1) + ZGDPCP*ZDTDT(JL,JK)
        ZMFDS(JL,JK  )= ZMFDS(JL,JK  ) - ZGDPCP*ZDTDT(JL,JK)
        PLGLAC(JL,JK) = PLGLAC(JL,JK)  + ZGLMDP*ZDTDT(JL,JK)
        PDPMEL(JL,JK) = PDPMEL(JL,JK)  - ZGLMDP*ZDTDT(JL,JK)
        PMFUL(JL,JK+1)= PMFUL(JL,JK+1) - ZGLVDP5*ZDTDT(JL,JK)
        PMFUL(JL,JK)  = PMFUL(JL,JK)   + ZGLVDP5*ZDTDT(JL,JK)
        PLUDE(JL,JK)  = PLUDE(JL,JK)   + ZGLVDP5*ZDTDT(JL,JK)
        PDMFUP(JL,JK) = PDMFUP(JL,JK)  + ZGLVDP5*ZDTDT(JL,JK)
        PDMFDP(JL,JK) = PDMFDP(JL,JK)  + ZGLVDP5*ZDTDT(JL,JK)
        ZGLVDP = ZGLVDP-(PMFUL5(JL,JK+1)-PMFUL5(JL,JK)&
             & - PLUDE5(JL,JK)-(PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))*ZDTDT(JL,JK)  
        ZDTDT(JL,JK)=0.0_JPRB

        ZALV=ZALV+ZGDPCP*ZGLVDP
        ZGLVDP=0.0_JPRB

        ZTARG=0.0_JPRB
        ZOEALFA=0.0_JPRB

        ZOEALFA=ZOEALFA+ZALV*(RLVTT-RLSTT)
        ZALV=0.0_JPRB

        ZTARG5=PTEN5(JL,JK)
        ZTARG=ZTARG+0.545_JPRB*(1.0_JPRB-TANH(0.17_JPRB*(ZTARG5-RLPTRC))**2) &
           & *ZOEALFA*0.17_JPRB  
        ZOEALFA=0.0_JPRB
 
        PTEN(JL,JK)=PTEN(JL,JK)+ZTARG
        ZTARG=0.0_JPRB

      ENDIF
    ENDDO

  ELSE

    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN

        ZALV=0.0_JPRB
        ZGLVDP=0.0_JPRB

        ZFACT1=1.0_JPRB/(PAPH5(JL,JK+1)-PAPH5(JL,JK))
        ZGDPCP=ZGDP5(JL,JK)*ZRCPD
        ZGLMDP=ZGDPCP*RLMLT
        ZGLVDP5=ZGDPCP*ZALV5(JL,JK)

        PAPH(JL,JK+1)=PAPH(JL,JK+1)-ZDQDT15(JL,JK)*ZFACT1*ZDQDT(JL,JK)
        PAPH(JL,JK  )=PAPH(JL,JK  )+ZDQDT15(JL,JK)*ZFACT1*ZDQDT(JL,JK)
        ZMFUQ(JL,JK )=ZMFUQ(JL,JK )-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        ZMFDQ(JL,JK )=ZMFDQ(JL,JK )-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        PMFUL(JL,JK )=PMFUL(JL,JK )-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        PDMFUP(JL,JK)=PDMFUP(JL,JK)-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        PDMFDP(JL,JK)=PDMFDP(JL,JK)-ZGDP5(JL,JK)*ZDQDT(JL,JK)
        ZDQDT(JL,JK)=0.0_JPRB
        
        ZFACT1=1.0_JPRB/(PAPH5(JL,JK+1)-PAPH5(JL,JK))
        PAPH(JL,JK+1) = PAPH(JL,JK+1) - ZDTDT15(JL,JK)*ZFACT1*ZDTDT(JL,JK)
        PAPH(JL,JK  ) = PAPH(JL,JK  ) + ZDTDT15(JL,JK)*ZFACT1*ZDTDT(JL,JK)
        ZMFUS(JL,JK ) = ZMFUS(JL,JK ) - ZGDPCP*ZDTDT(JL,JK)
        ZMFDS(JL,JK ) = ZMFDS(JL,JK ) - ZGDPCP*ZDTDT(JL,JK)
        PDPMEL(JL,JK) = PDPMEL(JL,JK) - ZGLMDP*ZDTDT(JL,JK)
        PMFUL(JL,JK ) = PMFUL(JL,JK)  + ZGLVDP5*ZDTDT(JL,JK)
        PDMFUP(JL,JK) = PDMFUP(JL,JK) + ZGLVDP5*ZDTDT(JL,JK)
        PDMFDP(JL,JK) = PDMFDP(JL,JK) + ZGLVDP5*ZDTDT(JL,JK)
        ZGLVDP=ZGLVDP+(PMFUL5(JL,JK)+PDMFUP5(JL,JK)+PDMFDP5(JL,JK))*ZDTDT(JL,JK)
        ZDTDT(JL,JK)=0.0_JPRB

        ZALV=ZALV+ZGDPCP*ZGLVDP
        ZGLVDP=0.0_JPRB

        ZTARG=0.0_JPRB
        ZOEALFA=0.0_JPRB

        ZOEALFA=ZOEALFA+ZALV*(RLVTT-RLSTT)
        ZALV=0.0_JPRB

        ZTARG5=PTEN5(JL,JK)
        ZTARG=ZTARG+0.545_JPRB*(1.0_JPRB-TANH(0.17_JPRB*(ZTARG5-RLPTRC))**2) &
         & *ZOEALFA*0.17_JPRB  
        ZOEALFA=0.0_JPRB
 
        PTEN(JL,JK)=PTEN(JL,JK)+ZTARG
        ZTARG=0.0_JPRB
      ENDIF
    ENDDO

  ENDIF

ENDDO

IF (RMFSOLTQ2 > 0.0_JPRB) THEN

!*    2.0          RECOMPUTE CONVECTIVE FLUXES IF IMPLICIT

    DO JK=KLEV,KTOPM2,-1
      IK=JK-1
!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL) .AND. JK >= KCTOP(JL)-1) THEN

          ZS=0.0_JPRB
          ZQ=0.0_JPRB
          ZGS=0.0_JPRB
          ZGQ=0.0_JPRB
          ZGH=0.0_JPRB

! Half-level environmental values for S and Q

          IF(LDDRAF(JL) .AND. JK >= KDTOP(JL)) THEN
            PMFDQ(JL,JK) = PMFDQ(JL,JK) + ZMFDQ(JL,JK)
            ZQ           = ZQ           - ZMFDQ(JL,JK)*PMFD5(JL,JK)
            PMFD(JL,JK)  = PMFD(JL,JK)  - ZMFDQ(JL,JK)*ZQ5(JL,JK)
            ZMFDQ(JL,JK)=0.0_JPRB

            PMFDS(JL,JK) = PMFDS(JL,JK) + ZMFDS(JL,JK)
            ZS           = ZS           - ZMFDS(JL,JK)*PMFD5(JL,JK)
            PMFD(JL,JK)  = PMFD(JL,JK)  - ZMFDS(JL,JK)*ZS5(JL,JK)
            ZMFDS(JL,JK)=0.0_JPRB
          ENDIF
          
          PMFUQ(JL,JK) = PMFUQ(JL,JK) + ZMFUQ(JL,JK)
          ZQ           = ZQ           - ZMFUQ(JL,JK)*PMFU5(JL,JK)
          PMFU(JL,JK)  = PMFU(JL,JK)  - ZMFUQ(JL,JK)*ZQ5(JL,JK)
          ZMFUQ(JL,JK)=0.0_JPRB

          PMFUS(JL,JK) = PMFUS(JL,JK) + ZMFUS(JL,JK)
          ZS           = ZS           - ZMFUS(JL,JK)*PMFU5(JL,JK)
          PMFU(JL,JK)  = PMFU(JL,JK)  - ZMFUS(JL,JK)*ZS5(JL,JK)
          ZMFUS(JL,JK)=0.0_JPRB

          PQEN(JL,IK) = PQEN(JL,IK) + ZQ*ZIMP
          ZGQ         = ZGQ         + ZQ*PQSEN5(JL,JK)
          PQSEN(JL,JK)= PQSEN(JL,JK)+ ZQ*ZGQ5(JL,JK)
          ZQ=0.0_JPRB

          PTEN(JL,IK) = PTEN(JL,IK) + ZS*RCPD*ZIMP
          ZGS         = ZGS         + ZS*(RCPD*PTEN5(JL,JK)+PGEO5(JL,JK))
          PTEN(JL,JK) = PTEN(JL,JK) + ZS*RCPD*ZGS5(JL,JK)
          PGEO(JL,IK) = PGEO(JL,IK) + ZS
          PGEO(JL,JK) = PGEO(JL,JK) + ZS*ZGS5(JL,JK)
          ZS=0.0_JPRB

! Compute interpolating coefficients ZGS and ZGQ for half-level values

          ZFACT3=1.0_JPRB/ZGH5(JL,JK)
          PTENH(JL,JK) = PTENH(JL,JK) + ZGS*RCPD*ZFACT3
          PTEN (JL,IK) = PTEN (JL,IK) - ZGS*RCPD*ZFACT3
          PGEOH(JL,JK) = PGEOH(JL,JK) + ZGS*ZFACT3
          PGEO (JL,IK) = PGEO (JL,IK) - ZGS*ZFACT3
          ZGH          = ZGH          - ZGS*ZGS5(JL,JK)*ZFACT3
          ZGS=0.0_JPRB

          PTEN(JL,JK) = PTEN(JL,JK) + ZGH*RCPD
          PGEO(JL,JK) = PGEO(JL,JK) + ZGH
          ZGH=0.0_JPRB

          ZFACT2=1.0_JPRB/PQSEN5(JL,JK)
          PQENH(JL,JK) = PQENH(JL,JK) + ZGQ*ZFACT2
          PQEN (JL,IK) = PQEN (JL,IK) - ZGQ*ZFACT2
          PQSEN(JL,JK) = PQSEN(JL,JK) - ZGQ*ZGQ5(JL,JK)*ZFACT2
          ZGQ=0.0_JPRB
          
        ENDIF
      ENDDO
    ENDDO

ENDIF

!------------------------------------------------------------------------------

DO JK=KLEV,1,-1
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL)) THEN
      PMFDQ(JL,JK)=PMFDQ(JL,JK)+ZMFDQ(JL,JK)
      ZMFDQ(JL,JK)=0.0_JPRB
      PMFUQ(JL,JK)=PMFUQ(JL,JK)+ZMFUQ(JL,JK)
      ZMFUQ(JL,JK)=0.0_JPRB
      PMFDS(JL,JK)=PMFDS(JL,JK)+ZMFDS(JL,JK)
      ZMFDS(JL,JK)=0.0_JPRB
      PMFUS(JL,JK)=PMFUS(JL,JK)+ZMFUS(JL,JK)
      ZMFUS(JL,JK)=0.0_JPRB

      ZDELP5=1.0_JPRB/(PAPH5(JL,JK+1)-PAPH5(JL,JK))
      ZDELP=RG*ZGDP(JL,JK)
      ZGDP(JL,JK)=0.0_JPRB

      PAPH(JL,JK+1)=PAPH(JL,JK+1)-ZDELP*ZDELP5**2
      PAPH(JL,JK  )=PAPH(JL,JK  )+ZDELP*ZDELP5**2
      ZDELP=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

IF (LLTEST) then
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PLUDE(JL,JK)=0.0_JPRB
    ENDDO
  ENDDO
ENDIF

DEALLOCATE(ZGDP5)
DEALLOCATE(ZGDP)
DEALLOCATE(ZDQDT5)
DEALLOCATE(ZDQDT15)
DEALLOCATE(ZDQDT)
DEALLOCATE(ZDTDT5)
DEALLOCATE(ZDTDT15)
DEALLOCATE(ZDTDT)

IF (LHOOK) CALL DR_HOOK('CUDTDQN2AD',1,ZHOOK_HANDLE)
END SUBROUTINE CUDTDQN2AD
