SUBROUTINE CUDTDQNAD &
 & (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KTOPM2,   KTYPE,    KCBOT,&
 & LDLAND,   LDCUM,    PTSPHY,&
 & PAPH5,    PTEN5,    PLGLAC5,  PLUDE5,&
 & PMFUS5,   PMFDS5,   PMFUQ5,   PMFDQ5,&
 & PMFUL5,   PDMFUP5,  PDMFDP5,  PDPMEL5,&
 & PTENT5,   PTENQ5,   PENTH5,&
 & PMFU5,    PMFD5,&
 & PDMFEN5,  PDMFDE5,&
 & PTENH,    PQENH,    PQEN,     PGEOH,    PGEO,&
 & PAPH,     PTEN,     PLGLAC,   PLUDE,&
 & PMFUS,    PMFDS,    PMFUQ,    PMFDQ,&
 & PMFUL,    PDMFUP,   PDMFDP,   PDPMEL,&
 & PTENT,    PTENQ,    PENTH           )  

!**** *CUDTDQNAD* - UPDATES T AND Q TENDENCIES, PRECIPITATION RATES
!                   DOES GLOBAL DIAGNOSTICS
!                   (Adjoint)

!          J.F. MAHFOUF      E.C.M.W.F      20/01/97

!          Adapted from

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!**   INTERFACE.
!     ----------

!          *CUDTDQNAD* IS CALLED FROM *CUMASTRNAD*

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
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS         (Trajectory)  
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)   (Trajectory)  
!    *PLGLAC5*      FLUX OF FROZEN CLOUDWATER IN UPDRAFTS       (Trajectory) 
!    *PLUDE5*       DETRAINED LIQUID WATER                      (Trajectory) 
!    *PMFUS5*       FLUX OF DRY STATIC ENERGY IN UPDRAFTS       (Trajectory) 
!    *PMFDS5*       FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS     (Trajectory) 
!    *PMFUQ5*       FLUX OF SPEC. HUMIDITY IN UPDRAFTS          (Trajectory) 
!    *PMFDQ5*       FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS        (Trajectory) 
!    *PMFUL5*       FLUX OF LIQUID WATER IN UPDRAFTS            (Trajectory) 
!    *PDMFUP5*      FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS      (Trajectory) 
!    *PDMFDP5*      FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS    (Trajectory) 
!    *PDPMEL5*      CHANGE IN PRECIP.-FLUXES DUE TO MELTING     (Trajectory) 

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

!    *PTENT5*       TEMPERATURE TENDENCY                        (Trajectory)
!    *PTENQ5*       MOISTURE TENDENCY                           (Trajectory)

!    *PTENT*        TEMPERATURE TENDENCY                           K/S
!    *PTENQ*        MOISTURE TENDENCY                             KG/(KG S)

!    OUTPUT PARAMETERS (REAL):

!    *PENTH5*       INCREMENT OF DRY STATIC ENERGY              (Trajectory)

!    *PENTH*        INCREMENT OF DRY STATIC ENERGY                 J/(KG*S) 

!----------------------------------------------------------------------

!               MODIFICATIONS
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!               96-09-20       : changed so can be used with diagnostic 
!                                cloud scheme      D.GREGORY
!               99-06-04       : Optimisation      D.SALMOND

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
INTEGER(KIND=JPIM),INTENT(IN)    :: KCBOT(KLON) 
LOGICAL                          :: LDLAND(KLON) ! Argument NOT used
LOGICAL           ,INTENT(INOUT) :: LDCUM(KLON) 
REAL(KIND=JPRB)                  :: PTSPHY ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLGLAC5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLUDE5(KLON,KLEV) 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDMFEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDMFDE5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PAPH(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTEN(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PLGLAC(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLUDE(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFUS(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFDS(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFUQ(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFDQ(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFUL(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDMFUP(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDMFDP(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDPMEL(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENQ(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PENTH(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB) ::     ZMFUS(KLON,KLEV),       ZMFDS(KLON,KLEV),&
 & ZMFUQ(KLON,KLEV),       ZMFDQ(KLON,KLEV),&
 & ZDTDT(KLON,KLEV),       ZDQDT(KLON,KLEV)  

INTEGER(KIND=JPIM) :: IKB, JK, jl

REAL(KIND=JPRB) :: ZALV5, ZDQDT5, ZDTDT5, ZOEALFA5, ZRGP5, ZTARG5, ZZP5
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttre.h"

!-----------------------------------------------------------------------

!              --------  TRAJECTORY COMPUTATIONS  --------

!-----------------------------------------------------------------------

!         MASS-FLUX APPROACH SWITCHED ON FOR DEEP CONVECTION ONLY
!         -------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUDTDQNAD',0,ZHOOK_HANDLE)
do jl=kidia,kfdia
  if (ktype(jl) /= 1) ldcum(jl)=.false.
enddo

!*    1.0          INCREMENTATION OF T AND Q TENDENCIES
!                  ------------------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PENTH5(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

! zero detrained liquid water if diagnostic cloud scheme to be used

! this means that detrained liquid water will be evaporated in the 
! cloud environment and not fed directly into a cloud liquid water 
! variable

if (.not.lepcld.or.lphylin) then
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      plude5(jl,jk)=0.0_JPRB
    ENDDO
  ENDDO
ENDIF

DO JK=KTOPM2,KLEV

  IF (LPHYLIN) THEN

    IF(JK < KLEV) THEN
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          ZTARG5=PTEN5(JL,JK)
          ZOEALFA5=0.5_JPRB*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.0_JPRB)
          ZALV5=ZOEALFA5*RLVTT+(1.0_JPRB-ZOEALFA5)*RLSTT
          ZDTDT5=(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))/RCPD*&
           & (PMFUS5(JL,JK+1)-PMFUS5(JL,JK)+&
           & PMFDS5(JL,JK+1)-PMFDS5(JL,JK)&
           & +RLMLT*PLGLAC5(JL,JK)&
           & -RLMLT*PDPMEL5(JL,JK)&
           & -ZALV5*(PMFUL5(JL,JK+1)-PMFUL5(JL,JK)-&
           & PLUDE5(JL,JK)-&
           & (PDMFUP5(JL,JK)+PDMFDP5(JL,JK))))  

! increment of dry static energy
          PENTH5(JL,JK)= ZDTDT5*RCPD

          PTENT5(JL,JK)=PTENT5(JL,JK)+ZDTDT5
          ZDQDT5=(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
           & (PMFUQ5(JL,JK+1)-PMFUQ5(JL,JK)+&
           & PMFDQ5(JL,JK+1)-PMFDQ5(JL,JK)+&
           & PMFUL5(JL,JK+1)-PMFUL5(JL,JK)-&
           & PLUDE5(JL,JK)-&
           & (PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))  
          PTENQ5(JL,JK)=PTENQ5(JL,JK)+ZDQDT5
        ENDIF
      ENDDO

    ELSE
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          ZTARG5=PTEN5(JL,JK)
          ZOEALFA5=0.5_JPRB*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.0_JPRB)
          ZALV5=ZOEALFA5*RLVTT+(1.0_JPRB-ZOEALFA5)*RLSTT
          ZDTDT5=-(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))/RCPD*&
           & (PMFUS5(JL,JK)+PMFDS5(JL,JK)+RLMLT*PDPMEL5(JL,JK)-&
           & ZALV5*&
           & (PMFUL5(JL,JK)+PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))  
          PTENT5(JL,JK)=PTENT5(JL,JK)+ZDTDT5

! increment of dry static energy
          PENTH5(JL,JK)= ZDTDT5*RCPD

          ZDQDT5=-(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
           & (PMFUQ5(JL,JK)+PMFDQ5(JL,JK)+&
           & (PMFUL5(JL,JK)+PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))  
          PTENQ5(JL,JK)=PTENQ5(JL,JK)+ZDQDT5
        ENDIF
      ENDDO
    ENDIF

  ELSE

    IF(JK < KLEV) THEN
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          ZALV5=FOELHM(PTEN5(JL,JK))
          ZDTDT5=(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))/RCPD*&
           & (PMFUS5(JL,JK+1)-PMFUS5(JL,JK)+&
           & PMFDS5(JL,JK+1)-PMFDS5(JL,JK)&
           & +RLMLT*PLGLAC5(JL,JK)&
           & -RLMLT*PDPMEL5(JL,JK)&
           & -ZALV5*(PMFUL5(JL,JK+1)-PMFUL5(JL,JK)-&
           & PLUDE5(JL,JK)-&
           & (PDMFUP5(JL,JK)+PDMFDP5(JL,JK))))  

! increment of dry static energy
          PENTH5(JL,JK)= ZDTDT5*RCPD

          PTENT5(JL,JK)=PTENT5(JL,JK)+ZDTDT5
          ZDQDT5=(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
           & (PMFUQ5(JL,JK+1)-PMFUQ5(JL,JK)+&
           & PMFDQ5(JL,JK+1)-PMFDQ5(JL,JK)+&
           & PMFUL5(JL,JK+1)-PMFUL5(JL,JK)-&
           & PLUDE5(JL,JK)-&
           & (PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))  
          PTENQ5(JL,JK)=PTENQ5(JL,JK)+ZDQDT5
        ENDIF
      ENDDO

    ELSE
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          ZALV5=FOELHM(PTEN5(JL,JK))
          ZDTDT5=-(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))/RCPD*&
           & (PMFUS5(JL,JK)+PMFDS5(JL,JK)+RLMLT*PDPMEL5(JL,JK)-&
           & ZALV5*&
           & (PMFUL5(JL,JK)+PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))  
          PTENT5(JL,JK)=PTENT5(JL,JK)+ZDTDT5

! increment of dry static energy
          PENTH5(JL,JK)= ZDTDT5*RCPD

          ZDQDT5=-(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
           & (PMFUQ5(JL,JK)+PMFDQ5(JL,JK)+&
           & (PMFUL5(JL,JK)+PDMFUP5(JL,JK)+PDMFDP5(JL,JK)))  
          PTENQ5(JL,JK)=PTENQ5(JL,JK)+ZDQDT5
        ENDIF
      ENDDO
    ENDIF

  ENDIF

ENDDO

!------------------------------------------------------------------------

!                --------  ADJOINT COMPUTATIONS  --------

!------------------------------------------------------------------------

!*                           INITIALISATIONS
!                            ---------------

ZMFUS(:,:) = 0.0_JPRB
ZMFUQ(:,:) = 0.0_JPRB
ZMFDS(:,:) = 0.0_JPRB
ZMFDQ(:,:) = 0.0_JPRB
ZDTDT(:,:) = 0.0_JPRB
ZDQDT(:,:) = 0.0_JPRB

DO JK=KLEV,KTOPM2,-1

  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL)) THEN
      IKB=KCBOT(JL)-1
      IF(JK <= IKB) THEN
        ZRGP5 = RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK))

        ZDQDT(JL,JK) = ZDQDT(JL,JK) + PTENQ (JL,JK)
        ZMFUQ (JL,JK+1) = ZMFUQ (JL,JK+1) + ZDQDT(JL,JK)*ZRGP5
        ZMFUQ (JL,JK  ) = ZMFUQ (JL,JK  ) - ZDQDT(JL,JK)*ZRGP5
        ZMFDQ (JL,JK+1) = ZMFDQ (JL,JK+1) + ZDQDT(JL,JK)*ZRGP5
        ZMFDQ (JL,JK  ) = ZMFDQ (JL,JK  ) - ZDQDT(JL,JK)*ZRGP5
        PQEN(JL,JK) = PQEN(JL,JK) - ZDQDT(JL,JK)*ZRGP5*&
         & (PDMFEN5(JL,JK)+PDMFDE5(JL,JK))  
        ZDQDT(JL,JK) = 0.0_JPRB
        ZDTDT(JL,JK) = ZDTDT(JL,JK) + PTENT (JL,JK)
        ZMFUS (JL,JK+1) = ZMFUS (JL,JK+1) + ZDTDT(JL,JK)*ZRGP5/RCPD
        ZMFUS (JL,JK  ) = ZMFUS (JL,JK  ) - ZDTDT(JL,JK)*ZRGP5/RCPD
        ZMFDS (JL,JK+1) = ZMFDS (JL,JK+1) + ZDTDT(JL,JK)*ZRGP5/RCPD
        ZMFDS (JL,JK  ) = ZMFDS (JL,JK  ) - ZDTDT(JL,JK)*ZRGP5/RCPD
        PTEN(JL,JK) = PTEN(JL,JK) -  ZDTDT(JL,JK)*ZRGP5*&
         & (PDMFEN5(JL,JK)+PDMFDE5(JL,JK))  
        PGEO(JL,JK) = PGEO(JL,JK) -  ZDTDT(JL,JK)*ZRGP5/RCPD*&
         & (PDMFEN5(JL,JK)+PDMFDE5(JL,JK))  
        ZDTDT(JL,JK) = 0.0_JPRB
      ELSE
        ZZP5=((PAPH5(JL,KLEV+1)-PAPH5(JL,JK))/&
         & (PAPH5(JL,KLEV+1)-PAPH5(JL,IKB)))  
        ZDTDT(JL,IKB) = ZDTDT(JL,IKB) + PTENT (JL,JK)*ZZP5
        ZDQDT(JL,IKB) = ZDQDT(JL,IKB) + PTENQ (JL,JK)*ZZP5
      ENDIF
    ENDIF
  ENDDO

ENDDO

DO JK=KLEV,KTOPM2,-1
!DIR$ IVDEP
!OCL NOVREC
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL).AND.JK > KCBOT(JL)) THEN
      IKB=KCBOT(JL)
      ZZP5=((PAPH5(JL,KLEV+1)-PAPH5(JL,JK))/(PAPH5(JL,KLEV+1)-PAPH5(JL,IKB)))
      IF(KTYPE(JL) == 3) THEN
        ZZP5=ZZP5**2
      ENDIF
      ZMFDQ (JL,IKB) = ZMFDQ (JL,IKB) + ZMFDQ (JL,JK)*ZZP5
      ZMFDQ (JL,JK)  = 0.0_JPRB
      ZMFDS (JL,IKB) = ZMFDS (JL,IKB) + ZMFDS (JL,JK)*ZZP5
      ZMFDS (JL,JK)  = 0.0_JPRB
      ZMFUQ (JL,IKB) = ZMFUQ (JL,IKB) + ZMFUQ (JL,JK)*ZZP5
      ZMFUQ (JL,JK)  = 0.0_JPRB
      ZMFUS (JL,IKB) = ZMFUS (JL,IKB) + ZMFUS (JL,JK)*ZZP5
      ZMFUS (JL,JK)  = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

DO JK=KTOPM2,KLEV
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL)) THEN
      PQENH(JL,JK) = PQENH(JL,JK) - ZMFDQ (JL,JK)*PMFD5(JL,JK)
      ZMFDQ (JL,JK) = 0.0_JPRB
      PTENH(JL,JK) = PTENH(JL,JK) - ZMFDS (JL,JK)*RCPD*PMFD5(JL,JK)
      PGEOH(JL,JK) = PGEOH(JL,JK) - ZMFDS (JL,JK)*PMFD5(JL,JK)
      ZMFDS (JL,JK) = 0.0_JPRB
      PQENH(JL,JK) = PQENH(JL,JK) - ZMFUQ (JL,JK)*PMFU5(JL,JK)
      ZMFUQ (JL,JK) = 0.0_JPRB
      PTENH(JL,JK) = PTENH(JL,JK) - ZMFUS (JL,JK)*RCPD*PMFU5(JL,JK)
      PGEOH(JL,JK) = PGEOH(JL,JK) - ZMFUS (JL,JK)*PMFU5(JL,JK)
      ZMFUS (JL,JK) = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('CUDTDQNAD',1,ZHOOK_HANDLE)
END SUBROUTINE CUDTDQNAD
