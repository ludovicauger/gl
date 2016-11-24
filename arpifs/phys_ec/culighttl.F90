SUBROUTINE CULIGHTTL &
 & ( KIDIA ,  KFDIA,   KLON,    KLEV,  PGAW, PGELAT, &
! Trajectory.
 &   PAP5,     PAPH5  ,  PAPHI5,   PAPHIF5,  LDLAND,&
 &   PT5    ,  PLU5   ,  PMFU5,    PCAPE5, &
 &   PFPLCL5,  PFPLCN5,&
 &   LDCUM ,  KCBOT ,  KCTOP,&
 &   PLIGH_TOT5,  PLIGH_CTG5,  PCTOPH5, &
 &   PPRECMX5, PICE5,   PCDEPTH5,  PWMFU5, &
! Perturbations.
 &   PAP,     PAPH  ,  PAPHI,   PAPHIF, &
 &   PT    ,  PLU   ,  PMFU,    PCAPE, &
 &   PFPLCL,  PFPLCN,&
 &   PLIGH_TOT,  PLIGH_CTG,  PCTOPH, &
 &   PPRECMX, PICE,   PCDEPTH,  PWMFU) 

!    THIS ROUTINE CALCULATES LIGHTNING FLASH RATES (TANGENT-LINEAR VERSION).

!    P. Lopez     ECMWF   (08/2015)
!
!
!    PURPOSE.
!    --------
!    TO CALCULATE LIGHTNING FLASH RATES (FLASHES/KM2/DAY)
!    FROM INFORMATION COMING FROM THE CONVECTION SCHEME.
!    TOTAL AND CLOUD-TO-GROUND FLASH RATES ARE COMPUTED.
!    Partly inspired from Kurz and Grewe (2002).
! 
!    The following lightning parameterizations are available:
!
!      NLIMODE = 1  -> Lopez, 2005, version 1.
!                2  -> Lopez, 2005, version 2.
!                3  -> Lopez, 2005, version 3.
!                4  -> TM5 Meijer, 2001.
!                5  -> Price and Rind, 1993.
!                6  -> Lopez, 2015, latest version.
!                7  -> Grewe et al., 2001.
!                8  -> Allen and Prickering, 2002.

!    INTERFACE
!    ---------
!    THIS ROUTINE IS CALLED FROM *CALLPARTL*.

!    METHOD.
!    -------
!    

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):
!
!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KLEV*         NUMBER OF LEVELS

! Trajectory.
! ===========

!    INPUT PARAMETERS (REAL):

!    *PGAW*         GAUSSIAN WEIGHTS Reduced ~ grid box area
!    *PAP5*         PRESSURE ON FULL LEVELS                PA
!    *PAPH5*        PRESSURE ON HALF LEVELS                PA
!    *PAPHI5*       GEOPOTENTIAL ON HALF LEVELS            M2/S2
!    *PAPHIF5*      GEOPOTENTIAL ON FULL LEVELS            M2/S2
!    *PT5*          TEMPERATURE                            K
!    *PLU5*         CONVECTIVE CLOUD CONDENSATE            KG/KG
!    *PMFU5*        CONVECTIVE UPDRAUGHT MASS FLUX         KG/(SM2)
!    *PFPLCL5*      CONVECTIVE RAIN FLUX                   KG/(SM2)
!    *PFPLCN5*      CONVECTIVE SNOW FLUX                   KG/(SM2)
!    *PGELAT*       Latitude (radians) 
!    *PCAPE5*       CONVECTIVE AVAILABLE POTENTIAL ENERGY  J/KG

!    INPUT PARAMETERS (LOGICAL):
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDLAND*       LAND-SEA MASK 

!    INPUT PARAMETERS (INTEGER):

!    *KCBOT*       CONVECTIVE CLOUD BASE LEVEL     
!    *KCTOP*       CONVECTIVE CLOUD TOP LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PLIGH_TOT5*   TOTAL LIGHTNING FLASH RATES               FL/KM2/DAY
!    *PLIGH_CTG5*   CLOUD-TO-GROUND LIGHTNING FLASH RATES     FL/KM2/DAY
!    *PCTOPH5*      CONVECTIVE CLOUD TOP HEIGHT               KM
!    *PPRECMX5*     MAXIMUM CONVECTIVE PRECIPITATION IN THE   KG/(SM2)
!                   VERTICAL.
!    *PICE5*        TOTAL CONVECTIVE CLOUD ICE CONTENT        KG/M2 
!    *PCDEPTH5*     DEPTH OF CLOUD ABOVE FREEZING LEVEL       KM 
!    *PWMFU5*       MEAN UPDRAUGHT MASS FLUX                  M/S

! Perturbations.
! ==============

!    INPUT PARAMETERS (REAL):

!    *PAP*          PRESSURE ON FULL LEVELS                PA
!    *PAPH*         PRESSURE ON HALF LEVELS                PA
!    *PAPHI*        GEOPOTENTIAL ON HALF LEVELS            M2/S2
!    *PAPHIF*       GEOPOTENTIAL ON FULL LEVELS            M2/S2
!    *PT*           TEMPERATURE                            K
!    *PLU*          CONVECTIVE CLOUD CONDENSATE            KG/KG
!    *PMFU*         CONVECTIVE UPDRAUGHT MASS FLUX         KG/(SM2)
!    *PFPLCL*       CONVECTIVE RAIN FLUX                   KG/(SM2)
!    *PFPLCN*       CONVECTIVE SNOW FLUX                   KG/(SM2)
!    *PCAPE*        CONVECTIVE AVAILABLE POTENTIAL ENERGY  J/KG

!    OUTPUT PARAMETERS (REAL):

!    *PLIGH_TOT*    TOTAL LIGHTNING FLASH RATES               FL/KM2/DAY
!    *PLIGH_CTG*    CLOUD-TO-GROUND LIGHTNING FLASH RATES     FL/KM2/DAY
!    *PCTOPH*       CONVECTIVE CLOUD TOP HEIGHT               KM
!    *PPRECMX*      MAXIMUM CONVECTIVE PRECIPITATION IN THE   KG/(SM2)
!                   VERTICAL.
!    *PICE*         TOTAL CONVECTIVE CLOUD ICE CONTENT        KG/M2 
!    *PCDEPTH*      DEPTH OF CLOUD ABOVE FREEZING LEVEL       KM 
!    *PWMFU*        MEAN UPDRAUGHT MASS FLUX                  M/S

!    EXTERNALS
!    ---------

!    MODIFICATIONS
!    -------------
!
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RLVTT    ,RLSTT    ,RTT      ,&
          &           RD       ,RPI      ,RA       ,RDAYI
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
          & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
          & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
          & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOMDYNCORE, ONLY : RPLRG
USE YOEPHY    , ONLY : YREPHY


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 

REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAW(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(KLON) 
LOGICAL           ,INTENT(IN)    :: LDCUM(KLON)  
LOGICAL           ,INTENT(IN)    :: LDLAND(KLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCBOT(KLON)  
INTEGER(KIND=JPIM),INTENT(IN)    :: KCTOP(KLON) 

! Trajectory
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHIF5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI5(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU5(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCAPE5(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCL5(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCN5(KLON,0:KLEV)  
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLIGH_TOT5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLIGH_CTG5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTOPH5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPRECMX5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PICE5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCDEPTH5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWMFU5(KLON)

! Perturbations
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHIF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCAPE(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCL(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCN(KLON,0:KLEV)  
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLIGH_TOT(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLIGH_CTG(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTOPH(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPRECMX(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PICE(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCDEPTH(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWMFU(KLON)

!             LOCAL STORAGE
!             ----- -------

INTEGER(KIND=JPIM) :: JK, JL, IFREEZ, IFREEZ25, IFREEZ15
INTEGER(KIND=JPIM) :: ILEVTOPG, ILEVBOTG

REAL(KIND=JPRB) :: ZGEO2KM, Z1G, ZAREA_REF, ZAREA(KLON), ZA, ZSQRT5, Z1RHO5, ZBETA

REAL(KIND=JPRB) :: ZBASHG5, ZQL5, ZQL25, ZFACT5
REAL(KIND=JPRB) :: ZPCTG5, ZDEPTH5, ZRHO5 , ZALFA5
REAL(KIND=JPRB) :: ZCDEPTH5(KLON), ZCHARGE5(KLON), ZPREC_CV5(KLON), ZCBASEH5(KLON)
REAL(KIND=JPRB) :: ZQGRAUP5, ZQSNOW5, ZPFROZEN5, ZCOLDDPT5

REAL(KIND=JPRB) :: ZQL, ZQL2, ZFACT
REAL(KIND=JPRB) :: ZPCTG, ZDEPTH, ZRHO, ZALFA
REAL(KIND=JPRB) :: ZCDEPTH(KLON), ZCHARGE(KLON), ZPREC_CV(KLON), ZCBASEH(KLON)
REAL(KIND=JPRB) :: ZQGRAUP, ZQSNOW, ZPFROZEN, ZCOLDDPT, ZHBMAX

REAL(KIND=JPRB) :: ZHOOK_HANDLE 

#include "fcttre.func.h"
#include "fcttretl.func.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CULIGHTTL',0,ZHOOK_HANDLE)

ASSOCIATE(NLIMODE=>YREPHY%NLIMODE)

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!----------------------------------------------------------------------

ZHBMAX=1.8_JPRB
Z1G=1.0_JPRB/RG
ZGEO2KM=0.001_JPRB*Z1G

! Initializations
PLIGH_TOT5(:)=0.0_JPRB
PLIGH_TOT (:)=0.0_JPRB
PLIGH_CTG5(:)=0.0_JPRB
PLIGH_CTG (:)=0.0_JPRB
PCTOPH5(:)=-99.0_JPRB
PCTOPH (:)=0.0_JPRB
PPRECMX5(:)=0.0_JPRB
PPRECMX (:)=0.0_JPRB
PICE5(:)=0.0_JPRB
PICE (:)=0.0_JPRB
PCDEPTH5(:)=0.0_JPRB
PCDEPTH (:)=0.0_JPRB
PWMFU5(:)=-99.0_JPRB
PWMFU (:)=0.0_JPRB
ZCDEPTH5(:)=0.0_JPRB
ZCDEPTH (:)=0.0_JPRB
ZCHARGE5(:)=0.0_JPRB
ZCHARGE (:)=0.0_JPRB
ZPREC_CV5(:)=0.0_JPRB
ZPREC_CV (:)=0.0_JPRB
ZCBASEH5(:)=-99.0_JPRB
ZCBASEH (:)=0.0_JPRB

! grid box size in km**2 
ZAREA(KIDIA:KFDIA)=1.0E-6_JPRB*4.0_JPRB*RPI*RA*RA*PGAW(KIDIA:KFDIA)
! see Allen and Pickering JGR, 2002, 2.0 x 2.5 reference grid box centred at 30 deg latitude.
!LOP:Incorrect ZAREA_REF=(20000.0/FLOAT(90))*(20000.0/FLOAT(72)) 
ZAREA_REF=(20015.1_JPRB/90.0_JPRB)*(17333.6_JPRB/72.0_JPRB) 

!----------------------------------------------------------------------
!     1.           CALCULATE LIGHTNING FLASH RATES
!----------------------------------------------------------------------

DO JL=KIDIA,KFDIA

  IF (LDCUM(JL) .AND. KCTOP(JL) >= 1 .AND. KCTOP(JL) <= KLEV) THEN

! Compute lightning occurrences only if cloud base height is below 
! 4 km and if convective precipitation is present at least at one level
! between cloud base and cloud top.

    ZBASHG5 =(PAPHIF5(JL,KCBOT(JL))-PAPHIF5(JL,KLEV))*ZGEO2KM

    DO JK=KCTOP(JL),KCBOT(JL)
      IF ( (PFPLCL5(JL,JK) + PFPLCN5(JL,JK)) > PPRECMX5(JL) ) THEN
        PPRECMX5(JL) = PFPLCL5(JL,JK) + PFPLCN5(JL,JK)
        PPRECMX (JL) = PFPLCL (JL,JK) + PFPLCN (JL,JK)
      ENDIF
    ENDDO

! naj is this cloud base < 4 km OK for TM5's and MOZART's parameterisations ?
    IF (ZBASHG5 < (4.0_JPRB/RPLRG) .AND. PPRECMX5(JL) > 1.E-10_JPRB) THEN
      IFREEZ=-1
      IFREEZ25=-1
      IFREEZ15=-1
      DO JK=KLEV,1,-1
        IF (PT5(JL,JK) <= RTT .AND. IFREEZ == -1) IFREEZ=JK  ! below 0C
        IF (PT5(JL,JK) <= RTT - 25.0_JPRB  .AND. IFREEZ25 == -1) IFREEZ25=JK ! below -25C
        IF (PT5(JL,JK) <= RTT - 15.0_JPRB  .AND. IFREEZ15 == -1) IFREEZ15=JK ! below -15C
      ENDDO

      ! Total cloud depth
      PCTOPH5(JL)=MAX((PAPHI5(JL,KCTOP(JL)) - PAPHI5(JL,KCBOT(JL)))*ZGEO2KM, 0.0_JPRB)
      IF ( (PAPHI5(JL,KCTOP(JL)) - PAPHI5(JL,KCBOT(JL)))*ZGEO2KM > 0.0_JPRB ) THEN
        PCTOPH (JL)=(PAPHI (JL,KCTOP(JL)) - PAPHI (JL,KCBOT(JL)))*ZGEO2KM
      ENDIF

      ! Cold cloud depth
      PCDEPTH5(JL)=MAX((PAPHI5(JL,KCTOP(JL))-PAPHI5(JL,IFREEZ))*ZGEO2KM, 0.0_JPRB)
      IF ( (PAPHI5(JL,KCTOP(JL)) - PAPHI5(JL,IFREEZ))*ZGEO2KM > 0.0_JPRB ) THEN
        PCDEPTH (JL)=(PAPHI (JL,KCTOP(JL)) - PAPHI (JL,IFREEZ))*ZGEO2KM
      ENDIF

      IF (PCDEPTH5(JL) > PCTOPH5(JL)) PCDEPTH (JL) = PCTOPH (JL)
      PCDEPTH5(JL)=MIN(PCDEPTH5(JL),PCTOPH5(JL))

      ! Diagnose updraft velocity for lightning formulae.

      IF ( NLIMODE <= 3 .OR. NLIMODE == 7 ) THEN
        PWMFU5(JL)=0.0_JPRB
        PWMFU (JL)=0.0_JPRB
        ZDEPTH5=0.0_JPRB
        ZDEPTH =0.0_JPRB
        DO JK=KCTOP(JL),KCBOT(JL)
          IF (PMFU5(JL,JK) > 0.0_JPRB) THEN
            ZRHO5=PAP5(JL,JK)/(RD*PT5(JL,JK))
            ZRHO =(PAP (JL,JK) - PAP5(JL,JK)*PT (JL,JK)/PT5(JL,JK)) / (RD*PT5(JL,JK))
            ZDEPTH5=ZDEPTH5+(PAPHI5(JL,JK-1)-PAPHI5(JL,JK))
            ZDEPTH =ZDEPTH +(PAPHI (JL,JK-1)-PAPHI (JL,JK))
            Z1RHO5 = 1.0_JPRB / ZRHO5
            PWMFU5(JL)=PWMFU5(JL)+PMFU5(JL,JK)*(PAPHI5(JL,JK-1)-PAPHI5(JL,JK))*Z1RHO5
            PWMFU (JL)=PWMFU (JL)+PMFU (JL,JK)*(PAPHI5(JL,JK-1)-PAPHI5(JL,JK))*Z1RHO5 &
                    & +           PMFU5(JL,JK)*(PAPHI (JL,JK-1)-PAPHI (JL,JK))*Z1RHO5 &
                    & -           PMFU5(JL,JK)*(PAPHI5(JL,JK-1)-PAPHI5(JL,JK))*Z1RHO5**2 * ZRHO 
          ENDIF
        ENDDO
        IF (ZDEPTH5 > 0.0_JPRB) THEN
          PWMFU (JL)=(PWMFU (JL) - PWMFU5(JL)*ZDEPTH/ZDEPTH5)/ZDEPTH5
          PWMFU5(JL)=PWMFU5(JL)/ZDEPTH5
        ELSE
          PWMFU5(JL)=-99.0_JPRB
          PWMFU (JL)=0.0_JPRB
        ENDIF
      ENDIF

      IF ( NLIMODE <= 3 ) THEN
        ! Total convective cloud ice.
        DO JK=1,KLEV
          ZALFA5 = FOEALFCU(PT5(JL,JK))
          ZALFA  = FOEALFCUTL(PT (JL,JK),PT5(JL,JK))
          ZQL5 = PLU5(JL,JK) * (1.0_JPRB - ZALFA5)
          ZQL  = PLU (JL,JK) * (1.0_JPRB - ZALFA5) - PLU5(JL,JK) * ZALFA
          IF (ZQL5 < 0.0_JPRB) THEN
            ZQL5 = 0.0_JPRB
            ZQL  = 0.0_JPRB
          ENDIF
          PICE5(JL) = PICE5(JL) +  ZQL5 * (PAPH5(JL,JK)-PAPH5(JL,JK-1))*Z1G
          PICE (JL) = PICE (JL) + (ZQL  * (PAPH5(JL,JK)-PAPH5(JL,JK-1)) + ZQL5 * (PAPH (JL,JK)-PAPH (JL,JK-1)))*Z1G
        ENDDO
      ENDIF

      IF ( NLIMODE == 6 ) THEN

        ILEVTOPG = MAX(IFREEZ25,KCTOP(JL))
        ILEVBOTG = MIN(IFREEZ,KCBOT(JL))

        ! Convective cloud base height.
        ZCBASEH5(JL)=MAX(0.0_JPRB,(PAPHI5(JL,KCBOT(JL))-PAPHI5(JL,KLEV))*ZGEO2KM)
        IF ( (PAPHI5(JL,KCBOT(JL)) - PAPHI5(JL,KLEV))*ZGEO2KM > 0.0_JPRB ) THEN
          ZCBASEH (JL)=(PAPHI (JL,KCBOT(JL)) - PAPHI (JL,KLEV))*ZGEO2KM
        ENDIF

        ! Convective cloud depth.
        ZCDEPTH5(JL)=MAX(0.0_JPRB,(PAPHI5(JL,KCTOP(JL))-PAPHI5(JL,KCBOT(JL)))*ZGEO2KM)
        IF ( (PAPHI5(JL,KCTOP(JL)) - PAPHI5(JL,KCBOT(JL)))*ZGEO2KM > 0.0_JPRB ) THEN
          ZCDEPTH (JL)=(PAPHI (JL,KCTOP(JL)) - PAPHI (JL,KCBOT(JL)))*ZGEO2KM
        ENDIF

        ! Land/sea-dependent factor for the partitioning of frozen precipitation into graupel and snow.
        IF (LDLAND(JL)) THEN
          ZBETA = 0.70_JPRB
        ELSE
          ZBETA = 0.45_JPRB
        ENDIF

        ! Electric charge production rate.
        DO JK=ILEVTOPG,ILEVBOTG
          ZRHO5 = PAP5(JL,JK)/(RD*PT5(JL,JK))
          ZRHO  = (PAP (JL,JK) - PAP5(JL,JK)*PT (JL,JK)/PT5(JL,JK)) / (RD*PT5(JL,JK))

          ! Fraction of frozen precipitation flux in the form of graupel inside this layer.

          ZPFROZEN5 = MAX(0.0_JPRB, PFPLCN5(JL,JK))
          IF (PFPLCN5(JL,JK) > 0.0_JPRB) THEN
            ZPFROZEN = PFPLCN (JL,JK)
          ELSE
            ZPFROZEN = 0.0_JPRB
          ENDIF

          ZQGRAUP5 = ZBETA * ZPFROZEN5 / (ZRHO5 * 3.0_JPRB)
          ZQGRAUP  = ZBETA * (ZPFROZEN - ZPFROZEN5 / ZRHO5 * ZRHO ) / (ZRHO5 * 3.0_JPRB) 

          ZQSNOW5 = (1.0_JPRB - ZBETA) * ZPFROZEN5 / (ZRHO5 * 0.5_JPRB)
          ZQSNOW  = (1.0_JPRB - ZBETA) * (ZPFROZEN - ZPFROZEN5 / ZRHO5 * ZRHO ) / (ZRHO5 * 0.5_JPRB)

          ZQL25 = PLU5(JL,JK) + ZQSNOW5
          ZQL2  = PLU (JL,JK) + ZQSNOW
          IF (ZQL25 < 0.0_JPRB) THEN
            ZQL25 = 0.0_JPRB
            ZQL2  = 0.0_JPRB
          ENDIF

          ZCHARGE5(JL) = ZCHARGE5(JL) + ZQGRAUP5 * ZQL25 * (PAPH5(JL,JK)-PAPH5(JL,JK-1)) * Z1G
          ZCHARGE (JL) = ZCHARGE (JL) + ( ZQGRAUP  * ZQL25 * (PAPH5(JL,JK)-PAPH5(JL,JK-1))  &
                                    & +   ZQGRAUP5 * ZQL2  * (PAPH5(JL,JK)-PAPH5(JL,JK-1))  &
                                    & +   ZQGRAUP5 * ZQL25 * (PAPH (JL,JK)-PAPH (JL,JK-1)) ) * Z1G
        ENDDO

      ENDIF

      IF ( NLIMODE == 8 ) THEN
        ! For Allen and Prickering (2002) param.
        ! Total convective surface precipitation (in mm/day; capped at 90 mm/day).
        ZPREC_CV5(JL) = MIN((PFPLCL5(JL,KLEV) + PFPLCN5(JL,KLEV)) * 86400.0_JPRB, 90.0_JPRB) 
        IF ( ((PFPLCL5(JL,KLEV) + PFPLCN5(JL,KLEV)) * 86400.0_JPRB) < 90.0_JPRB) THEN
          ZPREC_CV (JL) = (PFPLCL (JL,KLEV) + PFPLCN (JL,KLEV)) * 86400.0_JPRB
        ENDIF
      ENDIF

! Lightning flash rates.

      IF ( NLIMODE == 1 ) THEN
        ! PL seems TechMemo code.
        IF (PCDEPTH5(JL) > 1.0_JPRB .AND. (PCTOPH5(JL)-PCDEPTH5(JL)) > 0.5_JPRB .AND. &
          & PWMFU5(JL) > 0.0_JPRB) THEN
          IF (LDLAND(JL)) THEN
            ZA = 3.1E-01_JPRB
          ELSE
            ZA = 1.3E-02_JPRB
          ENDIF
          PLIGH_TOT5(JL)=ZA*PICE5(JL)*PWMFU5(JL)*PCDEPTH5(JL)
          PLIGH_TOT (JL)=ZA*(PICE (JL)*PWMFU5(JL)*PCDEPTH5(JL) &
                      & +    PICE5(JL)*PWMFU (JL)*PCDEPTH5(JL) &
                      & +    PICE5(JL)*PWMFU5(JL)*PCDEPTH (JL))
        ENDIF

      ELSEIF ( NLIMODE == 2 ) THEN
        ! PL was commented out. 
        IF (PCDEPTH5(JL) > 1.0_JPRB .AND. (PCTOPH5(JL)-PCDEPTH5(JL)) > 0.7_JPRB .AND. &
          & PCTOPH5(JL) > 5.0_JPRB .AND. PWMFU5(JL) > 0.05_JPRB) THEN
          IF (LDLAND(JL)) THEN
            ZA = 6.5E-01_JPRB
          ELSE
            ZA = 8.0E-02_JPRB
          ENDIF
          PLIGH_TOT5(JL)=ZA*PICE5(JL)*PWMFU5(JL)*PCDEPTH5(JL)
          PLIGH_TOT (JL)=ZA*(PICE (JL)*PWMFU5(JL)*PCDEPTH5(JL) &
                      & +    PICE5(JL)*PWMFU (JL)*PCDEPTH5(JL) &
                      & +    PICE5(JL)*PWMFU5(JL)*PCDEPTH (JL))
        ENDIF

      ELSEIF ( NLIMODE == 3 ) THEN
        ! PL version in code as is. 
        IF (PCDEPTH5(JL) > 1.0_JPRB .AND. (PCTOPH5(JL)-PCDEPTH5(JL)) > 0.7_JPRB .AND. &
          & PCTOPH5(JL) > 5.0_JPRB .AND. PWMFU5(JL) > 0.05_JPRB) THEN
          IF (LDLAND(JL)) THEN
            ZA = 4.5E-03_JPRB
          ELSE
            ZA = 6.6E-04_JPRB
          ENDIF
          PLIGH_TOT5(JL)=ZA*(PICE5(JL)*PCDEPTH5(JL))**2.0_JPRB*PWMFU5(JL)**0.5_JPRB
          PLIGH_TOT (JL)=ZA*( 2.0_JPRB*(PICE (JL)*PCDEPTH5(JL) + PICE5(JL)*PCDEPTH (JL)) &
                      & *     (PICE5(JL)*PCDEPTH5(JL))*PWMFU5(JL)**0.5_JPRB &
                      & +     0.5_JPRB*(PICE5(JL)*PCDEPTH5(JL))**2.0_JPRB*PWMFU (JL)/PWMFU5(JL)**0.5_JPRB )
        ENDIF

      ELSEIF ( NLIMODE == 4 ) THEN
        ! TM5 Meijer 2001.
        IF ( PCTOPH5(JL) > 5.0_JPRB .AND. IFREEZ25 > 0 ) THEN
          IF (LDLAND(JL)) THEN
            ZA = 1.0_JPRB
          ELSE
            ZA = 0.1_JPRB
          ENDIF
          PLIGH_TOT5(JL)= ZA * (5.0_JPRB * 4.0E6_JPRB * PFPLCL5(JL,KLEV) * 1.0E-9_JPRB * RDAYI) 
          PLIGH_TOT (JL)= ZA * (5.0_JPRB * 4.0E6_JPRB * PFPLCL (JL,KLEV) * 1.0E-9_JPRB * RDAYI) 
        ENDIF

      ELSEIF ( NLIMODE == 5 ) THEN
        ! Price and Rind 1993 as coded in mozart/ Base/mo_hook.F90 
        ! Flash rate in flashes / min -> convert to /(day*km2)
        IF ( IFREEZ > 0 ) THEN
          ZA = 24.0_JPRB * 60.0_JPRB / ZAREA(JL)
          IF (LDLAND(JL)) THEN
            PLIGH_TOT5(JL) = 3.44E-5_JPRB * PCTOPH5(JL)**4.9_JPRB * ZA 
            PLIGH_TOT (JL) = 3.44E-5_JPRB * 4.9_JPRB * PCTOPH5(JL)**3.9_JPRB * ZA * PCTOPH (JL) 
          ELSE
            PLIGH_TOT5(JL) = 6.4E-4_JPRB * PCTOPH5(JL)**1.73_JPRB * ZA  
            PLIGH_TOT (JL) = 6.4E-4_JPRB * 1.73_JPRB * PCTOPH5(JL)**0.73_JPRB * ZA * PCTOPH (JL)  
          ENDIF
        ENDIF  

      ELSEIF ( NLIMODE == 6 ) THEN
        ! New lightning parameterization (Ph. Lopez, 2015; flash/km2/day).
        IF (ZCDEPTH5(JL) > 4.0_JPRB .AND. PCAPE5(JL) > 175._JPRB .AND. ZCBASEH5(JL) > 0.1_JPRB .AND. &
          & KCTOP(JL) < IFREEZ15 .AND. PCDEPTH5(JL) > 1.0_JPRB) THEN
          ZA = 32.4021_JPRB
          ZSQRT5 = SQRT(PCAPE5(JL)) 
          IF (ZCBASEH5(JL) < ZHBMAX) THEN
            PLIGH_TOT5(JL) = ZA * ZCHARGE5(JL) * ZSQRT5 * ZCBASEH5(JL)**2
            PLIGH_TOT (JL) = ZA * ( ZCHARGE (JL) * ZSQRT5 * ZCBASEH5(JL)**2 &
                         & + ZCHARGE5(JL) * 0.5_JPRB / ZSQRT5 * ZCBASEH5(JL)**2 * PCAPE (JL)  &
                         & + ZCHARGE5(JL) * ZSQRT5 * 2.0_JPRB * ZCBASEH5(JL) * ZCBASEH (JL) )
          ELSE
            PLIGH_TOT5(JL) = ZA * ZCHARGE5(JL) * ZSQRT5 * ZHBMAX**2
            PLIGH_TOT (JL) = ZA * ( ZCHARGE (JL) * ZSQRT5 &
                         & + ZCHARGE5(JL) * 0.5_JPRB / ZSQRT5 * PCAPE (JL) ) * ZHBMAX**2
          ENDIF
        ENDIF

      ELSEIF ( NLIMODE == 7 ) THEN
        ! Grewe et al. (2001). 
        ! Flash rate in flashes/min  -> convert to flashes/(day*km2).
        IF (PWMFU5(JL) > 0.0_JPRB) THEN
          ZA = 1.54E-5_JPRB * (1440.0_JPRB / ZAREA(JL))
          ZSQRT5 = SQRT(PCTOPH5(JL) * 1000.0_JPRB)
          PLIGH_TOT5(JL)= ZA * (PWMFU5(JL) * ZSQRT5)**4.9_JPRB 
          PLIGH_TOT (JL)= ZA * 4.9_JPRB * PWMFU5(JL)**3.9_JPRB * ZSQRT5**2.9_JPRB &
                      & * ( PWMFU (JL) * (PCTOPH5(JL) * 1000.0_JPRB) &
                      & +   0.5_JPRB * PWMFU5(JL) * (PCTOPH (JL) * 1000.0_JPRB) )
        ENDIF

      ELSEIF ( NLIMODE == 8 ) THEN
        ! Allen and Pickering (2002). 
        ! Note: This parameterization actually computes cloud-to-ground lightning.
        IF ( ZPREC_CV5(JL) > 7.0_JPRB ) THEN
          IF (LDLAND(JL)) THEN
            PLIGH_CTG5(JL) = 3.75E-2_JPRB - 4.76E-2_JPRB * ZPREC_CV5(JL) + 5.41E-3_JPRB * ZPREC_CV5(JL)**2 &
                         & + 3.21E-4_JPRB * ZPREC_CV5(JL)**3 - 2.93E-6_JPRB * ZPREC_CV5(JL)**4 
            PLIGH_CTG (JL) = ( -4.76E-2_JPRB + 5.41E-3_JPRB * 2.0_JPRB * ZPREC_CV5(JL) &
                         & + 3.21E-4_JPRB * 3.0_JPRB * ZPREC_CV5(JL)**2 - 2.93E-6_JPRB * 4.0_JPRB * ZPREC_CV5(JL)**3 ) &
                         & * ZPREC_CV(JL)
          ELSE
            PLIGH_CTG5(JL) = 5.23E-2_JPRB - 4.80E-2_JPRB * ZPREC_CV5(JL) + 5.45E-3_JPRB * ZPREC_CV5(JL)**2 &
                         & + 3.68E-5_JPRB * ZPREC_CV5(JL)**3 - 2.42E-7_JPRB * ZPREC_CV5(JL)**4 
            PLIGH_CTG (JL) = ( -4.80E-2_JPRB + 5.45E-3_JPRB * 2.0_JPRB * ZPREC_CV5(JL) &
                         & + 3.68E-5_JPRB * 3.0_JPRB * ZPREC_CV5(JL)**2 - 2.42E-7_JPRB * 4.0_JPRB * ZPREC_CV5(JL)**3 ) &
                         & * ZPREC_CV(JL) 
          ENDIF

          IF (PLIGH_CTG5(JL) < 0.0_JPRB) PLIGH_CTG (JL) = 0.0_JPRB
          PLIGH_CTG5(JL) = MAX(PLIGH_CTG5(JL),0.0_JPRB)

          ! Cloud-to-ground flash rate in flashes/min  -> convert to flashes/(day*km2).
          PLIGH_CTG (JL) = PLIGH_CTG (JL) * (1440.0_JPRB / ZAREA_REF)
          PLIGH_CTG5(JL) = PLIGH_CTG5(JL) * (1440.0_JPRB / ZAREA_REF)

         ! Convert to total lightning using Price and Rind (1994).
          ZCOLDDPT5 = MAX(PCDEPTH5(JL),5.5_JPRB) 
          IF (PCDEPTH5(JL) > 5.5_JPRB) THEN
            ZCOLDDPT = PCDEPTH (JL)
          ELSE
            ZCOLDDPT = 0.0_JPRB
          ENDIF
          IF ( ZCOLDDPT5 < 14.0_JPRB ) THEN
            ZFACT5 = 0.021_JPRB*(ZCOLDDPT5**4) & 
                &  - 0.648_JPRB*(ZCOLDDPT5**3) &
                &  + 7.49_JPRB *(ZCOLDDPT5**2) &
                &  - 36.54_JPRB* ZCOLDDPT5 &
                &  + 64.09_JPRB
            ZFACT  = (0.021_JPRB*4.0_JPRB*(ZCOLDDPT5**3) & 
                &  -  0.648_JPRB*3.0_JPRB*(ZCOLDDPT5**2) &
                &  +  7.49_JPRB *2.0_JPRB* ZCOLDDPT5     &
                &  -  36.54_JPRB ) * ZCOLDDPT 

            ZPCTG5 = 1.0_JPRB / ZFACT5
            ZPCTG  = -ZFACT / ZFACT5**2

            IF (ZPCTG5 < 0.0_JPRB) ZPCTG = 0.0_JPRB
            ZPCTG5 = MAX(ZPCTG5,0.0_JPRB)
          ELSE
            ZPCTG5 = 0.02_JPRB 
            ZPCTG  = 0.0_JPRB 
          ENDIF

          ! Total flash rate in flashes/(day*km2).
          PLIGH_TOT5(JL) = PLIGH_CTG5(JL) / ZPCTG5
          PLIGH_TOT (JL) = PLIGH_CTG (JL) / ZPCTG5 &
                       & - PLIGH_CTG5(JL) / ZPCTG5**2 * ZPCTG
        ENDIF
      ENDIF 

! Cloud-to-ground lightning frequency as a function of depth of cloud
! cold sector (if higher than 5.5 km and less than 14 km).
! Note: if using Allen and Pickering (2002), CTG should already be available.

      IF ( NLIMODE /= 8 ) THEN
        IF ( PCDEPTH5(JL) > 5.5_JPRB .AND. PCDEPTH5(JL) < 14.0_JPRB ) THEN
          ZFACT5 = 0.021_JPRB*(PCDEPTH5(JL)**4) & 
              &  - 0.648_JPRB*(PCDEPTH5(JL)**3) &
              &  + 7.49_JPRB *(PCDEPTH5(JL)**2) &
              &  - 36.54_JPRB* PCDEPTH5(JL) &
              &  + 64.09_JPRB
          ZFACT  = (0.021_JPRB*4.0_JPRB*(PCDEPTH5(JL)**3) & 
              &  -  0.648_JPRB*3.0_JPRB*(PCDEPTH5(JL)**2) &
              &  +  7.49_JPRB *2.0_JPRB* PCDEPTH5(JL)     &
              &  -  36.54_JPRB ) * PCDEPTH (JL)

          ZPCTG5 = 1.0_JPRB / ZFACT5
          ZPCTG  = -ZFACT / ZFACT5**2

          PLIGH_CTG5(JL) = ZPCTG5 * PLIGH_TOT5(JL)
          PLIGH_CTG (JL) = ZPCTG  * PLIGH_TOT5(JL) + ZPCTG5 * PLIGH_TOT (JL)
        ELSE
          PLIGH_CTG5(JL) = PLIGH_TOT5(JL) 
          PLIGH_CTG (JL) = PLIGH_TOT (JL) 
        ENDIF
      ENDIF

    ENDIF
  ENDIF
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CULIGHTTL',1,ZHOOK_HANDLE)

END SUBROUTINE CULIGHTTL
